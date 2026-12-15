# CompactDAG Agent Handbook

本文面向在 MPS 代码库中调用 CompactDAG 的 agent。算法正确性、最优性边界和内部实现见 [技术参考](docs/reference.md) 与 `src/`。

使用 Julia 1.10 或更高版本。唯一的直接依赖是 TimerOutputs，兼容范围为 `1.2.3 ≤ v < 2.0.0`。

## 1. 这个包在物理里是干什么的

CompactDAG 处理的是 **sparse MPO 的 term graph**：

- 一个 Hamiltonian / observable 展开成若干 term；
- 每个 term 是等长的局域算符序列，例如
  `O₁ ⊗ O₂ ⊗ ... ⊗ O_L`；
- 不同 term 的左右前缀、后缀、单点算符可以共享；
- 共享后得到一张**分层 DAG**：
  - 节点 = 某个 layer 上的一个等价类（可理解为压缩后的局域态）；
  - 边 = 层间 bond；
  - source/sink 哨兵 = 左右边界；
  - 默认模式下，每条 `source → sink` 路径对应一个不同的单点键序列。

典型场景：

- DMRG / TDVP / tanTRG / XTRG / CBE 的 sparse-MPO 环境；
- sparse MPO 作用到 MPS、MPO-MPS / MPO-MPO contraction；
- observable 的 term graph（calObs）；
- 需要按 bond / 局域算符窗口取路径的并行环境传播。

CompactDAG 负责建图和生成路径，调用方负责执行张量运算和同步。
只需要路径时，直接使用第 7 节的最小工作流，无需访问内部节点或边。

## 2. 分层约定

对长度 `L` 的 term：

```text
layer 1       : source 哨兵
layer 2..L+1  : L 个局域算符层（每个格点一层）
layer L+2     : sink 哨兵
```

- `𝒻(l, ts)` 和 `sclasskey(t, l)` 使用物理格点号 `l ∈ 1:L`；
- 图层号 `i` 从 1 开始，格点 `l` 对应第 `l+1` 层；
- 切口 `b ∈ 0:L` 位于前 `b` 个格点之后；
- `nodevals` 在 source/sink 上是 `nothing`；
- 中间层是真实 payload（局域算符/态）；
- `M = j - i` = 从 layer `i` 到 layer `j` 的**边数**；
- `N = j - i + 1` = 路径点数。

`M=1` 是 2 点路径（0 点 action），`M=2` 是 3 点路径（1 点 action），
`M=3` 是 4 点路径（2 点 action）。

## 3. 建图

### 3.1 准备 term 和 weights

```julia
# 每个 term 长度相同；元素可以是 String、局域算符、tunnel segment，等等
terms = [
    ["Sz", "Sz", "I"],
    ["Sz", "I",  "Sz"],
    ["I",  "Sz", "Sz"],
]

# 每个 term 一个系数，LandR 仅接受单位系数
weights = [1.0, 0.5, 2.0]
```

输入是从 1 编号的非空向量。所有 term 长度相同，且 `L ≥ 1`。
默认只需要 `length(t)` 和整数索引 `t[l]`。键按 `isequal` 和 `hash` 分组。
自定义时请在自己的 term 类型上扩展钩子，避免覆盖库的通用方法。

| 钩子 | 默认值 | 使用范围 |
|---|---|---|
| `sclasskey(t, l)` | `t[l]` | 两种模式，格点 `1:L` |
| `lclasskey(t, b)` | `t[1:b]` | 仅独立键模式，切口 `0:L` |
| `rclasskey(t, b)` | `t[(b+1):length(t)]` | 仅独立键模式，切口 `0:L` |

- 默认 `recurrence=true` 只调用单点钩子，按单点键序列递推前后缀。
  只修改左右键不会改变默认建图结果。
- `recurrence=false` 独立调用三个钩子。默认左右键要求 term 支持切片。
  空前缀、空后缀各自必须同类。库不校验递推关系，调用方需要验证合并后
  是否出现额外路径或错误系数。自定义类型的完整例子见
  [等价键示例](docs/reference.md#equivalence-keys)。
- `nworker` 是正整数，限制分类和 LorR 分组的并发数。不同格点可能同时
  调用 `sclasskey`。钩子依赖非线程安全的状态时传 `nworker=1`。

### 3.2 选算法

| 算法 | 用途 | weights |
|---|---|---|
| `LandRalgo()` | 最小化确定性自动机的未来状态数 | 每项都满足 `isone` |
| `LorRalgo()` | 逐层共享左或右，压层宽 | 接受，放在 solo edge |

最优性分别针对各自的共享规则，前提见 [最优性说明](docs/reference.md#optimality-under-landr--lorr)。
默认模式下 LandR 合并重复序列。LorR 要求先将相同单点键序列的系数合并，
`weights` 从 1 编号，长度与 `terms` 相同。

### 3.3 定义 payload

```julia
# l 是物理格点号，ts 是共享该节点的 term 下标（非空、升序、只读）
𝒻 = (l, ts) -> terms[ts[1]][l]
```

调用方必须保证：

- `𝒻` 可以是函数或可调用对象，返回值属于 `T` 且不能为 `nothing`；
- 对共享同一 node 的所有 term，`𝒻` 返回一致的 payload；
- `T` 是节点 payload 类型，`W` 是边权类型；
- 两种算法都必须传入 `weights`，并确保 `C = eltype(weights)` 支持 `one(C)`。

使用自定义边权和抽象算符类型时可这样配置。

```julia
G = DAG{AbstractLocalOperator,ObservableWeight}
algo = LorRalgo()
```

### 3.3.1 自定义边权

输入系数类型和边权类型 `W` 可以不同，两者都无需继承 `Number`。
LandR 和单格点 LorR 逐项检查 `isone(w) === true`。若自定义比较使用
`isequal`，需显式定义 `Base.isone`。例如对自己的系数类型可定义

```julia
Base.one(::Type{MyCoeff}) = MyCoeff(1)
Base.isone(w::MyCoeff) = isequal(w, one(MyCoeff))
```

- LorR 每项的首条独占物理边使用 `weights[t]`，其余边与 LandR 的所有边逐边调用 `one(C)`。
- `W <: Number` 默认调用 `W(w)`，其他类型默认调用 `W(fromval, toval, w)`。`W` 无需实现 `one`。
- source 边的 `fromval` 为 `nothing`，sink 边的 `toval` 为 `nothing`。
- 三参构造需覆盖两端哨兵和物理边。也可特化 `CompactDAG.edgevalue(::Type{MyWeight}, a, b, w)`。具体例子见 [边权构造示例](docs/reference.md#weight-construction)。

### 3.4 调用 construct

首参是图类型 `G = DAG{T,W}`。算法标签无参数。
`edgeweight(G)` 和 `nodepayload(G)` 分别返回 W 与 T，也可以传入图实例。

```julia
using CompactDAG

G = DAG{String,Float64}
dag, timer = construct(
    G, terms, weights, LorRalgo(), 𝒻;
    nworker = 4,
)

# LandR 在分组前检查所有系数是否为单位系数
dag_land, timer_land = construct(
    G, terms, ones(length(terms)), LandRalgo(), 𝒻,
)
```

- `nworker` 默认是 `Threads.nthreads()`；
- `recurrence` 默认 `true`，走递推快路径；需要独立定义前后缀等价关系时传 `recurrence=false`；
- 返回 `(dag, timer)`，用 `show(timer)` 查看 `classify`（分类）、`workspace`（准备工作区）和 `nodes_edges`（建点、连边和建立路径索引）的耗时。
- LorR 在 `workspace` 中完成分组，LandR 在 `nodes_edges` 中逐层分组。
- `construct` 完成后**拓扑冻结**；
- `dag.pathindex` 已由 `construct` 建好，不要手动重建。

### 3.5 建图后检查

```julia
graphsize(dag)                 # 节点数（含 source/sink）
layersize(dag)                 # 层宽 tuple（含 source/sink）
@assert length(layersize(dag)) == length(first(terms)) + 2
@assert graphsize(dag) == sum(layersize(dag))
```

小图调试时可用 `CompactDAG.paths(dag)` 枚举完整节点序列。该函数一次性保存所有路径。
在实际计算中优先使用所需区间的路径接口。

## 4. 获取路径

`parallelpaths` 和 `frontierpaths` 返回 `DirectedPath` 向量，要求 `1 ≤ i ≤ j ≤ L+2`。
`orientate` 接收已生成的路径向量，允许反向指定终点。

### 4.1 `DirectedPath` 结构

```text
DirectedPath{N,M,T,W}
    indices::NTuple{N,Int}       # 每个点在所属层内的位置
    nodevals::NTuple{N,T}      # 每个点的 payload
    edgeweights::NTuple{M,W}     # 每条边的 weight（可变对象时为引用）
    locks::NTuple{N,ReentrantLock}
```

- `N` 是节点数，`M = N-1` 是边数。路径的第三个类型参数包含哨兵类型 `Nothing`；
- `indices[k]` 是层内位置，路径不保存绝对层号；
- 对 `parallelpaths(dag, i, j)`，`nodevals[k]` 是第 `i+k-1` 层的节点值；
- source/sink 的 `nodevals` 是 `nothing`；
- `edgeweights[k]` 是连接第 `k`/`k+1` 个点的 weight。weight 是可变对象时
  （如 `ObservableWeight`）保存的是引用；不可变数值则是值；
- `locks[k]` 就是该 node 的 `ReentrantLock`，多条路径共享同一对象；
- `nnodes(t)` / `nedges(t)` 是长度访问器。

### 4.2 `parallelpaths` 枚举 i→j 的所有路径

```julia
paths = parallelpaths(dag, i, j)
paths = parallelpaths(dag, Val(M), i, j)
```

- 返回 `i` 到 `j` 的全部图路径，多个 term 共享的同一段路径只出现一次；
- `M = j - i`，`N = M + 1`；
- 路径之间没有预设的处理顺序。调用方可以并行遍历，并发写入共享数据时需自行同步；
- 适合 0/1/2 点 action、bond 窗口、环境 batch；
- `M=1/2/3` 是 0/1/2 点 action 的常用特化；
- 任意 M 都支持（包括 `i==j` 的 M=0 单点路径）。

**类型稳定性**：`parallelpaths(dag, i, j)` 的 `M` 是运行时值，返回类型在边界处
是抽象的。已知 M 时用：

```julia
parallelpaths(dag, Val(1), i, j)  # Vector{DirectedPath{2,1,...}}
parallelpaths(dag, Val(2), i, j)
parallelpaths(dag, Val(3), i, j)
```

### 4.3 `frontierpaths` 生成逐边传播顺序

```julia
frontier = frontierpaths(dag, i, j)       # window=1
frontier = frontierpaths(dag, i, j, 8)    # 并发窗口大小为 8
```

- 只返回 **2 点 / 1 条边** 的路径（`DirectedPath{2,1}`）；
- `i`、`j` 两层视为已经 mark；
- 一条 edge 至少一个端点已 mark 时才入队；
- 处理一条 edge 会 mark 两个端点；
- 区间内每条 edge 恰好出现一次，同层查询返回空向量；
- 返回顺序保证结构传递性；
- `window` 是并发窗口，通常传 worker 数；
- `window=1` 等价于不做 cooldown 避让；
- 标记描述队列顺序。执行时需要的完成依赖由调用方保证。

每条路径至少有一个端点属于边界层或此前某条路径，无需与紧邻的上一条路径相连。
使用 `path.locks` 保护共享写入时，调用方必须定义一致的加锁顺序。

### 4.4 `orientate`：对 `parallelpaths` 结果按有向终点分组

```julia
flat = parallelpaths(dag, min(i, j), max(i, j))
dt = orientate(flat, i, j)
```

- 输入是 `parallelpaths` 的结果，不再传 `dag`；
- 检查层号为正及每条路径的点数、边数。无法识别来自其他等长区间的路径；
- 路径保持升层顺序，不反转；
- `i <= j`：路径 `(i, i+1, ..., j)`，按 `indices[end]` 分组；
- `i > j`：路径 `(j, j+1, ..., i)`，按 `indices[1]` 分组；
- 外层长度 = 最大目标位置；`dt[k]` 的终点是 layer `j` 第 `k` 个 node；
- 空 `flat` 返回空分组，保留输入的路径元素类型；
- 需要具体类型时直接对 `parallelpaths(dag, Val(M), lo, hi)` 的结果调用。

环境传播时根据实际层号选择从 `nodevals[1]` 或 `nodevals[end]` 开始。

## 5. 物理场景映射

### 5.1 0/1/2 点 action

| action | 局部算符数 | 边数 M | 点数 N | 典型调用 |
|---|---:|---:|---:|---|
| 0 点 | 0 | 1 | 2 | `parallelpaths(dag, i, i+1)` |
| 1 点 | 1 | 2 | 3 | `parallelpaths(dag, i, i+2)` |
| 2 点 | 2 | 3 | 4 | `parallelpaths(dag, i, i+3)` |

这里 `i` 是路径起始层；具体从哪个 bond 开始由环境布局决定。
用 `CompactDAG.layers(dag)` 和 `nodevals` 校验边界。

### 5.2 环境传播

- 前向：从 `nodevals[1]` 到 `nodevals[end]`；
- 后向：从 `nodevals[end]` 到 `nodevals[1]`；
- `edgeweights[k]` 连接 `nodevals[k]` 和 `nodevals[k+1]`；
- `edgeweights` 对可变 weight 是引用：修改其内容会反映到图中；不可变数值
  只是保存值；
- 但**不要替换图拓扑**。

### 5.3 calObs 边界

可将 `EnvL` 和 `EnvR` 存在与 source 或 sink 相邻的可变边权中。

- sentinel 的 `nodevals` 保持 `nothing`；
- 不要把 `EnvL` / `EnvR` 填进 sentinel；
- 可原地更新可变边权对象的内容。路径的 `edgeweights` 是元组，不能替换其中的元素。

## 6. Agent 规则 / 常见坑

1. **不要改拓扑**
   邻接表和路径索引只读，禁止写入内部存储。连边或分组依据有变化时重新调用 `construct`。

2. **不要填 sentinel val**
   `val === nothing` 是哨兵判据；填值会把哨兵变成物理节点，破坏层遍历。
   边界数据放 edge weight 或外部环境。

3. **不要依赖内部类型/表**
   `DirectedNode` / `DirectedEdge` / `LayeredIndex` / `LayerIndex` /
   `pathindex` 都是内部实现，不导出。只使用 `DirectedPath` 和路径接口。

4. **路径向量按需生成**
   `parallelpaths` / `frontierpaths` / `orientate` 按需计算；不要自己按
   `(i,j)` 缓存 `DirectedPath` 向量，除非你明确知道生命周期和内存成本。

5. **`frontierpaths` 不是 barrier**
   `window` 只是减少近邻锁冲突的启发式；真正的依赖/互斥由锁和调度器保证。

6. **锁是共享引用**
   `path.locks[k] === node.lock`；多条路径共享同一把锁。调用方必须定义
   加锁顺序（例如始终按路径元组的升层顺序），否则处理长路径时可能死锁。

7. **`parallelpaths` 的运行时 M 是动态的**
   热路径用 `Val(M)`；不要在循环里反复构造动态 `parallelpaths` 结果。

8. **LandR 只接受单位系数**
   权重向量的长度必须与 term 数相同，且所有元素都满足 `isone`。不可省略向量。
   它使用 `one(eltype(weights))` 创建单位元。带非单位系数的 Hamiltonian 用 LorR。
   默认递推模式下 LorR 拒绝重复 term。L=1 时只接受单位系数，L≥2 时每项必须有 solo edge。

9. **只有哨兵的 `nodevals[k]` 是 `nothing`**
   处理路径时跳过边界；不要把 `nothing` 当算符参与缩并。

## 7. 最小工作流

```julia
using CompactDAG

# 1. term + weights
terms = [["Sz", "Sz"], ["Sz", "I"]]
weights = [1.0, 0.5]
𝒻 = (l, ts) -> terms[ts[1]][l]

# 2. 建图
G = DAG{String,Float64}
dag, timer = construct(
    G, terms, weights, LorRalgo(), 𝒻;
    nworker = 4,
)

# 3. 检查层宽和完整路径的系数
L = length(first(terms))
@assert layersize(dag) == (1, 1, 2, 1)
full = parallelpaths(dag, 1, L+2)
@assert length(full) == length(terms)
@assert Dict(t.nodevals[2:end-1] => prod(t.edgeweights) for t in full) ==
        Dict(Tuple.(terms) .=> weights)

# 4. 查询局部路径，并按反向传播的目标位置分组
zero_point = parallelpaths(dag, Val(1), 2, 3)
one_point = parallelpaths(dag, Val(2), 1, 3)
backward = orientate(zero_point, 3, 2)
@assert length(only(backward)) == 2
@assert all(t -> t.nodevals[1] === nothing, one_point)

# 5. 获取逐边传播队列
all_edges = frontierpaths(dag, 1, L+2, 8)
@assert length(all_edges) == 5
```

## 8. API 速查

导出的：

```julia
DAG
construct
AbstractDAGAlgo, LandRalgo, LorRalgo
DirectedPath, parallelpaths, frontierpaths, orientate, nnodes, nedges
graphsize, layersize
edgeweight, nodepayload
lclasskey, rclasskey, sclasskey
```

限定名使用（不导出）：

```julia
CompactDAG.layers(dag)
CompactDAG.nodes(dag)
CompactDAG.edges(dag)
CompactDAG.paths(dag)
CompactDAG.edgevalue(W, fromval, toval, w)
```

不要直接依赖：

```text
DirectedNode, DirectedEdge
LayeredIndex, LayerIndex
pathindex
```
