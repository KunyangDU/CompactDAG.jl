"""
    construct(G, objects, weights, LorRalgo(), 𝒻; nworker=Threads.nthreads(), recurrence=true)
    construct(G, objects, weights, LandRalgo(), 𝒻; nworker=Threads.nthreads(), recurrence=true)

用 `G = DAG{T,W}` 指定物理节点值类型与边权类型。
返回 `(dag, timer)`。图 `dag::G` 的拓扑只读，改变连接关系需要重新建图。
用 `show(timer)` 查看 `TimerOutput` 的三个顶层计时段。
`classify` 统计分类耗时，`workspace` 统计工作区准备耗时，`nodes_edges` 包括
建点、连边和建立路径索引。LorR 在 `workspace` 中分组，LandR 在 `nodes_edges` 中逐层分组。

- `objects` 是从 1 编号的非空向量，所有 term 的长度均为 `L ≥ 1`。
  默认只需 `length(t)` 和整数索引 `t[l]`。
- 每个物理节点调用一次 `𝒻(l, ts)`。格点 `l ∈ 1:L` 对应图层 `l+1`。
  `ts` 是非空升序的 term 下标向量，请只读使用。返回值须属于 `T`，
  能代表组内所有项，且不能是哨兵值 `nothing`。
- `nworker ≥ 1` 限制分类和 LorR 分组的并发数。设为 1 可串行建图。
- 默认只调用 `sclasskey`。`recurrence=false` 时还独立调用 `lclasskey` 和
  `rclasskey`，默认实现需要切片。空前缀、空后缀各自必须同类。
  不检查递推关系，调用方负责验证路径和系数。

两种算法都要求显式传入 `weights::AbstractVector{C}`，与 `objects` 下标一一对应。
LandR 和单格点 LorR 要求每个输入系数满足 `isone(w)`。
LorR 默认拒绝重复的单点键序列。`L ≥ 2` 时每项系数放在首条由该项独占的
物理层间边上，找不到时抛错。其他边和 LandR 的所有边均逐边取 `one(C)`。

`CompactDAG.edgevalue` 默认对 `W <: Number` 调用 `W(w)`，其余类型调用 `W(fromval, toval, w)`。
哨兵端点值为 `nothing`。`C` 和 `W` 均无需继承 `Number`，`W` 无需提供单位元。

# 示例

```julia
using CompactDAG
terms = [[1, 2], [1, 3]]
G = DAG{Int,Float64}
payload = (l, ts) -> terms[first(ts)][l]
dag, timer = construct(G, terms, [0.5, 2.0], LorRalgo(), payload)
@assert layersize(dag) == (1, 1, 2, 1)
@assert length(parallelpaths(dag, Val(1), 2, 3)) == 2
```
"""
function construct(G::Type{DAG{T,W}}, objects::AbstractVector,
                   weights::AbstractVector{C}, algo::AbstractDAGAlgo, payload::F;
                   nworker::Int=Threads.nthreads(), recurrence::Bool=true) where {T,W,C,F}
    Base.require_one_based_indexing(weights)
    length(weights) == length(objects) ||
        error("weights 长度应为 $(length(objects))，实为 $(length(weights))")
    policy = edgepolicy(algo, weights)
    to = TimerOutput()
    c = @timeit to "classify" classify(objects; to, recurrence, nworker)
    all(isone, view(c.left, 1, :)) || error("空前缀必须同类")
    all(isone, view(c.right, nsites(c)+1, :)) || error("空后缀必须同类")
    check_placement(policy, c, recurrence)
    builder = DAGBuilder(G, C, nterms(c))
    ws = workspace(algo, c, nworker, to)
    partitions = (groups(algo, ws, l) for l in 1:nsites(c))
    dag = @timeit to "nodes_edges" build!(builder, partitions, policy, payload)
    return dag, to
end
