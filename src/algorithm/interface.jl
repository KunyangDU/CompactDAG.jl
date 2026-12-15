"""建图算法的无状态标签。`construct` 通过它分发分组和建边策略，每次建图独立分配工作区。"""
abstract type AbstractDAGAlgo end

"""
    LandRalgo()

按可接的后缀集合划分前缀，每个格点用左右两侧的未来类和当前单点类分组。
在序列等价关系下最小化各切口的确定性识别状态数。重复序列按一项处理。
`construct(G, objects, weights, LandRalgo(), 𝒻)` 要求每项系数都满足 `isone`。
每条边都使用 `one(eltype(weights))` 创建单位系数。
"""
struct LandRalgo <: AbstractDAGAlgo end

"""
    LorRalgo()

同一格点的每个单点类内，允许共享相同前缀或相同后缀。二分图最小点覆盖
给出该规则下的最小层宽。用 `construct(G, objects, weights, LorRalgo(), 𝒻)`。
默认模式下请先合并单点键序列相同的项，详见 `construct` 的系数约定。
"""
struct LorRalgo <: AbstractDAGAlgo end

"""
    workspace(algo, classes, nworker, timer)

为本次建图准备分组数据和临时存储。工作区由 `groups` 消费，算法标签可跨调用复用。
"""
function workspace end

"""
    groups(algo, ws, l)

按节点创建顺序迭代物理格点 `l` 的分组。每组是非空、升序的 `Vector{Int}`，
所有组恰好划分全部 term。构建器消费完当前格点后才请求下一格点。
"""
function groups end
