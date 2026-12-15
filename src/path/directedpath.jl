"""
    DirectedPath{N,M,T,W}

按升层顺序保存 `N = M+1` 个节点和 `M` 条边，不保存绝对层号。
图查询返回的路径中，`T` 包含哨兵类型 `Nothing`，`W` 沿用图的边权类型。
对 `parallelpaths(dag, i, j)` 的结果，第 `k` 点位于第 `i+k-1` 层。

- `indices[k]` 是该点在所属层内从 1 开始的位置。
- `nodevals[k]` 是节点值，只有 source 和 sink 取 `nothing`。
- `edgeweights[k]` 连接第 `k`、`k+1` 点，`1 ≤ k ≤ M`。
- `locks[k]` 是该节点的 `ReentrantLock`。共享节点的路径持有同一把锁。

可变节点值和边权保留引用。并发修改共享数据时由调用方同步，
同时获取多把节点锁时可统一按元组顺序加锁。
"""
struct DirectedPath{N,M,T,W}
    indices::NTuple{N,Int}
    nodevals::NTuple{N,T}
    edgeweights::NTuple{M,W}
    locks::NTuple{N,ReentrantLock}

    DirectedPath{N,M,T,W}(indices, nodevals, edgeweights, locks) where {N,M,T,W} =
        new{N,M,T,W}(indices, nodevals, edgeweights, locks)
end

"""
    DirectedPath(indices, nodevals, edgeweights, locks)

直接构造时从元组推断元素类型。单点路径的空边权元组对应 `W = Union{}`。
需要保留图声明的类型时使用 `DirectedPath{N,M,T,W}`。
"""
function DirectedPath(indices::NTuple{N,Int}, nodevals::NTuple{N,Any},
                      edgeweights::NTuple{M,Any}, locks::NTuple{N,ReentrantLock}) where {N,M}
    return DirectedPath{N,M,eltype(nodevals),eltype(edgeweights)}(indices, nodevals, edgeweights, locks)
end

"""从节点类型读取声明的物理值类型，供 `pathtype` 加入哨兵类型。"""
_payloadtype(::Type{<:DirectedNode{T,E}}) where {T,E} = T

"""从边类型读取声明的权重类型，即使路径不含边也能确定路径类型。"""
_weighttype(::Type{<:DirectedEdge{T,W}}) where {T,W} = W

"""
    nnodes(path) -> Int

返回路径的节点数，计入路径经过的哨兵。
"""
nnodes(::DirectedPath{N}) where {N} = N

"""
    nedges(path) -> Int

返回路径边数，等于 `nnodes(path) - 1`。单点路径返回 0。
"""
nedges(::DirectedPath{N,M}) where {N,M} = M


"""检查闭区间 `[i,j]` 是否升序且在图的 `L` 层内，这里的层数包括哨兵。"""
function _check_layer_order(i::Integer, j::Integer, L::Int)
    1 <= i <= j <= L || throw(ArgumentError(
        "层号必须满足 1 ≤ i ≤ j ≤ $(L)，实为 i=$(i), j=$(j)"))
    return nothing
end


"""根据图声明的类型和静态边数 `Val(M)` 确定路径类型，允许物理节点类型为抽象类型。"""
function pathtype(::LayeredIndex{N,E}, ::Val{M}) where {N,E,M}
    return DirectedPath{M+1,M,Union{_payloadtype(N),Nothing},_weighttype(E)}
end

"""将路径上的全局节点和边编号映射为层内位置、值、权重和锁。单条边也可直接传入边编号。"""
@inline function makepath(net::LayeredIndex, nodes::NTuple{N,Int},
                          edges::NTuple{M,Int}) where {N,M}
    T = pathtype(net, Val(M))
    return T(map(id -> net.posof[id], nodes),
             map(id -> net.nodes[id].val, nodes),
             map(id -> net.edges[id].weight, edges),
             map(id -> net.nodes[id].lock, nodes))
end

@inline makepath(net::LayeredIndex, e::Int) =
    makepath(net, (net.edge_src[e], net.edge_dst[e]), (e,))
