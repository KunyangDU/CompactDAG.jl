"""拓扑数组的只读视图。底层向量只允许构建器在返回 DAG 前写入。"""
struct ReadOnlyVector{T} <: AbstractVector{T}
    _storage::Vector{T}
end

Base.size(v::ReadOnlyVector) = size(v._storage)
Base.IndexStyle(::Type{<:ReadOnlyVector}) = IndexLinear()
Base.@propagate_inbounds Base.getindex(v::ReadOnlyVector, i::Int) = v._storage[i]

"""节点持有值、双向邻接表和共享锁。边类型 `E` 使邻接表具有具体元素类型。"""
mutable struct DirectedNode{T,E}
    const val::Union{T,Nothing}
    const in_edges::ReadOnlyVector{E}
    const out_edges::ReadOnlyVector{E}
    const lock::ReentrantLock

    # 哨兵值 nothing 无法推断 T，始终由图提供节点与边类型。
    DirectedNode{T,E}(val::Union{T,Nothing}) where {T,E} =
        new{T,E}(val, ReadOnlyVector(E[]), ReadOnlyVector(E[]), ReentrantLock())
end

"""创建与物理节点同类型的边界节点，初值为 `nothing`。"""
sentinel(::Type{T}, ::Type{W}) where {T,W} = DAGNode{T,W}(nothing)

"""以保留值 `nothing` 识别 source 或 sink。"""
issentinel(n::DirectedNode) = n.val === nothing

"""调用 `𝒻(l, ts)` 构造物理节点，检查返回类型并拒绝哨兵值。"""
function _node(l::Int, ts::Vector{Int}, ::Type{T}, ::Type{W}, 𝒻::F) where {T,W,F}
    v = 𝒻(l, ts)
    isnothing(v) && throw(ArgumentError("nothing is reserved for sentinel nodes"))
    v isa T || error(
        "construct: 𝒻 在第 $l 层（对象 $(ts)）返回 $(typeof(v))，不是 $T")
    return DAGNode{T,W}(v)       # 容器里从不出现 val === nothing 的物理节点
end

function Base.show(io::IO, node::DirectedNode)
    print(io, "$(typeof(node))($(length(node.in_edges)) → $(node.val) → $(length(node.out_edges)))")
end
