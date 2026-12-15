"""保存权重及两端节点的有向边，同一对象同时出现在源的出边表和目标的入边表中。"""
mutable struct DirectedEdge{T,W}
    const weight::W
    const from::DirectedNode{T, DirectedEdge{T,W}}
    const to::DirectedNode{T, DirectedEdge{T,W}}
end

"""固定节点与边共用的 `T` 和 `W`，使节点的两张邻接表具有相同的边类型。"""
const DAGNode{T,W} = DirectedNode{T,DirectedEdge{T,W}}

"""
    CompactDAG.edgevalue(W, fromval, toval, w)

由原始系数构造边权。数值类型默认调用 `W(w)`，其他类型调用
`W(fromval, toval, w)`。哨兵端点是 `nothing`。可以为自定义类型特化此方法。
"""
edgevalue(::Type{W}, fromval, toval, w) where W = W(fromval, toval, w)
edgevalue(::Type{W}, fromval, toval, w) where {W<:Number} = W(w)

function Base.show(io::IO, edge::DirectedEdge)
    print(io, "$(typeof(edge))[ $(edge.from) ⇨ $(edge.to) ]")
end

