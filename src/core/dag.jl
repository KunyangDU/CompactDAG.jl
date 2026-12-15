"""
    DAG{T,W}

以 `T` 存储物理节点值、`W` 存储边权的单源单汇图。将此类型作为
`construct` 的首参。长度为 `L` 的 term 对应 `L+2` 层，物理格点 `l`
位于第 `l+1` 层，两端哨兵的值均为 `nothing`。建图完成后拓扑冻结。
"""
struct DAG{T,W}
    source::DAGNode{T,W}
    sink::DAGNode{T,W}
    pathindex::LayeredIndex{DAGNode{T,W},DirectedEdge{T,W}}
end

"""
    edgeweight(G)
    edgeweight(dag)

返回图类型 `G = DAG{T,W}` 或其实例声明的边权类型 `W`。
单条路径上的实际边权见 `DirectedPath.edgeweights`。
"""
edgeweight(::Type{DAG{T,W}}) where {T,W} = W
edgeweight(dag::DAG) = edgeweight(typeof(dag))

"""
    nodepayload(G)
    nodepayload(dag)

返回图类型 `G = DAG{T,W}` 或其实例声明的物理节点类型 `T`。
路径中的 `nodevals` 还允许哨兵值 `nothing`。
"""
nodepayload(::Type{DAG{T,W}}) where {T,W} = T
nodepayload(dag::DAG) = nodepayload(typeof(dag))

function Base.show(io::IO, dag::DAG)
    print(io, "$(typeof(dag)): ", join(length.(dag.pathindex.layers), " → "))
end

"""
    graphsize(dag) -> Int

返回包含两个哨兵的节点总数，等于 `sum(layersize(dag))`。
"""
graphsize(dag::DAG) = length(dag.pathindex.nodes)

"""
    layersize(dag) -> Tuple

返回每层宽度构成的 tuple，长度 `L + 2`，包含 source/sink 哨兵层。
"""
function layersize(dag::DAG)
    net = dag.pathindex
    return ntuple(i -> length(net.layers[i]), length(net.layers))
end
