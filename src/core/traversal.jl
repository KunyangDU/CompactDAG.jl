"""按出边首次到达顺序收集下一层节点，每个节点只加入一次。"""
function _next_nodes(cur::Vector{N}) where {N<:DirectedNode}
    result = N[]
    seen = IdDict{N,Nothing}()
    for node in cur, edge in node.out_edges
        haskey(seen, edge.to) && continue
        seen[edge.to] = nothing
        push!(result, edge.to)
    end
    return result
end

"""按邻接表顺序返回节点的 `(出边, 后继节点)` 对。"""
child(node::DirectedNode) = map(x -> (x, x.to), node.out_edges)

"""按邻接表顺序返回节点的 `(入边, 前驱节点)` 对。"""
Base.parent(node::DirectedNode) = map(x -> (x, x.from), node.in_edges)

"""返回按层排列的节点列表副本，包含 source 和 sink。"""
nodes(dag::DAG) = collect(dag.pathindex.nodes)

"""返回按源节点及出边顺序排列的边列表副本，包含哨兵边。"""
edges(dag::DAG) = collect(dag.pathindex.edges)

"""返回按层分组的节点向量副本。只需层宽时用 `layersize`。"""
layers(dag::DAG) = [dag.pathindex.nodes[ids] for ids in dag.pathindex.layers]

"""`CompactDAG.paths(dag)` 深搜并物化所有 source 到 sink 的节点序列，适合小图检查。区间查询用 `parallelpaths`。"""
function paths(dag::DAG)
    N = typeof(dag.source)
    result = Vector{Vector{N}}()
    _dfs!(result, N[], dag.source, dag.sink)
    return result
end

"""将当前节点压入路径，到达 sink 时复制完整路径，返回前恢复调用方的路径。"""
function _dfs!(result::Vector{Vector{N}}, path::Vector{N}, node::N, sink::N) where {N<:DirectedNode}
    push!(path, node)
    if node === sink
        push!(result, copy(path))
    else
        for e in node.out_edges
            _dfs!(result, path, e.to, sink)
        end
    end
    pop!(path)
end
