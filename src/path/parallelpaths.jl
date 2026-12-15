"""
    parallelpaths(dag, i, j)
    parallelpaths(dag, Val(M), i, j)

枚举第 `i` 层到第 `j` 层的全部图路径，每条路径生成一个 `DirectedPath`。
要求 `1 ≤ i ≤ j ≤ L+2`。共享的局部路径只出现一次，`i == j` 时
每个节点产生一个单点路径。结果会一次性保存在向量中。

已知边数 `M = j-i` 时可用 `Val(M)` 让编译器推断路径类型。
`M = 1, 2, 3` 分别对应零点、单点、两点作用。普通形式从层号计算 `M`。

路径之间没有预设的处理顺序，调用方可并行遍历。此函数只枚举路径，
不会启动并行计算。路径可能共享节点或边，并发写入时需自行同步。
按目标层分组见 `orientate`，逐边传播见 `frontierpaths`。
"""
function parallelpaths(dag::DAG, i::Integer, j::Integer)
    net = dag.pathindex
    _check_layer_order(i, j, length(net.layers))
    return _parallelpaths(net, Val(Int(j) - Int(i)), Int(i))
end

function parallelpaths(dag::DAG, ::Val{M}, i::Integer, j::Integer) where {M}
    net = dag.pathindex
    _check_layer_order(i, j, length(net.layers))
    j - i == M || throw(ArgumentError("Val($(M)) 与 j-i=$(j - i) 不一致"))
    return _parallelpaths(net, Val(Int(M)), Int(i))
end

"""从起始层逐点深搜，复用编号缓冲区，在深度 `M` 处将当前路径打包为定长的 `DirectedPath`。"""
function _parallelpaths(net::LayeredIndex, depth::Val{M}, i::Int) where M
    paths = Vector{pathtype(net, depth)}()
    sizehint!(paths, M == 0 ? length(net.layers[i]) : length(net.maps[i].fwd_edge))
    nodes = Vector{Int}(undef, M+1)
    edges = Vector{Int}(undef, M)

    function dfs(node::Int, k::Int)
        nodes[k] = node
        if k == M+1
            path = ntuple(p -> nodes[p], Val(M+1))
            bonds = ntuple(p -> edges[p], depth)
            push!(paths, makepath(net, path, bonds))
        else
            for edge in outedges(net, node)
                edges[k] = edge
                dfs(net.edge_dst[edge], k+1)
            end
        end
        return nothing
    end

    for node in net.layers[i]
        dfs(node, 1)
    end
    return paths
end
