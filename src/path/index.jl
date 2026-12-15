"""为相邻层建立双向 CSR 索引。正向按源节点和出边顺序编号，反向按目标位置归组。"""
function _build_layer_index(layer_src::Vector{Int}, layer_dst::Vector{Int},
                           layerof::Vector{Int}, posof::Vector{Int},
                           edge_dst::Vector{Int}, offsets::Vector{Int})
    nsrc, ndst = length(layer_src), length(layer_dst)
    fwd_ptr = Vector{Int}(undef, nsrc+1)
    fwd_edge = Int[]
    rev_deg = zeros(Int, ndst)
    for (a, src) in enumerate(layer_src)
        fwd_ptr[a] = length(fwd_edge)+1
        for eid in offsets[src]:offsets[src+1]-1
            dst = edge_dst[eid]
            layerof[dst] == layerof[src]+1 || continue
            push!(fwd_edge, eid)
            rev_deg[posof[dst]] += 1
        end
    end
    fwd_ptr[end] = length(fwd_edge)+1
    rev_ptr = row_offsets(rev_deg)
    rev_edge = similar(fwd_edge)
    cursor = copy(rev_ptr)
    for eid in fwd_edge
        b = posof[edge_dst[eid]]
        rev_edge[cursor[b]] = eid
        cursor[b] += 1
    end
    return LayerIndex(nsrc, ndst, ReadOnlyVector(fwd_ptr), ReadOnlyVector(fwd_edge),
                      ReadOnlyVector(rev_ptr), ReadOnlyVector(rev_edge))
end

"""按层编号节点和边，记录全局编号与层内位置的对应关系，供所有路径查询共用。"""
function _build_layered_index(source::DAGNode{T,W}) where {T,W}
    NodeT = DAGNode{T,W}
    EdgeT = DirectedEdge{T,W}
    all_nodes = NodeT[]
    layer_ids = Vector{Int}[]
    cur = NodeT[source]
    while !isempty(cur)
        start = length(all_nodes) + 1
        append!(all_nodes, cur)
        push!(layer_ids, collect(start:length(all_nodes)))
        cur = _next_nodes(cur)
    end
    V = length(all_nodes)

    all_edges = EdgeT[]
    offsets = Vector{Int}(undef, V+1)
    for (id, n) in enumerate(all_nodes)
        offsets[id] = length(all_edges)+1
        append!(all_edges, n.out_edges)
    end
    E = length(all_edges)
    offsets[end] = E+1
    node_id = IdDict{NodeT, Int}()
    for (i, n) in enumerate(all_nodes)
        node_id[n] = i
    end
    edge_src = Vector{Int}(undef, E)
    edge_dst = Vector{Int}(undef, E)
    for (i, e) in enumerate(all_edges)
        edge_src[i] = node_id[e.from]
        edge_dst[i] = node_id[e.to]
    end

    L = length(layer_ids)
    layerof = zeros(Int, V)
    posof = zeros(Int, V)
    for l in 1:L
        for (k, nid) in enumerate(layer_ids[l])
            layerof[nid] = l
            posof[nid] = k
        end
    end

    maps = Vector{LayerIndex}(undef, max(L - 1, 0))
    for l in 1:(L - 1)
        maps[l] = _build_layer_index(layer_ids[l], layer_ids[l + 1], layerof, posof,
                                   edge_dst, offsets)
    end
    return LayeredIndex(ReadOnlyVector(ReadOnlyVector.(layer_ids)),
                        ReadOnlyVector(all_nodes), ReadOnlyVector(all_edges),
                        ReadOnlyVector(layerof), ReadOnlyVector(posof),
                        ReadOnlyVector(edge_src), ReadOnlyVector(edge_dst), ReadOnlyVector(maps))
end

"""返回全局节点 `node` 的出边编号视图，要求节点不在末层。"""
@inline function outedges(net::LayeredIndex, node::Int)
    bond = net.maps[net.layerof[node]]
    p = net.posof[node]
    return view(bond.fwd_edge, bond.fwd_ptr[p]:bond.fwd_ptr[p+1]-1)
end

"""返回全局节点 `node` 的入边编号视图，要求节点不在首层。"""
@inline function inedges(net::LayeredIndex, node::Int)
    bond = net.maps[net.layerof[node]-1]
    p = net.posof[node]
    return view(bond.rev_edge, bond.rev_ptr[p]:bond.rev_ptr[p+1]-1)
end
