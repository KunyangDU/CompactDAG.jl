"""将各行元素数转换为从 1 开始的 CSR 行指针，末项为元素总数加一。"""
function row_offsets(counts::AbstractVector{Int})
    ptr = Vector{Int}(undef, length(counts)+1)
    ptr[1] = 1
    for i in eachindex(counts)
        ptr[i+1] = ptr[i] + counts[i]
    end
    return ptr
end

"""相邻两层的双向边索引。正向按源位置查出边，反向按目标位置查入边。"""
struct LayerIndex
    nsrc::Int
    ndst::Int
    fwd_ptr::ReadOnlyVector{Int}
    fwd_edge::ReadOnlyVector{Int}
    rev_ptr::ReadOnlyVector{Int}
    rev_edge::ReadOnlyVector{Int}
end

"""冻结拓扑的整数索引。节点和边沿用原图对象，层号和层内位置分别由 `layerof` 和 `posof` 提供。"""
struct LayeredIndex{N<:DirectedNode,E<:DirectedEdge}
    layers::ReadOnlyVector{ReadOnlyVector{Int}}     # 层内 node id
    nodes::ReadOnlyVector{N}                # node id -> DirectedNode
    edges::ReadOnlyVector{E}                # edge id -> DirectedEdge
    layerof::ReadOnlyVector{Int}            # node id -> 层号
    posof::ReadOnlyVector{Int}              # node id -> 层内位置
    edge_src::ReadOnlyVector{Int}           # edge id -> 源 node id
    edge_dst::ReadOnlyVector{Int}           # edge id -> 目标 node id
    maps::ReadOnlyVector{LayerIndex}        # maps[k]: layer k -> k+1
end
