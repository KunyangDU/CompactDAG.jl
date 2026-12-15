"""调度窗口的邻接索引，实现 degreeof、adjacent 和 common_neighbor。"""
abstract type AbstractNeighborhood end

"""区间内每层至多 64 个节点时，分别用两个位集记录前后层邻居的位置。"""
struct BitNeighbors <: AbstractNeighborhood
    incoming::Vector{UInt64}
    outgoing::Vector{UInt64}
    layer::ReadOnlyVector{Int}
    pos::ReadOnlyVector{Int}
end

function BitNeighbors(net::LayeredIndex, i::Int, j::Int)
    incoming = zeros(UInt64, length(net.nodes))
    outgoing = zeros(UInt64, length(net.nodes))
    for l in i:j-1, e in net.maps[l].fwd_edge
        u, v = net.edge_src[e], net.edge_dst[e]
        outgoing[u] |= UInt64(1) << (net.posof[v]-1)
        incoming[v] |= UInt64(1) << (net.posof[u]-1)
    end
    return BitNeighbors(incoming, outgoing, net.layerof, net.posof)
end

"""返回节点在调度区间内的无向度数。"""
degreeof(a::BitNeighbors, u::Int) = count_ones(a.incoming[u]) + count_ones(a.outgoing[u])

"""判断两个节点是否直接相连。位集实现要求调用方已确认两者位于相邻层。"""
@inline function adjacent(a::BitNeighbors, u::Int, v::Int)
    mask = a.layer[u] < a.layer[v] ? a.outgoing[u] : a.incoming[u]
    return !iszero(mask & (UInt64(1) << (a.pos[v]-1)))
end

"""判断两个节点是否有共同邻居。位集实现要求两个节点同层或相差两层。"""
@inline function common_neighbor(a::BitNeighbors, u::Int, v::Int)
    if a.layer[u] == a.layer[v]
        return !iszero((a.incoming[u] & a.incoming[v]) | (a.outgoing[u] & a.outgoing[v]))
    end
    if a.layer[u] > a.layer[v]
        u, v = v, u
    end
    return !iszero(a.outgoing[u] & a.incoming[v])
end

"""用排序后的无向邻接表表示宽层区间，支持二分查找。"""
struct SortedNeighbors <: AbstractNeighborhood
    adj::Vector{Vector{Int}}
end

function SortedNeighbors(net::LayeredIndex, i::Int, j::Int)
    adj = [Int[] for _ in net.nodes]
    for l in i:j-1, e in net.maps[l].fwd_edge
        u, v = net.edge_src[e], net.edge_dst[e]
        push!(adj[u], v)
        push!(adj[v], u)
    end
    foreach(sort!, adj)
    return SortedNeighbors(adj)
end

degreeof(a::SortedNeighbors, u::Int) = length(a.adj[u])

@inline function adjacent(a::SortedNeighbors, u::Int, v::Int)
    row = a.adj[u]
    k = searchsortedfirst(row, v)
    return k <= length(row) && row[k] == v
end

function common_neighbor(a::SortedNeighbors, u::Int, v::Int)
    if degreeof(a, u) > degreeof(a, v)
        u, v = v, u
    end
    for x in a.adj[u]
        adjacent(a, v, x) && return true
    end
    return false
end

"""调度区间的邻接索引和距离权重。按层宽选择索引，以定点整数累计至多三倍窗口内的代价。"""
struct QueueMetric{A<:AbstractNeighborhood}
    neighbors::A
    weights::Vector{Int}
    window::Int
    src::ReadOnlyVector{Int}
    dst::ReadOnlyVector{Int}
    layer::ReadOnlyVector{Int}
end

function QueueMetric(net::LayeredIndex, i::Int, j::Int, window::Int, n::Int)
    narrow = all(l -> length(net.layers[l]) <= 64, i:j)
    neighbors = narrow ? BitNeighbors(net, i, j) : SortedNeighbors(net, i, j)
    radius = min(3 * min(window, n), n)
    # 定点化权重，保证平局时局部代价差精确为零。
    weights = [round(Int, 1_000_000 * exp(-(d-1)/window)) for d in 1:radius]
    return QueueMetric(neighbors, weights, window, net.edge_src, net.edge_dst, net.layerof)
end

"""计算两条边的字典序代价，依次考虑窗口内端点冲突数、共享端点的距离惩罚和近邻惩罚。"""
@inline function _pair_cost(m::QueueMetric, e::Int, f::Int, conflict::Int, w::Int)
    a, c = m.src[e], m.src[f]
    gap = m.layer[c] - m.layer[a]
    abs(gap) > 3 && return (0, 0, 0)
    b, d = m.dst[e], m.dst[f]
    if a == c || a == d || b == c || b == d
        return (conflict, w, 0)
    end
    # 两条边都跨一层。按起点层差只检查可能相邻或有共同邻居的端点对。
    if gap < 0
        a, b, c, d = c, d, a, b
        gap = -gap
    end
    return (0, 0, proximity(m.neighbors, gap, a, b, c, d) * w)
end

"""对无共享端点的边按起始层排序后评分。端点相邻计 4，有共同邻居计 1，其他计 0。"""
@inline function proximity(index::AbstractNeighborhood, gap::Int,
                           a::Int, b::Int, c::Int, d::Int)
    if gap == 0
        (adjacent(index, a, d) || adjacent(index, b, c)) && return 4
    elseif gap == 1
        (adjacent(index, a, c) || adjacent(index, b, d)) && return 4
        return Int(common_neighbor(index, a, d) || common_neighbor(index, b, c))
    elseif gap == 2
        adjacent(index, b, c) && return 4
    else
        return Int(common_neighbor(index, b, c))
    end
    return Int(common_neighbor(index, a, c) || common_neighbor(index, b, d))
end

"""计算将边 `e` 放在第 `k` 位时与此前已选边产生的增量代价。"""
function _prefix_cost(m::QueueMetric, order::AbstractVector{Int}, e::Int, k::Int)
    cost = (0, 0, 0)
    for d in 1:min(k-1, length(m.weights))
        cost = cost .+ _pair_cost(m, e, order[k-d], Int(d < m.window), m.weights[d])
    end
    return cost
end

"""累加各位置的增量代价，每对路径只计一次。"""
function _queue_cost(m::QueueMetric, order::AbstractVector{Int})
    cost = (0, 0, 0)
    for k in eachindex(order)
        cost = cost .+ _prefix_cost(m, order, order[k], k)
    end
    return cost
end
