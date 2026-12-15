"""pick 选择队列位置，record! 更新选择策略的状态。"""
abstract type AbstractSchedulingStrategy end

"""维护区间内已标记的节点和已入队的边。策略只能从 ready 中选边。"""
struct ReadyQueue{G<:LayeredIndex}
    net::G
    first::Int
    last::Int
    marked::BitVector
    seen::BitVector
    ready::Vector{Int}
end

"""标记区间两端层，将边界内侧的边入队。同层区间直接返回空队列。"""
function ReadyQueue(net::LayeredIndex, i::Int, j::Int)
    q = ReadyQueue(net, i, j, falses(length(net.nodes)), falses(length(net.edges)), Int[])
    i == j && return q
    # 内部边初始不可用。按升层顺序扫描两个边界，与完整扫描顺序一致。
    q.marked[net.layers[i]] .= true
    q.marked[net.layers[j]] .= true
    for edge in net.maps[i].fwd_edge
        enqueue!(q, edge)
    end
    if j > i+1
        for edge in net.maps[j-1].fwd_edge
            enqueue!(q, edge)
        end
    end
    return q
end

"""将尚未见过的边加入就绪队列。调用方保证边在区间内且至少一个端点已标记。"""
@inline function enqueue!(q::ReadyQueue, edge::Int)
    q.seen[edge] && return
    q.seen[edge] = true
    push!(q.ready, edge)
    return nothing
end

"""首次标记节点时将其区间内的入边和出边加入就绪队列。"""
function mark!(q::ReadyQueue, node::Int)
    q.marked[node] && return
    q.marked[node] = true
    layer = q.net.layerof[node]
    if layer > q.first
        for edge in inedges(q.net, node)
            enqueue!(q, edge)
        end
    end
    if layer < q.last
        for edge in outedges(q.net, node)
            enqueue!(q, edge)
        end
    end
end

"""移除并返回选中位置的边，用队尾填补空位。位置 0 表示取出当前全部就绪边。"""
function take_ready!(q::ReadyQueue, index::Int)
    if index == 0
        batch = copy(q.ready)
        empty!(q.ready)
        return batch
    end
    edge = q.ready[index]
    q.ready[index] = last(q.ready)
    pop!(q.ready)
    return (edge,)
end

"""按策略取边，更新策略状态并标记两个端点。耗尽队列后返回边编号序列，不执行计算任务。"""
function schedule!(q::ReadyQueue, strategy::AbstractSchedulingStrategy)
    order = Int[]
    while !isempty(q.ready)
        selected = take_ready!(q, pick(strategy, q, order))
        for edge in selected
            push!(order, edge)
            u, v = q.net.edge_src[edge], q.net.edge_dst[edge]
            record!(strategy, u, v, length(order))
            mark!(q, u)
            mark!(q, v)
        end
    end
    return order
end
