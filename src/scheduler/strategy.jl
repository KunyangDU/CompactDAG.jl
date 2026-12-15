"""为每个端点记录下一次优先允许复用的队列位置。所有候选均受限时允许提前复用。"""
struct Cooldown <: AbstractSchedulingStrategy
    window::Int
    block_until::Vector{Int}
end

Cooldown(net::LayeredIndex, window::Int) = Cooldown(min(window, length(net.edges)), zeros(Int, length(net.nodes)))

"""按追加到当前队列的增量代价选择就绪边。"""
struct Greedy{M<:QueueMetric} <: AbstractSchedulingStrategy
    metric::M
end

"""记录第 `step` 步选中边的两个端点。冷却策略更新复用位置，贪心策略无需额外状态。"""
function record!(strategy::Cooldown, u::Int, v::Int, step::Int)
    strategy.block_until[u] = strategy.block_until[v] = step + strategy.window
end

record!(::Greedy, ::Int, ::Int, ::Int) = nothing

"""返回首个冷却结束的就绪位置，否则选最早解除限制者。若均受限且共用端点，返回 0 批量取出。"""
function pick(strategy::Cooldown, q::ReadyQueue, order::AbstractVector{Int})
    net, ready = q.net, q.ready
    block_until = strategy.block_until
    step = length(order) + 1
    fallback = 1
    fallback_release = typemax(Int)
    common_a = 0
    common_b = 0
    for idx in eachindex(ready)
        eid = ready[idx]
        u = net.edge_src[eid]
        v = net.edge_dst[eid]
        release = max(block_until[u], block_until[v])
        if release <= step
            return idx
        end
        if release < fallback_release
            fallback_release = release
            fallback = idx
        end
        if idx == 1
            common_a = u
            common_b = v
        elseif common_a != 0 || common_b != 0
            common_a != 0 && common_a != u && common_a != v && (common_a = 0)
            common_b != 0 && common_b != u && common_b != v && (common_b = 0)
        end
    end
    return common_a != 0 || common_b != 0 ? 0 : fallback
end

"""轮换考察至多 32 条就绪边，返回代价最小的位置。平局时优先触及度数更大的未标记节点。"""
function pick(strategy::Greedy, q::ReadyQueue, order::AbstractVector{Int})
    m, ready, marked = strategy.metric, q.ready, q.marked
    k = length(order) + 1
    best = 0
    score = (typemax(Int), 0, 0, 0)
    for offset in 0:min(31, length(ready)-1)
        idx = mod1(k + offset, length(ready))
        e = ready[idx]
        u, v = m.src[e], m.dst[e]
        degree = !marked[u] ? degreeof(m.neighbors, u) : !marked[v] ? degreeof(m.neighbors, v) : 0
        candidate = (_prefix_cost(m, order, e, k)..., -degree)
        if candidate < score
            score, best = candidate, idx
        end
    end
    return best
end
