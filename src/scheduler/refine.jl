"""计算交换相邻位置 `k` 与 `k+1` 后的代价增量。两者间距不变，只需比较两侧邻域。"""
function _swap_delta(m::QueueMetric, order::AbstractVector{Int}, k::Int)
    a, b = order[k], order[k+1]
    delta = (0, 0, 0)
    for side in (-1, 1)
        x, y = side == -1 ? (a,b) : (b,a)
        limit = side == -1 ? k-1 : length(order)-k-1
        for d in 1:min(limit, length(m.weights))
            f = order[side == -1 ? k-d : k+1+d]
            # 一步距离变化只需计算一次图距离。
            dw = m.weights[d] - (d < length(m.weights) ? m.weights[d+1] : 0)
            dc = Int(d == m.window-1)
            delta = delta .+ _pair_cost(m, y, f, dc, dw) .- _pair_cost(m, x, f, dc, dw)
        end
    end
    return delta
end

"""从右向左尝试把边提前至多 `min(window, 8)` 位。仅当新位置之前已有一个端点被标记且代价下降时保留移动。原地更新并返回队列。"""
function _refine_order!(m::QueueMetric, order::Vector{Int},
                        left::AbstractVector{Int}, right::AbstractVector{Int})
    counts = zeros(Int, length(m.layer))
    counts[left] .= 1
    counts[right] .= 1
    function count_edge!(e::Int, inc::Int)
        counts[m.src[e]] += inc
        counts[m.dst[e]] += inc
    end
    for e in order
        count_edge!(e, 1)
    end
    for p in reverse(eachindex(order))
        e = order[p]
        count_edge!(e, -1)
        best = pos = p
        delta = bestdelta = (0, 0, 0)
        for k in (p-1):-1:max(1, p - min(m.window, 8))
            count_edge!(order[k], -1)
            if counts[m.src[e]] == counts[m.dst[e]] == 0
                count_edge!(order[k], 1)
                break
            end
            delta = delta .+ _swap_delta(m, order, k)
            order[k+1], order[k] = order[k], e
            pos = k
            if delta < bestdelta
                bestdelta, best = delta, k
            end
        end
        for k in pos:(best-1)
            order[k] = order[k+1]
        end
        order[best] = e
        for k in pos:(p-1)
            count_edge!(order[k], 1)
        end
    end
    return order
end
