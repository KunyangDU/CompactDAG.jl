"""生成满足标记规则的边编号序列。窗口大于 1 且有多条边时，比较三种候选顺序的局部优化结果。"""
function _frontier_order(net::LayeredIndex, i::Integer, j::Integer, window::Integer)
    _check_layer_order(i, j, length(net.layers))
    window >= 1 || throw(ArgumentError("window 必须 ≥ 1，实为 $(window)"))
    i, j, window = Int(i), Int(j), Int(min(window, typemax(Int)))
    baseline = schedule!(ReadyQueue(net, i, j), Cooldown(net, window))
    (window == 1 || length(baseline) < 2) && return baseline
    m = QueueMetric(net, i, j, window, length(baseline))
    # 耗时不均时，超过 window 的路径仍可能重叠。用更宽的 cooldown
    # 生成另一条候选，但所有候选均按调用方指定的 window 评分。
    left, right = net.layers[i], net.layers[j]
    best = _refine_order!(m, baseline, left, right)
    score = _queue_cost(m, best)
    for strategy in (Greedy(m), Cooldown(net, 2 * min(window, length(best))))
        candidate = schedule!(ReadyQueue(net, i, j), strategy)
        _refine_order!(m, candidate, left, right)
        cost = _queue_cost(m, candidate)
        if cost < score
            best, score = candidate, cost
        end
    end
    return best
end

"""
    frontierpaths(dag, i, j, window=1)

为 `1 ≤ i ≤ j ≤ L+2` 内的每条边生成一个两点 `DirectedPath`，按传播顺序返回。
同层查询返回空向量。两端层初始已标记，每次选出的边至少有一个端点
已标记，选出后标记两个端点。每条边恰好出现一次。
每条路径至少有一个端点属于边界层或此前某条路径，无需与紧邻的上一条路径相连。

`window ≥ 1` 通常取并发工作数。默认值 1 按就绪队列推进，较大值会尽量
错开共享端点的路径。标记只描述队列顺序，不保证先前路径上的计算已经完成。
调用方负责运行时依赖与互斥。需要跨多条边的完整路径时用 `parallelpaths`。
"""
function frontierpaths(dag::DAG, i::Integer, j::Integer, window::Integer = 1)
    net = dag.pathindex
    paths = Vector{pathtype(net, Val(1))}()
    order = _frontier_order(net, i, j, window)
    sizehint!(paths, length(order))
    for eid in order
        push!(paths, makepath(net, eid))
    end
    return paths
end
