# julia --project -t8 test/bench_frontierpaths.jl
# 复用排序结果，模拟 FIFO 双锁任务，不模拟张量缩并和环境重入队。
using CompactDAG
const CD = CompactDAG

function runqueue(net, order, workers)
    queue = Channel{Int}(length(order))
    foreach(e -> put!(queue, e), order)
    close(queue)
    jobs = map(1:workers) do _
        Threads.@spawn begin
            waits = 0
            for e in queue
                a = net.nodes[net.edge_src[e]].lock
                b = net.nodes[net.edge_dst[e]].lock
                start = time_ns()
                lock(a)
                lock(b)
                t = time_ns()
                waits += Int(t - start)
                # 每条边固定 20–80 μs，改变排序时保持工作量一致。
                while time_ns() - t < 20_000 * (1 + e % 4)
                end
                unlock(b)
                unlock(a)
            end
            waits
        end
    end
    return sum(fetch, jobs) / 1e6
end

cooldown(net, i, j, w) = CD.schedule!(CD.ReadyQueue(net, i, j), CD.Cooldown(net, w))

function benchmark(terms)
    dag, _ = construct(DAG{Int,Float64}, terms, ones(length(terms)), LorRalgo(),
                       (l, ts) -> terms[first(ts)][l]; nworker=1)
    net = dag.pathindex
    w = Threads.nthreads()
    args = (net, 1, length(net.layers), w)
    old = cooldown(args...)
    new = CD._frontier_order(args...)
    m = CD.QueueMetric(args..., length(old))
    println("edges=$(length(old)) workers=$w")
    for (label, order, sorter) in (("cooldown",old,cooldown), ("optimized",new,CD._frontier_order))
        sort_ms = 1000 * minimum(@elapsed(sorter(args...)) for _ in 1:5)
        println((; label, conflicts=CD._queue_cost(m, order)[1], sort_ms))
        runqueue(net, order, w)
    end
    for pair in ((old,new), (new,old)), order in pair
        runs = [@timed runqueue(net, order, w) for _ in 1:7]
        elapsed_ms = 1000 * sort([r.time for r in runs])[4]
        total_lock_ms = sort([r.value for r in runs])[4]
        println((; label=order === old ? "cooldown" : "optimized", elapsed_ms, total_lock_ms))
    end
end

benchmark([[Int(k == i || k == j) for k in 1:64] for i in 1:64 for j in (i+1):64])
benchmark([fill(i,10) for i in 1:100])
