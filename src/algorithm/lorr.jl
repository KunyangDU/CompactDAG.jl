"""按桶编号存储已完成的划分。`offsets[l]` 指向格点 `l` 的首桶。"""
struct LorRWorkspace
    offsets::Vector{Int}
    partitions::Vector{Vector{Vector{Int}}}
end

"""依次展开格点 `l` 的各个桶，返回不复制成员向量的分组迭代器。"""
function groups(::LorRalgo, ws::LorRWorkspace, l::Int)
    buckets = view(ws.partitions, ws.offsets[l]:ws.offsets[l+1]-1)
    return Iterators.flatten(buckets)
end

"""在同一单点类内求最少分组。若全部项共享任一侧则直接返回一组，否则计算二分图最小点覆盖。"""
function partition_bucket(layer::ClassificationLayer, terms::Vector{Int},
                          scratch::BipartiteScratch, to::TimerOutput)
    # 共用任一端时，一个覆盖点就足够。
    same_left = same_right = true
    left, right = layer.left[first(terms)], layer.right[first(terms)]
    for t in terms
        same_left &= layer.left[t] == left
        same_right &= layer.right[t] == right
        (same_left || same_right) || break
    end
    (same_left || same_right) && return [terms]

    @timeit to "bipartite" begin
        gc = BipartiteGraph()
        @timeit to "initialize!" initialize!(gc, terms, layer, scratch)
        @timeit to "max_matching!" max_matching!(gc)
        @timeit to "min_vertex_cover!" min_vertex_cover!(gc)
    end  # bipartite

    return @timeit to "cover_extract" partition_cover(gc, terms)
end

"""将覆盖点转换为互不重叠的 term 组。两端均被选中时左侧优先，这一约定保证跨格点的共享方向一致。"""
function partition_cover(gc::BipartiteGraph, terms::Vector{Int})
    result = Vector{Int}[]
    assigned = falses(length(terms))
    # 两端都在覆盖内时优先左侧。该顺序保证跨层共享方向一致。
    for (cover, ptr, idx) in ((gc.coverL, gc.left_ptr, gc.left_idx),
                              (gc.coverR, gc.right_ptr, gc.right_idx))
        for v in eachindex(cover)
            cover[v] || continue
            members = Int[]
            for p in ptr[v]:ptr[v+1]-1
                i = idx[p]
                assigned[i] && continue
                push!(members, terms[i])
                assigned[i] = true
            end
            isempty(members) || push!(result, members)
        end
    end
    return result
end

"""按格点和单点类号划分 term，返回各格点起始偏移和有序的 `(格点, term 下标向量)` 作业。"""
function site_buckets(c::Classification)
    jobs = Tuple{Int,Vector{Int}}[]
    offsets = Int[1]
    for l in 1:nsites(c)
        site = c[l].site
        counts = zeros(Int, maximum(site))
        for id in site
            counts[id] += 1
        end
        buckets = [sizehint!(Int[], n) for n in counts]
        for t in eachindex(site)
            push!(buckets[site[t]], t)
        end
        for terms in buckets
            push!(jobs, (l, terms))
        end
        push!(offsets, length(jobs)+1)
    end
    return offsets, jobs
end

"""并行处理单点桶，每个工作任务独占匹配缓冲和计时器。按桶编号写回，避免完成顺序影响节点顺序。"""
function workspace(::LorRalgo, c::Classification, nworker::Int, to::TimerOutput)
    @timeit to "workspace" begin
        offsets, jobs = site_buckets(c)
        partitions = Vector{Vector{Vector{Int}}}(undef, length(jobs))
        workers = min(nworker, Threads.nthreads(), length(jobs))
        timers = [TimerOutput() for _ in 1:workers]
        next = Threads.Atomic{Int}(1)
        function work(k::Int)
            # 工作区跟随任务，线程迁移不影响所有权。写入顺序由桶编号决定。
            scratch = BipartiteScratch(nterms(c))
            while true
                job = Threads.atomic_add!(next, 1)
                job > length(jobs) && break
                l, terms = jobs[job]
                partitions[job] = partition_bucket(c[l], terms, scratch, timers[k])
            end
        end
        run_workers(work, workers)
        for timer in timers
            merge!(to, timer; tree_point=["workspace"])
        end
        return LorRWorkspace(offsets, partitions)
    end
end
