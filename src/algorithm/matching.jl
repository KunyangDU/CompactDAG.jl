"""单点桶的前缀与后缀二分图。邻接和左侧项索引共享行指针，左右匹配表用 0 标识未匹配。"""
mutable struct BipartiteGraph
    u::Vector{Int}
    v::Vector{Int}
    adj_idx::Vector{Int}
    left_ptr::Vector{Int}
    left_idx::Vector{Int}
    right_ptr::Vector{Int}
    right_idx::Vector{Int}
    matchL::Vector{Int}
    matchR::Vector{Int}
    coverL::Vector{Bool}
    coverR::Vector{Bool}
end

"""工作任务独占的左右类号映射，跨桶复用。0 表示尚未分配桶内编号。"""
struct BipartiteScratch
    left::Vector{Int}
    right::Vector{Int}
end

BipartiteScratch(n::Int) = BipartiteScratch(zeros(Int, n), zeros(Int, n))

function BipartiteGraph()
    return BipartiteGraph(Int[], Int[], Int[], Int[], Int[], Int[], Int[],
                          Int[], Int[], Bool[], Bool[])
end

"""登记标签并累计其度数，返回按首次出现顺序分配的局部编号。"""
@inline function intern_label!(index::Vector{Int}, labels::Vector{Int},
                               counts::Vector{Int}, key::Int)
    id = index[key]
    if id == 0
        id = length(labels) + 1
        index[key] = id
        push!(labels, key)
        push!(counts, 0)
    end
    counts[id] += 1
    return id
end

"""将桶内前后缀类号映射为局部顶点，构造双侧 CSR 索引并重置匹配及覆盖。"""
function initialize!(gc::BipartiteGraph, terms::Vector{Int},
                     layer::ClassificationLayer, scratch::BipartiteScratch)
    left, right = scratch.left, scratch.right
    m = length(terms)
    m <= typemax(UInt32) || error("group too large for UInt32 CSR indices")
    pairs = Vector{NTuple{2,UInt32}}(undef, m)
    countsL, countsR = Int[], Int[]
    empty!(gc.u)
    empty!(gc.v)
    for (i, t) in enumerate(terms)
        l, r = Int(layer.left[t]), Int(layer.right[t])
        u = intern_label!(left, gc.u, countsL, l)
        v = intern_label!(right, gc.v, countsR, r)
        pairs[i] = (UInt32(u), UInt32(v))
    end
    gc.left_ptr = row_offsets(countsL)
    gc.right_ptr = row_offsets(countsR)
    gc.adj_idx = Vector{Int}(undef, m)
    gc.left_idx = Vector{Int}(undef, m)
    gc.right_idx = Vector{Int}(undef, m)
    lp, rp = copy(gc.left_ptr), copy(gc.right_ptr)
    @inbounds for (i, (u, v)) in enumerate(pairs)
        gc.adj_idx[lp[u]] = v
        gc.left_idx[lp[u]] = i
        gc.right_idx[rp[v]] = i
        lp[u] += 1
        rp[v] += 1
    end
    gc.matchL = zeros(Int, length(gc.u))
    gc.matchR = zeros(Int, length(gc.v))
    gc.coverL = fill(false, length(gc.u))
    gc.coverR = fill(false, length(gc.v))
    # 只清空本桶访问的标签。
    for u in gc.u
        scratch.left[u] = 0
    end
    for v in gc.v
        scratch.right[v] = 0
    end
    return gc
end

"""沿 BFS 分层寻找最短增广路，成功时沿途更新双侧匹配，失败时剪去当前左顶点。"""
@inline function _hk_dfs!(u::Int, dist::Vector{Int}, dist_nil::Int,
                           adj_ptr::Vector{Int}, adj_idx::Vector{Int},
                           matchL::Vector{Int}, matchR::Vector{Int})
    @inbounds for p in adj_ptr[u]:(adj_ptr[u + 1] - 1)
        v = adj_idx[p]
        w = matchR[v]
        if w == 0
            if dist[u] + 1 == dist_nil
                matchR[v] = u
                matchL[u] = v
                return true
            end
        elseif dist[w] == dist[u] + 1 &&
               _hk_dfs!(w, dist, dist_nil, adj_ptr, adj_idx, matchL, matchR)
            matchR[v] = u
            matchL[u] = v
            return true
        end
    end
    dist[u] = -1
    return false
end

"""从未匹配的左顶点出发建立交替路分层，返回最短增广层数，找不到时返回 `typemax(Int)`。"""
function _hk_bfs!(adj_ptr::Vector{Int}, adj_idx::Vector{Int},
                  matchL::Vector{Int}, matchR::Vector{Int},
                  dist::Vector{Int}, queue::Vector{Int})
    fill!(dist, -1)
    empty!(queue)
    for u in eachindex(matchL)
        if matchL[u] == 0
            dist[u] = 0
            push!(queue, u)
        end
    end

    dist_nil = typemax(Int)
    head = 1
    @inbounds while head <= length(queue)
        u = queue[head]
        head += 1
        du = dist[u]
        du < dist_nil || continue
        for p in adj_ptr[u]:(adj_ptr[u + 1] - 1)
            v = adj_idx[p]
            w = matchR[v]
            if w == 0
                dist_nil = du + 1
            elseif dist[w] < 0
                dist[w] = du + 1
                push!(queue, w)
            end
        end
    end
    return dist_nil
end

"""用 Hopcroft–Karp 从空匹配开始更新 `matchL` 和 `matchR`，返回最大匹配大小。"""
function max_matching!(gc::BipartiteGraph)
    nl = length(gc.u)
    gc.matchL .= 0
    gc.matchR .= 0

    dist = Vector{Int}(undef, nl)
    queue = Int[]
    matching = 0
    while true
        dist_nil = _hk_bfs!(gc.left_ptr, gc.adj_idx, gc.matchL, gc.matchR, dist, queue)
        dist_nil == typemax(Int) && break
        for u in 1:nl
            if gc.matchL[u] == 0 &&
               _hk_dfs!(u, dist, dist_nil, gc.left_ptr, gc.adj_idx, gc.matchL, gc.matchR)
                matching += 1
            end
        end
    end
    return matching
end

"""在最大匹配上从未匹配左顶点做交替搜索。将左侧不可达点和右侧可达点写入最小点覆盖，返回原图。"""
function min_vertex_cover!(gc::BipartiteGraph)
    nl, nr = length(gc.u), length(gc.v)
    reachableL = falses(nl)
    reachableR = falses(nr)
    stack = Int[]

    for u in 1:nl
        if gc.matchL[u] == 0
            reachableL[u] = true
            push!(stack, u)
        end
    end

    while !isempty(stack)
        u = pop!(stack)
        for p in gc.left_ptr[u]:(gc.left_ptr[u + 1] - 1)
            v = gc.adj_idx[p]
            reachableR[v] && continue
            reachableR[v] = true
            w = gc.matchR[v]
            if w != 0 && !reachableL[w]
                reachableL[w] = true
                push!(stack, w)
            end
        end
    end

    for u in 1:nl
        gc.coverL[u] = !reachableL[u]
    end
    for v in 1:nr
        gc.coverR[v] = reachableR[v]
    end
    return gc
end
