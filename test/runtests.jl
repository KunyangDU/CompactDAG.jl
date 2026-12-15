using Test
using CompactDAG

# ─────────────────────────────────────────────────────────────────────────────
# 纯对象测试：不依赖 TenetKit / TensorKit / 算符 / 张量。
# 对象只用 Vector{Int}/Vector{String}，等价关系走包内默认钩子
# （lclasskey = t[1:b] / rclasskey = t[b+1:end] / sclasskey = t[l]）。
# ─────────────────────────────────────────────────────────────────────────────


# 辅助：组合与 all-to-all 对象
function _combinations(n::Int, k::Int)
    out = Vector{Vector{Int}}()
    cur = Int[]
    function rec(start)
        if length(cur) == k
            push!(out, copy(cur))
            return
        end
        for i in start:n
            push!(cur, i)
            rec(i + 1)
            pop!(cur)
        end
    end
    rec(1)
    return out
end

function _all2all_objects(L::Int, orders, prefix::String)
    objs = Vector{String}[]
    for k in orders
        for inds in _combinations(L, k)
            v = fill("", L)
            for i in inds
                v[i] = "$(prefix)$(k)"
            end
            push!(objs, v)
        end
    end
    return objs
end


function _window_conflicts(net, order, W)
    c = 0
    for a in 1:length(order)
        e = order[a]
        eu = net.edge_src[e]
        ev = net.edge_dst[e]
        for b in (a + 1):min(length(order), a + W - 1)
            f = order[b]
            fu = net.edge_src[f]
            fv = net.edge_dst[f]
            (eu == fu || eu == fv || ev == fu || ev == fv) && (c += 1)
        end
    end
    return c
end

# 三参 W 构造测试：W(fromval, toval, w)
struct HookPayload
    v::Int
end
struct HookWeight
    v::Float64
end
HookWeight(a::HookPayload, b::HookPayload, w::Float64) =
    HookWeight(w + a.v + b.v)

HookWeight(::Nothing, ::HookPayload, w::Float64) = HookWeight(w)
HookWeight(::HookPayload, ::Nothing, w::Float64) = HookWeight(w)

struct UnaryWeight
    v::Float64
end

const OBJS = [[1, 2, 1], [1, 2, 3], [3, 2, 3], [2, 2, 3]]
const WEIGHTS = [1.0, 1.0, 0.5, 2.0]
const 𝒻 = (l, ts) -> OBJS[ts[1]][l]

@testset "CompactDAG" begin

    @testset "classify: 默认钩子与编号规则" begin
        ss = ["abc", "abd"]
        c = CompactDAG.classify(ss)
        lc, rc, sc = c.left, c.right, c.site

        @test size(lc) == (4, 2)
        @test size(rc) == (4, 2)
        @test size(sc) == (3, 2)

        # sclass[l, t] = t[l]：前两个字符相同，第三个字符不同
        @test sc == [1 1; 1 1; 1 2]
        # lclass[b+1, t] = t[1:b]，b=0..3
        @test lc == [1 1; 1 1; 1 1; 1 2]
        # rclass[b+1, t] = t[b+1:end]，b=0..3
        @test rc == [1 2; 1 2; 1 2; 1 1]

        # b=0 的前缀与 b=L 的后缀都是空串，必须同类
        @test lc[1, :] == fill(1, 2)
        @test rc[end, :] == fill(1, 2)

        explicit = CompactDAG.classify(ss; recurrence=false)
        @test (explicit.left, explicit.right, explicit.site) == (lc, rc, sc)
        @test_throws ErrorException CompactDAG.classify(String[])
        @test_throws ErrorException CompactDAG.classify(["ab", "abc"])
        @test_throws ErrorException CompactDAG.classify([""])
    end

    @testset "construct: LorR" begin
        dag, to = construct(DAG{Int,Float64}, OBJS, WEIGHTS, LorRalgo(), 𝒻; nworker = 1)

        @test to isa CompactDAG.TimerOutput
        @test graphsize(dag) == 9
        @test layersize(dag) == (1, 3, 2, 2, 1)
        @test sum(layersize(dag)) == graphsize(dag)
        @test map(length, CompactDAG.layers(dag)) == [1, 3, 2, 2, 1]
        @test length(CompactDAG.paths(dag)) == 4
        @test length(CompactDAG.nodes(dag)) == graphsize(dag)
        @test length(CompactDAG.edges(dag)) == 11

        # solo 边放系数，其余为 1.0
        @test sort([e.weight for e in CompactDAG.edges(dag)]) ==
              [0.5, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 2.0]

        @test typeof(dag.source) == CompactDAG.DirectedNode{Int, CompactDAG.DirectedEdge{Int,Float64}}
        @test typeof(dag.sink) == CompactDAG.DirectedNode{Int, CompactDAG.DirectedEdge{Int,Float64}}

        # 图类型和实例均可查询 W / T
        algo = LorRalgo()
        @test edgeweight(dag) === Float64
        @test nodepayload(dag) === Int

        dag_rec, _ = construct(DAG{Int,Float64}, OBJS, WEIGHTS, algo, 𝒻; nworker = 1, recurrence = false)
        @test graphsize(dag_rec) == graphsize(dag)
        @test layersize(dag_rec) == layersize(dag)
        @test sort([e.weight for e in CompactDAG.edges(dag_rec)]) ==
              sort([e.weight for e in CompactDAG.edges(dag)])
    end

    @testset "W(fromval,toval,w): 按两端 payload 决定权重" begin
        𝒻_hook = (l, ts) -> HookPayload(OBJS[ts[1]][l])
        dag_h, _ = construct(DAG{HookPayload,HookWeight}, OBJS, ones(4), LorRalgo(),
                             𝒻_hook; nworker = 1)
        n_inter = 0
        for e in CompactDAG.edges(dag_h)
            (e.from.val === nothing || e.to.val === nothing) && continue
            n_inter += 1
            @test e.weight.v == 1.0 + e.from.val.v + e.to.val.v
        end
        @test n_inter > 0
    end

    @testset "construct: LandR" begin
        dag, to = construct(DAG{Int,Number}, OBJS, ones(length(OBJS)), LandRalgo(), 𝒻)

        @test to isa CompactDAG.TimerOutput
        @test graphsize(dag) == 10
        @test layersize(dag) == (1, 3, 2, 3, 1)
        @test sum(layersize(dag)) == graphsize(dag)
        @test map(length, CompactDAG.layers(dag)) == [1, 3, 2, 3, 1]
        @test length(CompactDAG.paths(dag)) == 4
        @test length(CompactDAG.edges(dag)) == 12

        # LandR 的层间边使用单位系数
        @test all(e.weight == 1 for e in CompactDAG.edges(dag))
        @test typeof(dag.source) == CompactDAG.DirectedNode{Int, CompactDAG.DirectedEdge{Int,Number}}

        algo = LandRalgo()
        @test edgeweight(dag) === Number
        @test nodepayload(dag) === Int

        dag_rec, _ = construct(DAG{Int,Number}, OBJS, ones(length(OBJS)), algo, 𝒻; recurrence = false)
        @test graphsize(dag_rec) == graphsize(dag)
        @test layersize(dag_rec) == layersize(dag)
    end

    @testset "term-preserving: 路径 ⟺ 对象" begin
        for algo in (LorRalgo(), LandRalgo())
            dag = algo isa LorRalgo ?
                  first(construct(DAG{Int,Float64}, OBJS, WEIGHTS, algo, 𝒻; nworker = 1)) :
                  first(construct(DAG{Int,Number}, OBJS, ones(length(OBJS)), algo, 𝒻))

            # 每条 source→sink 路径的 payload 序列都是某个对象，且不重不漏
            seqs = [Tuple(n.val for n in p[2:(end - 1)]) for p in CompactDAG.paths(dag)]
            @test length(seqs) == length(OBJS)
            @test length(Set(seqs)) == length(seqs)
            @test Set(seqs) == Set(Tuple.(OBJS))

            # 同一节点上所有项在该格点的元素必须相同（payload 不是合成值）
            layers = CompactDAG.layers(dag)
            @test layers[1] == [dag.source]
            @test layers[end] == [dag.sink]
            for l in 2:(length(layers) - 1)
                @test all(n -> n.val !== nothing, layers[l])
            end
            # 第一层与最后一层的 payload 分别等于对象的第一个/最后一个元素的**去重集合**
            # （节点是压缩后的，不同对象在同一格点可共用节点）
            @test sort(unique([n.val for n in layers[2]])) ==
                  sort(unique([o[1] for o in OBJS]))
            @test sort(unique([n.val for n in layers[end - 1]])) ==
                  sort(unique([o[end] for o in OBJS]))
        end
    end

    @testset "哨兵与遍历" begin
        dag, _ = construct(DAG{Int,Float64}, OBJS, WEIGHTS, LorRalgo(), 𝒻; nworker = 1)
        src, dst = dag.source, dag.sink

        @test CompactDAG.issentinel(src) && CompactDAG.issentinel(dst)
        @test !CompactDAG.issentinel(src.out_edges[1].to)

        # CompactDAG.child / parent 返回 (edge, node) 对
        @test length(CompactDAG.child(src)) == 3
        @test length(parent(dst)) == 2
        @test CompactDAG.child(src)[1] isa Tuple

        # 路径从 source 到 sink，且中间层数 = L
        for p in CompactDAG.paths(dag)
            @test p[1] === src && p[end] === dst
            @test length(p) == 3 + 2       # L = 3
        end
    end

    @testset "建图只返回完整的只读拓扑" begin
        @test_throws MethodError construct(DAG{Int,UnaryWeight}, OBJS, ones(4), LandRalgo(), 𝒻)
        for algo in (LandRalgo(), LorRalgo())
            dag, timer = construct(DAG{Int,Float64}, OBJS, ones(4), algo, 𝒻)
            for key in ("classify", "workspace", "nodes_edges")
                @test haskey(timer, key)
            end
            @test !ismutabletype(typeof(dag))
            @test !applicable(DAG, dag.source, dag.sink)
            net = dag.pathindex
            edge = first(dag.source.out_edges)
            @test edge.from === dag.source
            @test edge === first(edge.to.in_edges)
            @test_throws ErrorException edge.to = dag.sink
            @test_throws MethodError push!(dag.source.out_edges, edge)
            for v in (dag.sink.in_edges, net.nodes, net.edges, net.edge_src,
                      net.layers, net.layers[1], net.maps, net.maps[1].fwd_edge)
                @test_throws Base.CanonicalIndexError v[1] = v[1]
            end
            widths = layersize(dag)
            empty!(CompactDAG.layers(dag)[2])
            empty!(CompactDAG.nodes(dag))
            empty!(CompactDAG.edges(dag))
            other, _ = construct(DAG{Int,Float64}, [[1]], ones(1), algo, 𝒻)
            @test layersize(other) == (1, 1, 1)
            @test other.source !== dag.source
            @test layersize(dag) == widths
            @test length(parallelpaths(dag, 1, length(widths))) == length(OBJS)
        end
    end

    @testset "BipartiteGraph: 最大匹配与最小点覆盖" begin
        scratch = CompactDAG.BipartiteScratch(7)
        gc = CompactDAG.BipartiteGraph()
        for (pairs, n) in (([(1,1), (1,2), (2,1)], 2), ([(7,3)], 1),
                           ([(1,2), (1,3)], 1), ([(1,1), (2,2)], 2))
            layer = CompactDAG.ClassificationLayer(first.(pairs), last.(pairs), ones(Int, length(pairs)))
            CompactDAG.initialize!(gc, collect(eachindex(pairs)), layer, scratch)
            @test all(iszero, scratch.left) && all(iszero, scratch.right)
            @test CompactDAG.max_matching!(gc) == n
            CompactDAG.min_vertex_cover!(gc)
            @test sum(gc.coverL) + sum(gc.coverR) == n
            @test all(gc.coverL[u] || gc.coverR[gc.adj_idx[i]]
                      for u in eachindex(gc.u) for i in gc.left_ptr[u]:gc.left_ptr[u+1]-1)
        end
    end

    @testset "nworker 确定性" begin
        d1, _ = construct(DAG{Int,Float64}, OBJS, WEIGHTS, LorRalgo(), 𝒻; nworker = 1)
        d4, _ = construct(DAG{Int,Float64}, OBJS, WEIGHTS, LorRalgo(), 𝒻; nworker = 4)

        @test map(length, CompactDAG.layers(d1)) == map(length, CompactDAG.layers(d4))
        @test sort([e.weight for e in CompactDAG.edges(d1)]) ==
              sort([e.weight for e in CompactDAG.edges(d4)])
        @test [Tuple(n.val for n in p[2:(end - 1)]) for p in CompactDAG.paths(d1)] ==
              [Tuple(n.val for n in p[2:(end - 1)]) for p in CompactDAG.paths(d4)]
    end

    @testset "错误路径" begin
        # weights 长度不对
        @test_throws ErrorException construct(DAG{Int,Float64}, OBJS, [1.0], LorRalgo(), 𝒻)
        # LandR 只接受单位系数
        @test_throws ArgumentError construct(DAG{Int,Number}, OBJS, WEIGHTS, LandRalgo(), 𝒻)
        # 空对象
        @test_throws ErrorException construct(DAG{Int,Float64}, Int[], Float64[], LorRalgo(), 𝒻)
        # 系数无处安放（两条完全相同的项、只有系数不同）
        @test_throws ErrorException construct(DAG{Int,Float64}, [[1, 1], [1, 1]], [1.0, 2.0],
                                              LorRalgo(), (l, ts) -> 1; nworker = 1)
        # 𝒻 的返回类型与 T 不符
        @test_throws ErrorException construct(DAG{Int,Number}, [[1, 1]], [1], LandRalgo(),
                                              (l, ts) -> "not an Int")
    end

    @testset "DirectedPath / parallelpaths / frontierpaths / orientate" begin
        dag, _ = construct(DAG{Int,Float64}, OBJS, WEIGHTS, LorRalgo(), 𝒻; nworker = 1)
        layers = CompactDAG.layers(dag)
        L = length(layers)
        allp = CompactDAG.paths(dag)

        # parallelpaths: 常用 M = j-i = 1,2,3（0/1/2 点 action）
        for M in 1:3
            i0 = 1
            j0 = i0 + M
            interval = parallelpaths(dag, i0, j0)
            for t in interval
                @test nnodes(t) == M + 1
                @test nedges(t) == M
                @test length(t.indices) == M + 1
                @test length(t.locks) == M + 1
                @test length(t.nodevals) == M + 1
                @test length(t.edgeweights) == M
                @test all(l isa ReentrantLock for l in t.locks)
                @test t.nodevals[1] === nothing
                @test t.nodevals[end] !== nothing
                @test all(1 <= t.indices[k] <= length(layers[k]) for k in 1:(M + 1))
            end
        end
        # 不限制 M：M=0 与 M>3 仍走通用路径
        fii = parallelpaths(dag, 3, 3)
        @test length(fii) == length(layers[3])
        @test all(nnodes(t) == 1 && nedges(t) == 0 for t in fii)
        @test all(isempty(t.edgeweights) for t in fii)

        full_paths = parallelpaths(dag, 1, L)
        @test length(full_paths) == length(allp)
        @test all(nnodes(t) == L && nedges(t) == L - 1 for t in full_paths)
        @test Set(t.nodevals for t in full_paths) ==
              Set(Tuple(n.val for n in p) for p in allp)

        # Val(M) 入口：M 进类型，返回类型具体
        fixed_paths = @inferred parallelpaths(dag, Val(2), 2, 4)
        @test all(nnodes(t) == 3 && nedges(t) == 2 for t in fixed_paths)
        dtv = @inferred orientate(parallelpaths(dag, Val(2), 2, 4), 2, 4)
        @test length(dtv) == length(layers[4])
        @test_throws ArgumentError parallelpaths(dag, Val(2), 2, 3)

        # frontierpaths: 每条 edge 一个 单边路径；全图覆盖全部边
        frontier = frontierpaths(dag, 1, L)
        @test length(frontier) == length(CompactDAG.edges(dag))
        @test all(nnodes(t) == 2 && nedges(t) == 1 for t in frontier)
        @test all(length(t.locks) == 2 && all(l isa ReentrantLock for l in t.locks)
                  for t in frontier)

        # 与逐层 parallelpaths 的 单边路径 多重集比较（不依赖 node/edge 对象）
        expected_edges = Any[]
        for l in 1:(L - 1)
            append!(expected_edges, parallelpaths(dag, l, l + 1))
        end
        @test length(frontier) == length(expected_edges)
        cnt = Dict{Any,Int}()
        for t in expected_edges
            key = (t.nodevals, t.edgeweights, t.indices)
            cnt[key] = get(cnt, key, 0) + 1
        end
        for t in frontier
            key = (t.nodevals, t.edgeweights, t.indices)
            cnt[key] -= 1
        end
        @test all(iszero, values(cnt))

        inner_edges = frontierpaths(dag, 2, L - 1)
        expected_inner = Any[]
        for l in 2:(L - 2)
            append!(expected_inner, parallelpaths(dag, l, l + 1))
        end
        @test length(inner_edges) == length(expected_inner)
        for t in inner_edges
            @test nnodes(t) == 2 && nedges(t) == 1
            @test all(1 <= t.indices[k] <= length(layers[2 + k - 1]) for k in 1:2)
        end


        # 并发窗口避让：window=1 与 window=4 的合法性和冲突数
        net = dag.pathindex
        node_id = IdDict(n => i for (i, n) in enumerate(net.nodes))
        order1 = CompactDAG._frontier_order(net, 1, L, 1)
        order4 = CompactDAG._frontier_order(net, 1, L, 4)
        @test sort(order4) == collect(1:length(net.edges))
        @test_throws ArgumentError CompactDAG._frontier_order(net, 1, L, 0)

        marked_o = falses(length(net.nodes))
        for n in layers[1]
            marked_o[node_id[n]] = true
        end
        for n in layers[L]
            marked_o[node_id[n]] = true
        end
        for eid in order4
            @test marked_o[net.edge_src[eid]] || marked_o[net.edge_dst[eid]]
            marked_o[net.edge_src[eid]] = true
            marked_o[net.edge_dst[eid]] = true
        end
        @test length(order4) == length(order1)
        @test _window_conflicts(net, order4, 4) <=
              _window_conflicts(net, order1, 4)
        @test length(frontierpaths(dag, 1, L, 4)) == length(net.edges);

        @test isempty(frontierpaths(dag, 3, 3))
        @test_throws ArgumentError parallelpaths(dag, 0, 2)
        @test_throws ArgumentError frontierpaths(dag, 2, L + 1)

        # orientate: 输入 parallelpaths 结果，按有向终点 j 分组
        flat = parallelpaths(dag, 2, L - 1)
        dt = orientate(flat, 2, L - 1)
        @test length(dt) == length(layers[L - 1])
        @test sum(length, dt) == length(flat)
        for (k, paths) in enumerate(dt)
            @test all(t.indices[end] == k for t in paths)
            for t in paths
                @test nnodes(t) == L - 2
                @test nedges(t) == L - 3
            end
        end

        # i > j：路径仍按 (j,...,i) 从小到大保存，但按有向终点 j 的 indices[1] 分组
        fwd2 = parallelpaths(dag, 2, L)
        rev = orientate(fwd2, L, 2)
        @test length(rev) == length(layers[2])
        @test sum(length, rev) == length(fwd2)
        for (k, paths) in enumerate(rev)
            @test all(t.indices[1] == k for t in paths)
            for t in paths
                @test nnodes(t) == L - 1
                @test nedges(t) == L - 2
                @test t.nodevals[1] !== nothing
                @test t.nodevals[end] === nothing
            end
        end
        revv = @inferred orientate(fwd2, L, 2)
        @test sum(length, revv) == length(fwd2)

        dtfull = orientate(parallelpaths(dag, 1, L), 1, L)
        @test length(dtfull) == 1
        @test length(dtfull[1]) == length(allp)
        @test all(t.indices[end] == 1 for t in dtfull[1])

        flatii = parallelpaths(dag, 3, 3)
        dtii = orientate(flatii, 3, 3)
        @test length(dtii) == length(layers[3])
        @test all(length(v) == 1 && nnodes(v[1]) == 1 && nedges(v[1]) == 0
                  for v in dtii)
        @test_throws ArgumentError orientate(flat, 2, 0)
        @test_throws ArgumentError orientate(flat, L, 0)
        @test_throws ArgumentError orientate(flat, L, 2)
        @test_throws ArgumentError orientate(flat, 2, 3)
    end

    @testset "LorR: 16-site all-to-all 1/2/3/4-point" begin
        L = 16
        objs = _all2all_objects(L, 1:4, "O_")
        @test length(objs) == 2516
        weights = ones(length(objs))
        𝒻big = (l, ts) -> objs[ts[1]][l]
        dag, _ = construct(DAG{String,Float64}, objs, weights, LorRalgo(), 𝒻big; nworker = 1)

        # 1+2+3+4 点 all-to-all：term-preserving 且被压缩
        @test graphsize(dag) == 736
        @test map(length, CompactDAG.layers(dag)) ==
              [1, 5, 12, 21, 34, 51, 74, 81, 89, 89, 81, 74, 51, 34, 21, 12, 5, 1]
        @test length(CompactDAG.paths(dag)) == 2516
        @test all(e.weight == 1 for e in CompactDAG.edges(dag))
    end

    @testset "LandR: 16-site all-to-all 2-point" begin
        L = 16
        objs = _all2all_objects(L, 2:2, "O")
        @test length(objs) == 120
        𝒻2 = (l, ts) -> objs[ts[1]][l]

        dag_land, _ = construct(DAG{String,Float64}, objs, ones(length(objs)), LandRalgo(), 𝒻2)
        @test graphsize(dag_land) == 74
        @test map(length, CompactDAG.layers(dag_land)) ==
              [1, 2, 4, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 5, 4, 2, 1]
        @test length(CompactDAG.paths(dag_land)) == 120
        @test all(e.weight == 1 for e in CompactDAG.edges(dag_land))

        # 同一批 2 点项，LorR 只压每层宽度，节点数应更多
        dag_lorr, _ = construct(DAG{String,Float64}, objs, ones(length(objs)),
                                LorRalgo(), 𝒻2; nworker = 1)
        @test graphsize(dag_lorr) == 116
        @test graphsize(dag_land) < graphsize(dag_lorr)
    end


    @testset "拓扑冻结与路径索引" begin
        dag, _ = construct(DAG{Int,Float64}, OBJS, WEIGHTS, LorRalgo(), 𝒻; nworker = 1)
        layers = CompactDAG.layers(dag)
        net = dag.pathindex
        @test net isa CompactDAG.LayeredIndex
        @test length(net.maps) == length(layers) - 1
        for l in 1:length(net.maps)
            m = net.maps[l]
            @test m.nsrc == length(layers[l])
            @test m.ndst == length(layers[l + 1])
            @test length(m.fwd_edge) ==
                  sum(m.fwd_ptr[i + 1] - m.fwd_ptr[i] for i in 1:m.nsrc)
            @test length(m.rev_edge) ==
                  sum(m.rev_ptr[i + 1] - m.rev_ptr[i] for i in 1:m.ndst)
            @test length(m.fwd_edge) == length(m.rev_edge)
            @test all(1 <= eid <= length(net.edges) for eid in m.fwd_edge)
            @test all(1 <= eid <= length(net.edges) for eid in m.rev_edge)
        end
        @test sort(reduce(vcat, [m.fwd_edge for m in net.maps])) ==
              collect(1:length(net.edges))
        @test sort(reduce(vcat, [m.rev_edge for m in net.maps])) ==
              collect(1:length(net.edges))
    end

end

@testset "frontierpaths distance and legal insertions" begin
    CD = CompactDAG
    chain, _ = construct(DAG{Int,Float64}, [ones(Int, 5)], [1], LandRalgo(), (l, ts) -> 1)
    net = chain.pathindex
    m = CD.QueueMetric(net, 1, 7, 3, 6)
    es = [only(map.fwd_edge) for map in net.maps]
    @test [CD._pair_cost(m, es[1], e, 1, 10) for e in es[2:end]] ==
          [(1,10,0), (0,0,40), (0,0,10), (0,0,0), (0,0,0)]

    terms = [[Int(k == i || k == j) for k in 1:12] for i in 1:12 for j in (i+1):12]
    dag, _ = construct(DAG{Int,Float64}, terms, ones(length(terms)), LorRalgo(),
                       (l, ts) -> terms[first(ts)][l]; nworker=1)
    net = dag.pathindex
    improved = false
    for (i,j) in ((1,14), (2,13), (1,6), (6,7)), w in (1,2,4,8,16,150)
        args = (net, i, j, w)
        old = CD.schedule!(CD.ReadyQueue(net, i, j), CD.Cooldown(net, w))
        order = CD._frontier_order(args...)
        @test order == CD._frontier_order(args...)
        @test sort(order) == sort(vcat([net.maps[l].fwd_edge for l in i:(j-1)]...))
        marked = Set(vcat(net.layers[i], net.layers[j]))
        for e in order
            u, v = net.edge_src[e], net.edge_dst[e]
            @test u in marked || v in marked
            push!(marked, u, v)
        end
        if w == 1
            @test order == old
            continue
        end
        m = CD.QueueMetric(net, i, j, w, length(order))
        cost = CD._queue_cost(m, order)
        @test cost[1] == _window_conflicts(net, order, w)
        @test cost <= CD._queue_cost(m, old)
        @test cost <= CD._queue_cost(m, CD.schedule!(CD.ReadyQueue(net, i, j), CD.Greedy(m)))
        improved |= cost[1] < _window_conflicts(net, old, w)
        for k in (1, length(order) ÷ 2, length(order)-1)
            swapped = copy(order)
            swapped[k], swapped[k+1] = order[k+1], order[k]
            @test CD._swap_delta(m, order, k) == CD._queue_cost(m, swapped) .- cost
        end
    end
    @test improved
end

include("properties.jl")
