using Random

struct KeyTerm
    data::Vector{Int}
    mode::Symbol
end
Base.length(t::KeyTerm) = length(t.data)
Base.getindex(t::KeyTerm, i::Int) = t.data[i]
# 仅特化 term 类型的扩展不应与库的默认索引方法产生歧义。
CompactDAG.sclasskey(t::KeyTerm, l) = t.data[l]
CompactDAG.lclasskey(t::KeyTerm, b) =
    t.mode == :coarse ? 0 : t.mode == :split && b == 1 ? t.data : t.data[1:b]
CompactDAG.rclasskey(t::KeyTerm, b) = t.mode == :splitright && b == 2 ? t.data : t.data[b+1:end]

@testset "construction contracts" begin
    a = LorRalgo()
    b = LandRalgo()
    f = (l, ts) -> first(ts)
    @test_throws ArgumentError construct(DAG{Int,Float64}, [[1]], [2.0], a, f)
    @test_throws ErrorException construct(DAG{Int,Float64}, [[1],[1]], ones(2), a, f)
    @test_throws ArgumentError construct(DAG{Int,Float64}, [[1]], [1], b, f; nworker=0)
    @test_throws ArgumentError construct(DAG{Any,Float64}, [[1]], [1], LandRalgo(), (l,t)->nothing)
    @test length(parallelpaths(first(construct(DAG{Int,Float64}, [[1,1],[1,1],[2,1]],ones(3),b,(l,t)->l)),1,4)) == 2
    @test layersize(first(construct(DAG{Int,Float64}, [[1],[2]], ones(2), a, f))) == (1,2,1)
    for mode in (:coarse, :split, :splitright, :valid)
        x = [KeyTerm(mode == :splitright ? [k,0,1] : [1,0,k],mode) for k in 2:3]
        payload = (l,ts) -> x[first(ts)][l]
        c = CompactDAG.classify(x; recurrence=false)
        lc, rc, sc = c.left, c.right, c.site
        @test (lc[end,1] == lc[end,2]) == (mode == :coarse)
        @test (lc[2,1] != lc[2,2]) == (mode in (:split,:splitright))
        @test rc[3,1] != rc[3,2]
        @test sc[2,1] == sc[2,2]
        for args in (([2.0,3.0],a), (ones(2),b))
            d = first(construct(DAG{Int,Float64}, x,args...,payload; nworker=1))
            @test layersize(d)[3] == 1
            explicit = first(construct(DAG{Int,Float64}, x,args...,payload; recurrence=false))
            paths = parallelpaths(explicit,1,5)
            @test sort([t.nodevals[2:4] for t in paths]) == sort([Tuple(t.data) for t in x])
            if last(args) isa LorRalgo
                @test layersize(explicit)[3] == (mode in (:split,:splitright) ? 2 : 1)
                @test Dict(t.nodevals[2:4]=>prod(t.edgeweights) for t in paths) ==
                      Dict(Tuple(t.data)=>w for (t,w) in zip(x,args[1]))
            end
        end
    end
end

@testset "LandR weights" begin
    G = DAG{Int,Float64}
    x = [[1, 2], [1, 3]]
    payload = (l, ts) -> x[first(ts)][l]
    signature(d) = [(p.indices, p.nodevals, p.edgeweights) for p in parallelpaths(d, 1, 4)]
    for recurrence in (true, false)
        explicit, _ = @inferred construct(G, x, view(ones(Int, 2), :), LandRalgo(), payload; recurrence, nworker=1)
        floatdag, _ = @inferred construct(G, x, ones(2), LandRalgo(), payload; recurrence, nworker=1)
        @test signature(explicit) == signature(floatdag)
        @test all(p -> all(isone, p.edgeweights), parallelpaths(explicit, 1, 4))
    end
    for weights in ([1.0, 0.5], [0, 1], [1, -1], [1, NaN], [1, missing])
        @test_throws ArgumentError construct(G, x, weights, LandRalgo(), payload)
    end
    for weights in (Float64[], [1], [1, 1, 1])
        @test_throws ErrorException construct(G, x, weights, LandRalgo(), payload)
    end
    @test_throws MethodError construct(G, x, nothing, LandRalgo(), payload)
    @test_throws MethodError construct(G, x, LandRalgo(), payload)
    @test_throws MethodError construct(G, x, LorRalgo(), payload)
    @test_throws ArgumentError construct(G, [[1], [1]], [1, 2], LandRalgo(), payload)
    unit, _ = construct(G, [[1], [1]], [1+0im, 1+0im], LandRalgo(), payload)
    @test layersize(unit) == (1, 1, 1)
end

# 系数与边权是不同的非数值类型。比较单位元时忽略标签。
struct TaggedCoeff
    value::Int
    tag::Symbol
end
Base.one(::Type{TaggedCoeff}) = TaggedCoeff(1, :unit)
Base.isequal(a::TaggedCoeff, b::TaggedCoeff) = isequal(a.value, b.value)
Base.hash(a::TaggedCoeff, h::UInt) = hash(a.value, h)
Base.isone(a::TaggedCoeff) = isequal(a, one(TaggedCoeff))

mutable struct StoredWeight
    value::Int
    StoredWeight(c::TaggedCoeff) = new(c.value)
end
CompactDAG.edgevalue(::Type{StoredWeight}, a, b, w::TaggedCoeff) = StoredWeight(w)


@testset "Non-numeric coefficients and independent unit weights" begin
    G = DAG{Int,StoredWeight}
    unit = TaggedCoeff(1, :input)
    other = TaggedCoeff(2, :input)
    @test isone(unit) && !isequal(unit, 1)
    for algo in (LandRalgo(), LorRalgo())
        f = (l, ts) -> l
        d, _ = construct(G, [[1]], [unit], algo, f)
        p = only(parallelpaths(d, 1, 3))
        @test all(w -> w.value == 1, p.edgeweights)
        @test p.edgeweights[1] !== p.edgeweights[2]
        @test_throws ArgumentError construct(G, [[1]], [other], algo, f)
        @test_throws ArgumentError construct(G, [[1]], [missing], algo, f)

        x = [[1, 2, 3], [1, 2, 4]]
        weights = algo isa LorRalgo ? [unit, other] : [unit, unit]
        g, _ = construct(G, x, weights, algo, (l, ts) -> x[first(ts)][l])
        paths = parallelpaths(g, 1, 5)
        @test Dict(q.nodevals[4] => prod(w.value for w in q.edgeweights) for q in paths) ==
              Dict(3 => 1, 4 => weights[2].value)
        @test paths[1].edgeweights[2] === paths[2].edgeweights[2]
        edges = CompactDAG.edges(g)
        @test length(Set(objectid(e.weight) for e in edges)) == length(edges)
    end
end

# 只有三参构造。W 不提供 one、isone 或从系数直接转换的构造方法。
struct EndpointWeight
    left::Union{Int,Nothing}
    right::Union{Int,Nothing}
    coeff::TaggedCoeff
end

@testset "Endpoint constructors include both sentinels" begin
    G = DAG{Int,EndpointWeight}
    x = [[1, 2, 3], [1, 2, 4]]
    f = (l, ts) -> x[first(ts)][l]
    unit = one(TaggedCoeff)
    @test !applicable(EndpointWeight, unit)
    for algo in (LandRalgo(), LorRalgo())
        w = [TaggedCoeff(1, :first), TaggedCoeff(algo isa LorRalgo ? 2 : 1, :second)]
        d, _ = @inferred construct(G, x, view(w, :), algo, f)
        @test typeof(d) === G
        for p in parallelpaths(d, 1, 5)
            for k in 1:nedges(p)
                e = p.edgeweights[k]
                @test e.left === p.nodevals[k]
                @test e.right === p.nodevals[k+1]
                expected = algo isa LorRalgo && k == 3 ? w[p.nodevals[4]-2] : unit
                @test e.coeff === expected
            end
        end
        single, _ = construct(G, [[1]], w[1:1], algo, f)
        @test only(parallelpaths(single, 1, 3)).edgeweights ===
              (EndpointWeight(nothing, 1, unit), EndpointWeight(1, nothing, unit))
    end
end

@testset "DirectedPath construction" begin
    locks = (ReentrantLock(),)
    path = @inferred DirectedPath((1,), (3,), (), locks)
    @test path isa DirectedPath{1,0,Int,Union{}}
    @test path.locks === locks
    edge = DirectedPath((1, 1), (nothing, 3), (1.0,), (locks[1], ReentrantLock()))
    @test edge.nodevals === (nothing, 3)
    @test edge.edgeweights === (1.0,)
    dag, _ = construct(DAG{Int,Float64}, [[3]], [1], LandRalgo(), (l, ts) -> 3)
    @test only(parallelpaths(dag, 2, 2)) isa DirectedPath{1,0,Union{Nothing,Int},Float64}
end

@testset "nested construction and path compatibility" begin
    x = [[i,0,j,0] for i in 1:5 for j in 1:5]
    f = (l,ts) -> x[first(ts)][l]
    for algo in (LorRalgo(), LandRalgo())
        args = (ones(length(x)), algo)
        ref = first(construct(DAG{Int,Float64}, x,args...,f; nworker=1))
        results = Vector{Bool}(undef, 12)
        Threads.@threads for i in eachindex(results)
            d = first(construct(DAG{Int,Float64}, x,args...,f; nworker=1+i%3, recurrence=isodd(i)))
            results[i] = layersize(d) == layersize(ref) && length(parallelpaths(d,1,6)) == 25
        end
        @test all(results)
        flat = parallelpaths(ref,Int32(2),Int32(3))
        t = first(flat)
        @test fieldnames(typeof(t)) == (:indices, :nodevals, :edgeweights, :locks)
        @test typeof(t)(t.indices, t.nodevals, t.edgeweights, t.locks) === t
        @test length(orientate(flat,UInt(3),UInt(2))) == layersize(ref)[2]
        @test_throws ArgumentError orientate(flat,2,4)
        edges = frontierpaths(ref,Int32(1),Int32(6),Int32(3))
        expected = [e for l in 1:5 for e in parallelpaths(ref,l,l+1)]
        @test length(edges) == length(expected)
        @test Set(edges) == Set(expected)
        # 同一个节点在两种查询中都应暴露同一把锁。
        full = parallelpaths(ref, 1, 6)
        @test all(p -> p isa DirectedPath && p.locks[1] === first(full).locks[1], full)
        @test all(p -> any(q -> p.locks[1] === q.locks[1] && p.locks[2] === q.locks[2],
                           edges), flat)
    end
end

# Independent vertex-cover oracle: enumerate subsets of the smaller side.
function minwidth(x,l)
    width = 0
    for s in unique(t[l] for t in x)
        pairs = [(t[1:l-1],t[l+1:end]) for t in x if t[l]==s]
        left = unique(first.(pairs))
        if length(left) > length(unique(last.(pairs)))
            pairs = reverse.(pairs)
            left = unique(first.(pairs))
        end
        width += minimum(0:(1<<length(left))-1) do mask
            remaining = Set(r for (p,r) in pairs if !isodd(mask >> (findfirst(==(p),left)-1)))
            count_ones(mask) + length(remaining)
        end
    end
    width
end

function checkterms(x)
    w = [(-1.0)^k*k for k in eachindex(x)]
    f = (l,ts) -> x[first(ts)][l]
    d = first(construct(DAG{Int,Float64}, x,w,LorRalgo(),f; nworker=1))
    L = length(first(x))
    paths = parallelpaths(d,1,L+2)
    @test length(paths) == length(x)
    @test Dict(t.nodevals[2:end-1]=>prod(t.edgeweights) for t in paths) == Dict(Tuple.(x).=>w)
    @test layersize(d)[2:end-1] == ntuple(l->minwidth(x,l),L)
    land = first(construct(DAG{Int,Float64}, x,ones(length(x)),LandRalgo(),f; nworker=1))
    @test sort([t.nodevals[2:end-1] for t in parallelpaths(land,1,L+2)]) == sort(Tuple.(x))
end

@testset "term preservation and minimum widths" begin
    L = get(ENV,"COMPACTDAG_EXHAUSTIVE","0") == "1" ? 4 : 3
    pool = [digits(i,base=2,pad=L) for i in 0:2^L-1]
    for mask in 1:2^length(pool)-1
        checkterms([pool[k] for k in eachindex(pool) if isodd(mask>>(k-1))])
    end
    rng = Xoshiro(42)
    for _ in 1:50
        checkterms(unique([rand(rng,1:3, 6) for _ in 1:12]))
    end
end

@testset "queue metric matches sorted adjacency" begin
    CD = CompactDAG
    for width in (8,64,65)
        x = [[i,i,j] for i in 1:width for j in 1:2]
        d = first(construct(DAG{Int,Float64}, x,ones(length(x)),LorRalgo(),(l,ts)->x[first(ts)][l]))
        net = d.pathindex
        m = CD.QueueMetric(net,1,5,4,length(net.edges))
        @test maximum(layersize(d)) == width
        @test (m.neighbors isa CD.BitNeighbors) == (width <= 64)
        ref = CD.QueueMetric(CD.SortedNeighbors(net,1,5), m.weights, m.window, m.src, m.dst, m.layer)
        @test all(CD._pair_cost(m,e,f,1,10) == CD._pair_cost(ref,e,f,1,10)
                  for e in eachindex(net.edges), f in eachindex(net.edges))
        # 直接枚举两个端点集合间长度 0、1、2 的无向路径。
        adj = ref.neighbors.adj
        endpoints(e) = (net.edge_src[e], net.edge_dst[e])
        function reference_cost(e, f)
            pairs = Iterators.product(endpoints(e), endpoints(f))
            any(u == v for (u,v) in pairs) && return (1,10,0)
            any(v in adj[u] for (u,v) in pairs) && return (0,0,40)
            any(!isdisjoint(adj[u],adj[v]) for (u,v) in pairs) && return (0,0,10)
            return (0,0,0)
        end
        @test all(CD._pair_cost(m,e,f,1,10) == reference_cost(e,f)
                  for e in eachindex(net.edges), f in eachindex(net.edges))
    end
end

@testset "all path intervals" begin
    x = [[1,2,3,4], [1,2,3,5], [2,2,3,4], [1,3,3,4]]
    for algo in (LorRalgo(), LandRalgo())
        args = (ones(length(x)), algo)
        d = first(construct(DAG{Int,Float64}, x,args...,(l,ts)->x[first(ts)][l]))
        full = parallelpaths(d,1,6)
        for i in 1:6, j in i:6
            paths = parallelpaths(d,i,j)
            @test all(t -> nnodes(t) == j-i+1 && nedges(t) == j-i, paths)
            @test sort([t.indices for t in paths]) == sort(unique([t.indices[i:j] for t in full]))
        end
    end
end

@testset "algorithm workspaces and path strategies" begin
    CD = CompactDAG
    x = [[1,0,1], [1,0,2], [2,0,1], [2,0,2], [3,1,3]]
    c = CD.classify(x; nworker=1)
    @test c[2].left == c.left[2,:]
    @test c[2].right == c.right[3,:]
    @test c[2].site == c.site[2,:]
    for algo in (LorRalgo(), LandRalgo())
        ws = @inferred CD.workspace(algo, c, 2, CD.TimerOutput())
        @test fieldcount(typeof(algo)) == 0
        expected = Tuple{Int,Vector{Int}}[]
        for l in 1:CD.nsites(c)
            partition = collect(@inferred CD.groups(algo, ws, l))
            @test sort(vcat(partition...)) == collect(eachindex(x))
            @test all(ts -> !isempty(ts) && issorted(ts) && all(==(x[first(ts)][l]), x[t][l] for t in ts), partition)
            append!(expected, [(l, ts) for ts in partition])
        end
        actual = Tuple{Int,Vector{Int}}[]
        function payload(l, ts)
            push!(actual, (l, ts))
            return x[first(ts)][l]
        end
        args = (ones(length(x)), algo)
        d, _ = @inferred construct(DAG{Int,Float64}, x, args..., payload)
        @test actual == expected
        net = d.pathindex
        baseline = @inferred frontierpaths(d, 1, 5)
        metric = CD.QueueMetric(net, 1, 5, 3, length(baseline))
        @test metric.neighbors isa CD.AbstractNeighborhood
        for strategy in (CD.Cooldown(net, 3), CD.Greedy(metric))
            @test strategy isa CD.AbstractSchedulingStrategy
            order = @inferred CD.schedule!(CD.ReadyQueue(net, 1, 5), strategy)
            paths = [CD.makepath(net, e) for e in order]
            @test length(paths) == length(baseline)
            @test Set(paths) == Set(baseline)
        end
    end
    @test isempty(Test.detect_ambiguities(CompactDAG))
end

struct SitePayload{V<:AbstractVector}
    terms::V
end
(p::SitePayload)(l::Int, ts::Vector{Int}) = p.terms[first(ts)][l]

@testset "typed interfaces with generic inputs" begin
    CD = CompactDAG
    terms = view([KeyTerm([1,2], :valid), KeyTerm([1,3], :valid)], :)
    weights = view([2.0, 3.0], :)
    payload = SitePayload(terms)
    algo = LorRalgo()
    policy = @inferred CD.edgepolicy(algo, weights)
    @test policy isa CD.AbstractEdgePolicy
    @test policy.weights === weights
    @test (@inferred CD.edgepolicy(LandRalgo(), ones(2))) isa CD.AbstractEdgePolicy
    d, _ = @inferred construct(DAG{Real,Number}, terms, weights, algo, payload; recurrence=false)
    flat = @inferred parallelpaths(d, Val(1), Int32(2), UInt(3))
    @test eltype(flat) == DirectedPath{2,1,Union{Nothing,Real},Number}
    @test [only(t.edgeweights) for t in flat] == weights
    @test (@inferred frontierpaths(d, Int32(2), UInt(3), Int16(2))) isa typeof(flat)
end

@testset "graph type is independent of algorithm and workspace" begin
    x = [[1, 2], [1, 3]]
    f = SitePayload(x)
    for args in (([2.0, 3.0], LorRalgo()), (ones(2), LandRalgo()))
        # Reuse the same algorithm value with different storage types.
        for (T, W) in ((Int, Float32), (Real, Number))
            G = DAG{T,W}
            d, _ = @inferred construct(G, x, args..., f)
            @test typeof(d) === G
            @test eltype(CompactDAG.edges(d)) === CompactDAG.DirectedEdge{T,W}
            @test d.pathindex isa CompactDAG.LayeredIndex
            @test eltype(d.pathindex.maps) === CompactDAG.LayerIndex
            @test edgeweight(G) === edgeweight(d) === W
            @test nodepayload(G) === nodepayload(d) === T
            @test layersize(d) == (1, 1, 2, 1)
        end
    end
end
