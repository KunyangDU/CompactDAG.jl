# Run separately so each process has its own peak RSS. Use a high-memory machine.
# julia --project=. -t4 examples/all2all_100.jl LandR
# julia --project=. -t4 examples/all2all_100.jl LorR
using CompactDAG
using TimerOutputs

# Same strings as all2all.jl. Store only the active sites, padded with zeros.
# Operator code 0 means identity and k means O_k at each of the k selected sites.
struct Correlator
    L::UInt8
    order::UInt8
    sites::NTuple{4,UInt8}
end

Base.length(t::Correlator) = Int(t.L)
Base.getindex(t::Correlator, i::Int) = i in t.sites ? t.order : UInt8(0)

function inputs(L::Int)
    @assert 4 <= L <= 255
    n = sum(binomial(L, k) for k in 1:4)
    terms = sizehint!(Correlator[], n)
    for i in 1:L
        push!(terms, Correlator(L, 1, (i, 0, 0, 0)))
    end
    for i in 1:L, j in i+1:L
        push!(terms, Correlator(L, 2, (i, j, 0, 0)))
    end
    for i in 1:L, j in i+1:L, k in j+1:L
        push!(terms, Correlator(L, 3, (i, j, k, 0)))
    end
    for i in 1:L, j in i+1:L, k in j+1:L, m in k+1:L
        push!(terms, Correlator(L, 4, (i, j, k, m)))
    end
    @assert length(terms) == n
    return terms, ones(n)
end

function build(algo, terms, weights)
    payload = (site, ids) -> terms[first(ids)][site]
    return construct(DAG{UInt8,Float64}, terms, weights, algo, payload)
end

# Count paths by dynamic programming, keeping only two adjacent layers.
function check_paths(dag, n)
    widths = layersize(dag)
    counts = [1]
    edges = 0
    for i in 1:length(widths)-1
        next = zeros(Int, widths[i+1])
        for p in parallelpaths(dag, Val(1), i, i+1)
            a, b = p.indices
            @assert isone(only(p.edgeweights))
            next[b] += counts[a]
            edges += 1
        end
        counts = next
    end
    @assert only(counts) == n
    return edges
end

function benchmark(algo, L=100)
    warm, _ = build(algo, inputs(16)...)
    @assert graphsize(warm) == (algo isa LorRalgo ? 736 : 248)
    check_paths(warm, 2516)
    terms, weights = inputs(L)
    n = length(terms)
    baseline = L * n + 2
    println("Julia $VERSION, threads = $(Threads.nthreads()), $algo")
    println("L = $L, terms = $n, unshared nodes = $baseline")
    flush(stdout)
    GC.gc()
    result = @timed build(algo, terms, weights)
    peak = Sys.maxrss()
    dag, timer = result.value
    println("Build (s) = ", round(result.time; digits=2),
            ", GC (s) = ", round(result.gctime; digits=2))
    println("Allocated (GiB) = ", round(result.bytes / 2^30; digits=2),
            ", process peak RSS (GiB) = ", round(peak / 2^30; digits=2))
    println("Nodes = ", graphsize(dag), ", peak width = ", maximum(layersize(dag)),
            ", compression = ", round(baseline / graphsize(dag); digits=2), "×")
    for stage in ("classify", "workspace", "nodes_edges")
        println(stage, " (s) = ", round(TimerOutputs.time(timer[stage]) / 1e9; digits=2))
    end
    flush(stdout)
    edges = check_paths(dag, n)
    println("Edges = $edges, verified path count = $n")
end

if length(ARGS) != 1 || !(only(ARGS) in ("LandR", "LorR"))
    error("Pass LandR or LorR as the algorithm name")
end
benchmark(only(ARGS) == "LandR" ? LandRalgo() : LorRalgo())

# Sample output from two separate processes on a 48 GiB Mac.
# Build time excludes input generation, warm-up and path counting.
# Allocated bytes accumulate over the build. Peak RSS includes warm-up and inputs.
#
# Julia 1.11.5, threads = 4, LandRalgo()
# L = 100, terms = 4087975, unshared nodes = 408797502
# Build (s) = 15.63, GC (s) = 0.66
# Allocated (GiB) = 23.2, process peak RSS (GiB) = 10.03
# Nodes = 1760, peak width = 18, compression = 232271.31×
# classify (s) = 5.34
# workspace (s) = 4.56
# nodes_edges (s) = 5.72
# Edges = 3306, verified path count = 4087975
#
# Julia 1.11.5, threads = 4, LorRalgo()
# L = 100, terms = 4087975, unshared nodes = 408797502
# Build (s) = 16.42, GC (s) = 0.76
# Allocated (GiB) = 47.03, process peak RSS (GiB) = 11.94
# Nodes = 69494, peak width = 1580, compression = 5882.49×
# classify (s) = 5.19
# workspace (s) = 6.17
# nodes_edges (s) = 5.04
# Edges = 4157467, verified path count = 4087975
