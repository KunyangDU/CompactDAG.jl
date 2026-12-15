# Run from the repository root with julia --project=. examples/all2all.jl
using CompactDAG

# Each k-point correlator places Oₖ on k distinct sites and I elsewhere.
# Visit sites in increasing order so each unordered set appears exactly once.
function correlators(L::Int, k::Int)
    terms = Vector{Symbol}[]
    term = fill(:I, L)
    op = Symbol("O", k)
    function visit(start, remaining)
        if remaining == 0
            push!(terms, copy(term))
            return
        end
        for i in start:(L - remaining + 1)
            term[i] = op
            visit(i + 1, remaining - 1)
            term[i] = :I
        end
    end
    visit(1, k)
    @assert length(terms) == binomial(L, k)
    return terms
end

function all2all(L::Int)
    @assert L >= 4
    terms = reduce(vcat, [correlators(L, k) for k in 1:4])
    n = length(terms)
    baseline = L * n + 2  # Separate physical nodes, shared source and sink.
    expected = Set(Tuple.(terms))
    @assert length(expected) == n
    payload = (site, ids) -> terms[first(ids)][site]
    println("All-to-all 1+2+3+4-point correlations on $L sites")
    println("$n terms, $baseline unshared nodes")
    for algo in (LorRalgo(), LandRalgo())
        dag, _ = construct(DAG{Symbol,Float64}, terms, ones(n), algo, payload)

        # Check the full strings as well as the count to catch missing or repeated terms.
        paths = parallelpaths(dag, 1, L + 2)
        @assert length(paths) == n
        @assert Set(p.nodevals[2:end-1] for p in paths) == expected
        @assert all(p -> all(isone, p.edgeweights), paths)

        widths = layersize(dag)[2:end-1]
        ratio = round(baseline / graphsize(dag); digits=2)
        println("  ", algo, "  ", graphsize(dag), " nodes, max width ",
                maximum(widths), ", ", ratio, "× compression")
        println("    Physical layer widths = ", widths)
    end
end

all2all(16)

# Output:
# All-to-all 1+2+3+4-point correlations on 16 sites
# 2516 terms, 40258 unshared nodes
#   LorRalgo()  736 nodes, max width 89, 54.7× compression
#     Physical layer widths = (5, 12, 21, 34, 51, 74, 81, 89, 89, 81, 74, 51, 34, 21, 12, 5)
#   LandRalgo()  248 nodes, max width 18, 162.33× compression
#     Physical layer widths = (5, 12, 16, 18, 18, 18, 18, 18, 18, 18, 18, 18, 18, 16, 12, 5)
