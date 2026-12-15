# Run from the repository root with julia --project=. examples/ising.jl
using CompactDAG

# H = ∑_{i<j} λ^(j-i-1) Zᵢ Zⱼ, with nearest-neighbor coupling 1.
# Each local operator is represented by (operator, scale).
const LocalOp = Tuple{Symbol,Float64}

# Return the operator between the two Z sites and the term's edge coefficient.
# LorR places the full coupling on an exclusive edge.
encoding(::LorRalgo, λ, gap) = ((:I, 1.0), λ^gap)
# LandR absorbs one λ into each intervening identity, leaving unit edge weights.
encoding(::LandRalgo, λ, gap) = ((:I, λ), 1.0)

function ising_graph(L, λ, algo)
    terms = Vector{LocalOp}[]
    weights = Float64[]
    for i in 1:(L-1), j in (i+1):L
        term = fill((:I, 1.0), L)
        term[i] = term[j] = (:Z, 1.0)
        middle, weight = encoding(algo, λ, j-i-1)
        # Adjacent sites have an empty string, so their coupling is 1.
        for k in (i+1):(j-1)
            term[k] = middle
        end
        push!(terms, term)
        push!(weights, weight)
    end
    payload = (site, ids) -> terms[first(ids)][site]
    dag, _ = construct(DAG{LocalOp,Float64}, terms, weights, algo, payload)
    return dag
end

function main()
    L, λ = 12, 0.8
    nterms = binomial(L, 2)
    # Count the shared source and sink once in every representation.
    baseline = L * nterms + 2
    println("L = $L, λ = $λ, terms = $nterms")
    println("Unshared: $baseline nodes, $nterms nodes per physical layer")
    for algo in (LorRalgo(), LandRalgo())
        dag = ising_graph(L, λ, algo)
        widths = layersize(dag)[2:end-1]
        ratio = round(baseline / graphsize(dag); digits=2)
        println(algo, "  ", graphsize(dag), " nodes (", ratio, "× compression)")
        println("  Physical layer widths = ", widths)
    end
end

main()

# Output:
# L = 12, λ = 0.8, terms = 66
# Unshared: 794 nodes, 66 nodes per physical layer
# LorRalgo()  74 nodes (10.73× compression)
#   Physical layer widths = (2, 4, 6, 7, 8, 9, 9, 8, 7, 6, 4, 2)
# LandRalgo()  54 nodes (14.7× compression)
#   Physical layer widths = (2, 4, 5, 5, 5, 5, 5, 5, 5, 5, 4, 2)
