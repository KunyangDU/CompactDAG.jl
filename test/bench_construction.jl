# julia --project -t1 test/bench_construction.jl
using CompactDAG

function bench()
    x = [[Int(k == i || k == j) for k in 1:64] for i in 1:64 for j in i+1:64]
    w = ones(length(x))
    f = (l,t) -> x[first(t)][l]
    build = () -> first(construct(DAG{Int,Float64}, x,w,LorRalgo(),f; nworker=1))
    d = build()
    for (name,g) in (("LorR", build),
                     ("LandR", () -> construct(DAG{Int,Float64}, x,w,LandRalgo(),f; nworker=1)),
                     ("parallelpaths", () -> parallelpaths(d,Val(3),32,35)),
                     ("frontierpaths", () -> frontierpaths(d,1,66,4)))
        g()
        bytes = @allocated g()
        ms = minimum(@elapsed(g()) for _ in 1:7) * 1000
        println((; name, bytes, ms))
    end
end

bench()
