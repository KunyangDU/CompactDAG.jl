"""LandR 的单位系数策略，按层复用节点对去重集合。"""
struct UnitEdges <: AbstractEdgePolicy
    seen::Set{Tuple{Int,Int}}
end

"""LorR 的系数策略。`used` 跨层记录已放置的系数，`solo` 仅记录当前层间节点对的独占项，0 表示共享。"""
struct WeightedEdges{V<:AbstractVector} <: AbstractEdgePolicy
    weights::V
    used::BitVector
    solo::Dict{Tuple{Int,Int},Int}
end

"""逐项使用输入系数类型的 `isone` 判断，报告第一个非单位系数的下标。"""
function check_unit_weights(weights::AbstractVector, context::String)
    for i in eachindex(weights)
        isone(weights[i]) === true ||
            throw(ArgumentError("$(context) 只接受单位系数，weights[$i] 不是单位系数"))
    end
    return nothing
end

"""选择建边策略。LandR 只校验单位系数，不保留权重向量。"""
function edgepolicy(::LandRalgo, weights::AbstractVector)
    check_unit_weights(weights, "LandR")
    return UnitEdges(Set{Tuple{Int,Int}}())
end

function edgepolicy(::LorRalgo, weights::AbstractVector)
    return WeightedEdges(weights, falses(length(weights)), Dict{Tuple{Int,Int},Int}())
end

"""根据分类结果检查重复项和单格点系数。单位边不需要独占边。"""
check_placement(::UnitEdges, ::Classification, ::Bool) = nothing

function check_placement(policy::WeightedEdges, c::Classification, recurrence::Bool)
    L, N = nsites(c), nterms(c)
    # 独立键下完整前缀未必区分所有 term，留到建边后检查系数。
    if recurrence || L == 1
        full = L == 1 ? c[1].site : view(c.left, L+1, :)
        maximum(full) == N || error("LorR 不接受重复项，请先合并相同项的系数")
    end
    L == 1 && check_unit_weights(policy.weights, "L=1 没有层间边，LorR")
    return nothing
end

"""按 term 首次出现顺序连接不同节点对，每对只生成一条单位边。"""
function connect!(b::DAGBuilder, policy::UnitEdges)
    seen = empty!(policy.seen)
    for t in eachindex(b.current)
        pair = (b.previous[t], b.current[t])
        pair in seen && continue
        push!(seen, pair)
        link!(b, pair)
    end
end

"""按节点对排序建边。仅在每项首次独占的边上使用该项系数，其余边使用单位元。"""
function connect!(b::DAGBuilder, policy::WeightedEdges)
    solo = empty!(policy.solo)
    for t in eachindex(b.current)
        pair = (b.previous[t], b.current[t])
        get!(solo, pair, t) == t || (solo[pair] = 0)
    end
    for pair in sort!(collect(keys(solo)))
        t = solo[pair]
        if t != 0 && !policy.used[t]
            link!(b, pair, policy.weights[t])
            policy.used[t] = true
        else
            link!(b, pair)
        end
    end
end

"""完成建边后检查系数放置。单位边无需检查，多格点 LorR 要求每项均有独占边。"""
finish!(::UnitEdges, ::Int) = nothing
function finish!(policy::WeightedEdges, L::Int)
    L == 1 || all(policy.used) || error("LorR: missing solo edge for a distinct term")
end
