"""
    orientate(paths, i, j)

将 `parallelpaths(dag, min(i,j), max(i,j))` 产生的路径按目标层 `j` 的位置分组。
`i ≤ j` 时按 `indices[end]` 分组，`i > j` 时按 `indices[1]` 分组。
路径始终升层，组内保留输入顺序。

结果的第 `k` 组对应目标位置 `k`，外层长度为最大目标位置。
空输入返回空分组，保留路径元素类型。只检查层号为正及路径长度与
`abs(j-i)` 相符，调用方需确保路径来自正确区间。
"""
function orientate(paths::AbstractVector{<:DirectedPath}, i::Integer, j::Integer)
    (i >= 1 && j >= 1) || throw(ArgumentError(
        "层号必须 ≥ 1，实为 i=$(i), j=$(j)"))

    M = max(i,j) - min(i,j)
    N = M + 1
    for path in paths
        nnodes(path) == N && nedges(path) == M || throw(ArgumentError(
            "路径与 (i,j) 不兼容：期望 N=$(N), M=$(M)，实为 " *
            "N=$(nnodes(path)), M=$(nedges(path))"))
    end

    T = eltype(paths)
    isempty(paths) && return Vector{Vector{T}}()

    groupidx = i <= j ? N : 1
    width = maximum(path.indices[groupidx] for path in paths)
    result = Vector{Vector{T}}(undef, width)
    for k in eachindex(result)
        result[k] = T[]
    end
    for path in paths
        push!(result[path.indices[groupidx]], path)
    end
    return result
end
