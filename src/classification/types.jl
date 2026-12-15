"""按 term 首次出现顺序逐行编号。切口 `b` 对应左右表第 `b+1` 行，格点 `l` 对应单点表第 `l` 行。"""
struct Classification{A<:AbstractMatrix{<:Integer}}
    left::A
    right::A
    site::A
end

"""返回物理格点数，不计入哨兵。"""
nsites(c::Classification) = size(c.site, 1)

"""返回输入项数，包含尚未合并的重复项。"""
nterms(c::Classification) = size(c.site, 2)

"""同一格点的左侧、右侧和单点类号视图，左右两段均不含当前格点。"""
struct ClassificationLayer{V<:AbstractVector{<:Integer}}
    left::V
    right::V
    site::V
end

"""`c[l]` 借用切口 `l-1` 的前缀、切口 `l` 的后缀和格点 `l` 的单点类号。"""
function Base.getindex(c::Classification, l::Int)
    return ClassificationLayer(view(c.left, l, :), view(c.right, l+1, :), view(c.site, l, :))
end
