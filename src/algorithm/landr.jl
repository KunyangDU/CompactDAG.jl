"""
    future_classes(classes) -> AbstractMatrix{<:Integer}   size (L+1, N)

边界 b=0..L 上**前缀**的 Myhill–Nerode 等价类：两个前缀同类 ⟺ 它们后面能接的
「后缀类集合」相同。`lclass` 只用来把前缀分组，`rclass` 只用来给后缀定 id；
两者都不直接进节点 key（lclass 单独用是 (F, op, F) 的细化，会产生更多节点）。
"""
function future_classes(c::Classification)
    lclass, rclass = c.left, c.right
    L, N = nsites(c), nterms(c)
    # 每层的 future 类数同样不超过 N，沿用分类表已选定的整数类型。
    fclass = _classtable(eltype(c.site), L+1, N)
    suffixes = Vector{Int}[]
    ids = Dict{Vector{Int}, Int}()
    classes = Vector{Int}(undef, N)
    for row in 1:L+1
        # 先清空字典再复用作键的向量。变长元组会为每种后缀数量触发特化。
        empty!(ids)
        nprefix = maximum(view(lclass, row, :))
        while length(suffixes) < nprefix
            push!(suffixes, Int[])
        end
        for p in 1:nprefix
            empty!(suffixes[p])
        end
        for t in 1:N
            push!(suffixes[lclass[row, t]], rclass[row, t])
        end
        for p in 1:nprefix
            values = suffixes[p]
            if length(values) > 1
                unique!(sort!(values))
            end
            # 单后缀复用正类号，多后缀集合使用负类号，避免冲突。
            classes[p] = length(values) == 1 ? only(values) : get!(ids, values, -length(ids)-1)
        end
        for t in 1:N
            fclass[row, t] = classes[lclass[row, t]]
        end
    end
    return fclass
end

"""保存单点类和未来类，顺序处理各格点时复用三元组到组号的字典。"""
struct LandRWorkspace{S<:AbstractMatrix{<:Integer},F<:AbstractMatrix{<:Integer}}
    site::S
    future::F
    ids::Dict{NTuple{3, Int}, Int}
end

"""预计算所有切口的未来类，为本次 LandR 构建分配空分组字典。"""
function workspace(::LandRalgo, c::Classification, nworker::Int, to::TimerOutput)
    @timeit to "workspace" begin
        future = @timeit to "future_class" future_classes(c)
        return LandRWorkspace(c.site, future, Dict{NTuple{3, Int}, Int}())
    end
end

"""按 `(左切口未来类, 单点类, 右切口未来类)` 首次出现顺序分组。会清空工作区字典，同一工作区须顺序调用。"""
function groups(::LandRalgo, ws::LandRWorkspace, l::Int)
    ids = empty!(ws.ids)
    result = Vector{Int}[]
    for t in axes(ws.site, 2)
        key = (Int(ws.future[l, t]), Int(ws.site[l, t]), Int(ws.future[l+1, t]))
        i = get!(ids, key, length(ids)+1)
        i > length(result) && push!(result, Int[])
        push!(result[i], t)
    end
    return result
end
