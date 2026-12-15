"""对每个工作编号调用一次 `work(k)` 并等待全部完成。单个工作直接在当前任务执行。"""
function run_workers(work::F, count::Int) where F
    count == 1 && return work(1)
    @sync for k in 1:count
        Threads.@spawn work(k)
    end
end

"""分配 `rows × n` 的整数表，以转置视图让同一行的 term 类号连续存储。"""
function _classtable(::Type{T}, rows::Int, n::Int) where {T<:Integer}
    return transpose(Matrix{T}(undef, n, rows))
end

"""按键首次出现的顺序分配从 1 开始的连续类号，写入 `row`。"""
function _intern!(row::AbstractVector{<:Integer}, keys::AbstractVector{K}) where K
    ids = Dict{K, Int}()
    for t in eachindex(keys)
        row[t] = get!(ids, keys[t], length(ids)+1)
    end
end

"""将第一行指定的空边界置为同一类，再沿 `rows` 指定的方向逐格点递推。正序生成前缀，逆序生成后缀。"""
function _chain!(table::AbstractMatrix{I}, sites::AbstractMatrix{I},
                 rows::AbstractRange{Int}) where {I<:Integer}
    fill!(view(table, first(rows), :), 1)
    ids = Dict{Tuple{Int, Int}, Int}()
    for row in Iterators.drop(rows, 1)
        prev = row - step(rows)
        l = min(row, prev)
        empty!(ids)
        @inbounds for t in axes(sites, 2)
            pair = (Int(table[prev, t]), Int(sites[l, t]))
            table[row, t] = get!(ids, pair, length(ids)+1)
        end
    end
end

"""对每个切口独立调用键钩子，将切口 `b` 的类号写入第 `b+1` 行。"""
function _classify_keys!(table::AbstractMatrix{<:Integer}, objects::AbstractVector, hook::F) where F
    for row in axes(table, 1)
        _intern!(view(table, row, :), map(t -> hook(t, row-1), objects))
    end
end

"""检查输入长度和工作数，按格点并行分类。默认从单点类递推左右表，关闭递推时独立计算两个切口键表。返回 `Classification`。"""
function classify(objects::AbstractVector;
                  to::TimerOutput=TimerOutput(), recurrence::Bool=true,
                  nworker::Int=Threads.nthreads())
    Base.require_one_based_indexing(objects)
    N = Int(length(objects))
    N > 0 || error("objects 不能为空")
    nworker >= 1 || throw(ArgumentError("nworker 必须 ≥ 1"))
    len = Int(length(first(objects)))
    len >= 1 || error("L 必须 ≥ 1")
    for t in 1:N
        length(objects[t]) == len || error("objects[$t] 的长度与 L=$len 不一致")
    end
    T = N <= typemax(Int32) ? Int32 : Int
    left = _classtable(T, len+1, N)
    right = _classtable(T, len+1, N)
    sites = _classtable(T, len, N)
    workers = min(nworker, Threads.nthreads(), len)
    function fillrows(start::Int)
        for l in start:workers:len
            _intern!(view(sites, l, :), map(t -> sclasskey(t, l), objects))
        end
    end
    @timeit to "sclass" run_workers(fillrows, workers)
    @timeit to "prefix/suffix" begin
        if !recurrence
            _classify_keys!(left, objects, lclasskey)
            _classify_keys!(right, objects, rclasskey)
        elseif workers > 1
            @sync begin
                Threads.@spawn _chain!(left, sites, 1:len+1)
                Threads.@spawn _chain!(right, sites, len+1:-1:1)
            end
        else
            _chain!(left, sites, 1:len+1)
            _chain!(right, sites, len+1:-1:1)
        end
    end
    return Classification(left, right, sites)
end
