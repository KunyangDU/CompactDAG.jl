"""由 connect! 生成层间边，finish! 处理所有层完成后的约束。"""
abstract type AbstractEdgePolicy end

"""逐层追加节点，只保留相邻两层的 term → 节点映射。系数类型 `C` 只在建图期间用于生成单位元。"""
mutable struct DAGBuilder{T,W,C}
    nodes::Vector{DAGNode{T,W}}
    previous::Vector{Int}
    current::Vector{Int}
    entry::UnitRange{Int}
    exits::UnitRange{Int}
end

"""按 term 数分配两张相邻层映射表，首层和末层的节点范围初始为空。"""
function DAGBuilder(::Type{DAG{T,W}}, ::Type{C}, count::Int) where {T,W,C}
    return DAGBuilder{T,W,C}(DAGNode{T,W}[sentinel(T, W)], Vector{Int}(undef, count),
                            Vector{Int}(undef, count), 1:0, 1:0)
end

"""为当前划分的每组建立一个节点，填满 `current` 并记录边界节点范围。每个 term 必须恰好出现一次。"""
function addlayer!(b::DAGBuilder{T,W}, partition::P,
                   l::Int, payload::F) where {T,W,P,F}
    start = length(b.nodes) + 1
    for terms in partition
        push!(b.nodes, _node(l, terms, T, W, payload))
        id = length(b.nodes)
        for t in terms
            b.current[t] = id
        end
    end
    b.exits = start:length(b.nodes)
    l == 1 && (b.entry = b.exits)
end

"""只在建图期间写入邻接表。边策略已保证每个节点对只出现一次。"""
function link!(b::DAGBuilder{T,W,C}, pair::NTuple{2,Int}, w::S=one(C)) where {T,W,C,S}
    from, to = b.nodes[first(pair)], b.nodes[last(pair)]
    edge = DirectedEdge{T,W}(edgevalue(W, from.val, to.val, w), from, to)
    push!(from.out_edges._storage, edge)
    push!(to.in_edges._storage, edge)
    return edge
end

"""连接两端哨兵并建立完整索引，在返回图前释放构建器对节点的引用。"""
function finish!(b::DAGBuilder{T,W,C}) where {T,W,C}
    push!(b.nodes, sentinel(T, W))
    for i in b.entry
        link!(b, (1, i))
    end
    for i in b.exits
        link!(b, (i, length(b.nodes)))
    end
    src, dst = first(b.nodes), last(b.nodes)
    empty!(b.nodes)
    return DAG(src, dst, _build_layered_index(src))
end

"""逐格点消费有长度的划分迭代器。先连边再轮换映射表，全部完成后检查边策略并封图。"""
function build!(b::DAGBuilder, partitions::P, policy::AbstractEdgePolicy,
                payload::F) where {P,F}
    for (l, partition) in enumerate(partitions)
        addlayer!(b, partition, l, payload)
        l > 1 && connect!(b, policy)
        b.previous, b.current = b.current, b.previous
    end
    finish!(policy, length(partitions))
    return finish!(b)
end
