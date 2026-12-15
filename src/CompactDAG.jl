"""
    CompactDAG

将等长 term 共享为分层图。用 `construct` 建图，`parallelpaths` 枚举区间路径，
`orientate` 按目标位置分组，`frontierpaths` 生成逐边传播顺序。
"""
module CompactDAG

using TimerOutputs

export DAG
export graphsize, layersize
export DirectedPath, parallelpaths, frontierpaths, orientate, nnodes, nedges
export AbstractDAGAlgo, LandRalgo, LorRalgo, construct
export edgeweight, nodepayload
export lclasskey, rclasskey, sclasskey

include("core/node.jl")
include("core/edge.jl")
include("core/layers.jl")
include("core/dag.jl")
include("core/traversal.jl")

include("classification/types.jl")
include("classification/keys.jl")
include("classification/classify.jl")

include("algorithm/interface.jl")
include("algorithm/matching.jl")
include("algorithm/lorr.jl")
include("algorithm/landr.jl")

include("builder/builder.jl")
include("builder/edges.jl")
include("builder/construct.jl")

include("path/index.jl")
include("path/directedpath.jl")
include("path/parallelpaths.jl")

include("scheduler/readyqueue.jl")
include("scheduler/metric.jl")
include("scheduler/strategy.jl")
include("scheduler/refine.jl")

include("path/frontierpaths.jl")
include("path/orientate.jl")

end
