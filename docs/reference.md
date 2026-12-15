# CompactDAG.jl reference

## Installation

Use Julia 1.10 or later. To try the working tree, start Julia in a separate
environment, press `]` to enter Pkg mode, and point `dev` at your checkout.

```text
pkg> dev /path/to/CompactDAG.jl
```

To install the first release directly from GitHub, run this in Pkg mode.
You need read access to the repository. General registration is optional.

```text
pkg> add https://github.com/KunyangDU/CompactDAG.jl.git#v0.1.0
```

To install a different revision, replace `v0.1.0` with its tag or commit hash. See the
[Julia Pkg guide](https://pkgdocs.julialang.org/v1/managing-packages/#Adding-unregistered-packages).

## Quick start

Run the examples in the environment where you installed CompactDAG.

```julia
using CompactDAG

terms = [[1, 2, 1], [1, 2, 3], [3, 2, 3], [2, 2, 3]]
weights = [1.0, 1.0, 0.5, 2.0]
payload = (l, ts) -> terms[first(ts)][l]
G = DAG{Int,Float64}

dag, timer = construct(G, terms, weights, LorRalgo(), payload)
@assert layersize(dag) == (1, 3, 2, 2, 1)
@assert graphsize(dag) == 9

# Recover the input terms and their coefficients from complete paths.
paths = parallelpaths(dag, 1, length(first(terms)) + 2)
@assert length(paths) == length(terms)
@assert Dict(t.nodevals[2:end-1] => prod(t.edgeweights) for t in paths) ==
        Dict(Tuple.(terms) .=> weights)

# Use the same graph type for an unweighted construction.
unitdag, _ = construct(G, terms, ones(length(terms)), LandRalgo(), payload)
@assert graphsize(unitdag) == 10
```

## Construction

`construct` returns a graph of the requested type and a `TimerOutput`.
Use `show(timer)` to inspect the three top-level sections shared by both
algorithms. `classify` assigns class IDs, `workspace` prepares algorithm-specific
data, and `nodes_edges` builds the nodes, edges and path index.
LorR computes groups during `workspace`. LandR generates them layer by layer
during `nodes_edges`.

`edgeweight(G)` and `nodepayload(G)` return the declared edge and node types.
Both functions also accept a graph instance. The input is a nonempty, one-based vector of terms of equal length `L ≥ 1`.
A term only needs `length(t)` and one-based integer indexing `t[l]` by default.

| Argument or result | Meaning |
|---|---|
| `G = DAG{T,W}` | `T` is the physical node payload type and `W` the edge weight type. |
| `LorRalgo()` | Minimize layer widths under left-or-right sharing. Supply a one-based weight vector aligned with the terms. |
| `LandRalgo()` | Minimize deterministic states at each cut. Supply one unit coefficient per input term. |
| `payload(l, ts)` | Called once per physical node. Treat the nonempty, ascending vector of term indices `ts` as read-only. Return a value of type `T` representing the entire group. |
| `layersize(dag)` | Tuple of layer widths, including the source and sink. |
| `graphsize(dag)` | Total node count, including the source and sink. |

**Indexing.** Site `l ∈ 1:L` is at graph layer `l+1`. Cut `b ∈ 0:L`
follows the first `b` sites. Only the source (layer 1) and sink (layer
`L+2`) have payload `nothing`. For example, the first physical site is
read as `terms[t][1]` in the callback and queried at layer 2.

## Path queries

| Query | Result |
|---|---|
| `parallelpaths(dag, i, j)` | All graph paths from layer `i` to `j`. A subpath shared by several terms appears once. At `i == j` each node yields a single-point path. |
| `parallelpaths(dag, Val(M), i, j)` | Same paths with a statically known edge count `M = j-i`. Use `M = 1, 2, 3` for zero-, one- and two-site actions. |
| `orientate(flat, i, j)` | Group ascending paths by position at target layer `j`, preserving input order within each group. |
| `frontierpaths(dag, i, j, window=1)` | Each edge in the interval once, in propagation order. At `i == j` the queue is empty. |

Both graph queries require `1 ≤ i ≤ j ≤ L+2`. Each `DirectedPath` has
`nnodes(t) == nedges(t) + 1`. Its `indices` are positions within layers,
`nodevals` hold payloads, and `edgeweights[k]` joins points `k` and `k+1`.
Only paths touching a sentinel contain `nothing`. The graph caches adjacency
tables. Each query materializes a new result, so use a local interval when
full path enumeration would be expensive.

For example, using `dag` from the quick start, group the same paths for
both sweep directions.

```julia
flat = parallelpaths(dag, Val(2), 2, 4)
forward = orientate(flat, 2, 4)
backward = orientate(flat, 4, 2)
@assert length(forward) == layersize(dag)[4]
@assert all(t.indices[1] == k for (k, group) in pairs(backward) for t in group)
queue = frontierpaths(dag, 1, 5, 4)
@assert all(t -> nnodes(t) == 2 && nedges(t) == 1, queue)
```

`orientate` always takes paths from `min(i,j)` to `max(i,j)`. It groups
by `indices[end]` going forward and `indices[1]` going backward. It checks
positive layer numbers and path length. Since paths carry no absolute layer
number, callers must supply the correct interval.

**Parallel execution.** `parallelpaths` imposes no processing order.
The caller chooses whether to process the paths concurrently. Paths share node locks (`t.locks[k]`) and references
to mutable payloads and weights. Synchronize shared writes and acquire
multiple locks in a consistent order, such as ascending path order.
`frontierpaths` initially marks both boundary layers. Each selected edge touches
a marked node and marks both endpoints. A path can share a node with any
earlier path or touch a boundary layer. Consecutive paths need not intersect.
The marks describe queue order only.
The caller must enforce completion dependencies at runtime. Use the worker
count as `window` to encourage spacing between paths sharing a node.
The default `window=1` skips this optimization.

## Optimality under LandR / LorR

Two construction algorithms are provided. Each is optimal **under its own
definition of sharing**, for keys satisfying the contract below:

- **`LorRalgo` — layer-wise sharing of left or right.**
  In every layer, terms with the same local operator class are split by a
  bipartite minimum vertex cover (König's theorem) on their
  `(left-prefix class, right-suffix class)` labels. This gives the minimum
  possible number of nodes in that layer under “share the left or share the
  right” equivalence. Summed over layers, it minimizes the total node count for
  the LorR definition.

- **`LandRalgo` — bond-level sharing of left and right.**
  It groups prefixes by their sets of possible suffixes and merges nodes
  with the same `(incoming future class, local operator class, outgoing future
  class)` triple. Distinct future sets must have distinct states in any deterministic
  recognizer, since some suffix distinguishes them. This minimizes reachable
  deterministic states at each cut. No minimum is claimed for edge count,
  nondeterministic representations or general MPO bond dimension.

These are not claims of a global optimum over all possible graph
representations: an arbitrary graph could share more by changing the term
semantics. The guarantees are relative to (a) the chosen algorithm
(`LorR`/`LandR`) and (b) the three equivalence-key hooks supplied by the user.

### Why the LorR covers compose

Assume distinct sequences of site classes. Fix a site and its symbol. Write
`N(S)` for the suffix neighbors of a set of prefixes `S`. A minimum cover
omitting exactly the left vertices in `S` selects all other left vertices
and exactly `N(S)` on the right. Thus it maximizes `|S| - |N(S)|`.
The alternating search from unmatched left vertices gives the **smallest**
such maximizing set `Z` by inclusion. Indeed every minimum cover contains
exactly one endpoint per matched edge and no unmatched vertex. Starting
from an unmatched left vertex forces its neighbors into the cover and
their matched partners out, throughout the search. The resulting cover
attains the matching size. Assigning covered left vertices first makes
a term right-assigned exactly when its prefix belongs to `Z`.

For every proper subset `A` of `Z`, minimality gives
`|Z ∖ A| > |N(Z) ∖ N(A)|`. Moving to the next site with a fixed next
symbol restricts the old right vertices to suffixes starting with that
symbol and strips it. The old left vertices extend by the current symbol.
Other current symbols add disjoint left vertices, possibly sharing right
vertices. Keep isolated old left vertices for this argument. If a new
maximizer `B` missed any of `Z`, take `A = B ∩ Z`. Adding `Z ∖ A` to
`B` adds at most `|N(Z) ∖ N(A)|` neighbors, strictly increasing the new
objective. Hence right assignment persists along every term.

Each left node therefore has a unique incoming prefix path. Each right
node has a unique outgoing suffix path. The first site is left-assigned,
and a left node on the last site is a singleton (treat it as right).
For length at least two, each complete path crosses exactly one left-to-right
edge. Its endpoints fix the entire term, so this edge is solo. Conversely
every such edge was created by an input term and has exactly one complete
path through it. This proves path preservation and coefficient placement,
and shows that the per-layer lower bounds are simultaneously attainable.
The proof depends on the cover tie-break and left-first assignment.

## Equivalence keys

| Hook | Default | Called when |
|---|---|---|
| `sclasskey(t, l)` | `t[l]` | Both modes, at sites `1:L` |
| `lclasskey(t, b)` | `t[1:b]` | `recurrence=false`, at cuts `0:L` |
| `rclasskey(t, b)` | `t[(b+1):length(t)]` | `recurrence=false`, at cuts `0:L` |

Keys use dictionary equality. Equal keys must have equal hashes. Specialize
the hooks on your own term type. For example, the following term stores a
tuple of symbols and needs no indexing method.

```julia
using CompactDAG

struct Term{N}
    ops::NTuple{N,Symbol}
end
Base.length(t::Term) = length(t.ops)
CompactDAG.sclasskey(t::Term, l) = t.ops[l]
CompactDAG.lclasskey(t::Term, b) = t.ops[1:b]
CompactDAG.rclasskey(t::Term, b) = t.ops[b+1:end]

ops = [Term((:Sz, :I)), Term((:I, :Sz))]
value = (l, ts) -> ops[first(ts)].ops[l]
H = DAG{Symbol,Float64}
fast, _ = construct(H, ops, ones(length(ops)), LandRalgo(), value)
direct, _ = construct(H, ops, ones(length(ops)), LandRalgo(), value; recurrence=false)
@assert layersize(fast) == layersize(direct)
```

Default construction derives prefix and suffix classes from the sequence
of site classes. The two modes give the same partitions under these conditions.

- **Faithfulness**:
  `sclass[l,t] == sclass[l,u]` iff
  `sclasskey(t,l)` and `sclasskey(u,l)` are equal in the Dict sense.
- **Compositionality (prefix)**:
  `lclasskey(t,b+1) ~ lclasskey(u,b+1)` iff
  `lclasskey(t,b) ~ lclasskey(u,b)` and
  `sclasskey(t,b+1) ~ sclasskey(u,b+1)`.
- **Compositionality (suffix)**:
  `rclasskey(t,b) ~ rclasskey(u,b)` iff
  `sclasskey(t,b+1) ~ sclasskey(u,b+1)` and
  `rclasskey(t,b+1) ~ rclasskey(u,b+1)`.

Here `~` means `Base.isequal` on the keys.

The default path only calls `sclasskey`. A term needs `length` and 1-based
integer indexing. With `recurrence=false`, all three hooks define their
partitions independently. The default prefix and suffix hooks require
slicing. Empty prefixes and empty suffixes must each form a single class.
No recurrence check is performed. When using independent keys, the caller
is responsible for ensuring that sharing preserves the intended paths and
weights. The proof above assumes the sequence-based partitions.
Choose site keys that preserve the intended payload semantics. Physical
payloads cannot be `nothing`, which is reserved for the sentinels.

Both algorithms accept a positive `nworker` limiting classification and
LorR grouping. The default is `Threads.nthreads()`. Use `nworker=1` for
serial construction or non-thread-safe hooks. Parallel workers own their
scratch buffers, including when called from another threaded loop.

## Weight construction

LorR assigns each coefficient to the first physical edge used exclusively
by its term. For `L ≥ 2` construction fails if any term lacks such an edge.
For `L = 1` only unit coefficients are accepted. Default LorR rejects duplicate
site-key sequences, so combine their coefficients first. LandR treats
duplicate sequences as one. Both algorithms require an explicit one-based
`weights::AbstractVector{C}` with one coefficient per input term.

The coefficient type `C = eltype(weights)` provides `one(C)`. LandR and
single-site LorR also require `isone(w) === true` for each input coefficient.
If unit checks should follow `isequal`, define `Base.isone` explicitly.
Choose an element type with a well-defined unit even when the vector holds
different concrete types.

Each edge calls `CompactDAG.edgevalue(W, fromval, toval, w)`. The default
method for `W <: Number` calls `W(w)`. All other types use
`W(fromval, toval, w)`, including on boundary edges. To use a custom
single-argument constructor, define
`CompactDAG.edgevalue(::Type{MyWeight}, a, b, w) = MyWeight(w)`.
The stored weight type `W` needs no unit operation.

| Edge | Endpoints | Coefficient `w` |
|---|---|---|
| Source | `nothing, toval` | `one(C)` |
| First solo physical edge for LorR term `t` | `fromval, toval` | `weights[t]` |
| Other physical edges, including all LandR edges | `fromval, toval` | `one(C)` |
| Sink | `fromval, nothing` | `one(C)` |

For example, this weight type only uses its three-argument constructor.

```julia
using CompactDAG

struct Coefficient
    value::Int
end
Base.one(::Type{Coefficient}) = Coefficient(1)
Base.isone(w::Coefficient) = isequal(w, one(Coefficient))

struct Bond
    left::Union{String,Nothing}
    right::Union{String,Nothing}
    coeff::Coefficient
end

ops = [["Sz", "Sz"], ["Sz", "I"]]
coeffs = Coefficient.([1, 2])
value = (l, ts) -> ops[first(ts)][l]
graph, _ = construct(DAG{String,Bond}, ops, coeffs, LorRalgo(), value)
@assert only(parallelpaths(graph, 1, 2)).edgeweights[1].left === nothing
@assert all(p -> p.edgeweights[1].right === nothing, parallelpaths(graph, 3, 4))
```

`one(C)` is called separately for each implicit unit coefficient. If weights
hold mutable state, their constructors should allocate independent state
for each edge.

## Graph lifetime

`construct` builds the complete path index before returning a graph. The
adjacency lists and index arrays are read-only. To change connectivity,
call `construct` again. Writing directly to internal backing arrays is
unsupported and can invalidate path queries.

Paths share mutable payloads, edge weights and node locks. Changes to these
objects do not trigger reclassification. Rebuild if a change affects the
keys used for sharing. Multiple graphs can attain the same optimal size.

## Scope and known limitations

- No serialization, no multi-source/multi-sink traversal, and no generic
  Graphs.jl-style interface.
- Node/edge types are internal; users should work with `DAG`
  and `DirectedPath`, not with node/edge objects.
- `node.lock` is a `ReentrantLock`; it is exposed to path users through
  `DirectedPath.locks`, not as a public node type.

## Testing

From the repository root, run the package tests in the project environment.

```sh
julia --project -e 'using Pkg; Pkg.test()'
```

The suite includes all nonempty subsets of length-three binary sequences,
seeded random cases and independent minimum-cover checks. Run the larger
length-four enumeration and benchmarks with

```sh
COMPACTDAG_EXHAUSTIVE=1 julia --project -t1 test/runtests.jl
julia --project -t2,1 test/runtests.jl
julia --project -t1 test/bench_construction.jl
```

## Internal architecture

The LorR cover tie-break above affects correctness. Edge insertion order
controls traversal and path order independently of that choice.

- `classification/` interns keys into a `Classification`. Indexing it by site
  returns views of the left, right and site classes.
- `algorithm/` implements `ws = workspace(algo, classes, nworker, timer)` and
  `groups(algo, ws, l)`. The workspace holds data for one build. Each group is a nonempty, ascending list of term IDs.
  Groups partition the terms and their iteration order defines node creation
  order. LorR solves buckets in parallel. LandR generates one layer at a time.
- `builder/` consumes the ordered sequence of layer partitions. `connect!` dispatches on
  the edge policy. Unit edges retain first-occurrence order and weighted
  edges use sorted node pairs to preserve traversal and path order.
- `core/` owns graph storage and traversal. `path/` builds the frozen graph's
  integer index and constructs both kinds of path through `makepath`.
- `scheduler/` separates eligibility (`ReadyQueue`) from selection
  (`pick` and `record!` for cooldown or greedy scheduling). A `QueueMetric`
  uses bit masks or sorted adjacency lists according to the window's layer widths.

For `window > 1` and at least two edges, the scheduler compares cooldown
at one and two windows with greedy selection. Each candidate allows legal
moves up to `min(window, 8)` positions earlier. Scoring prioritizes pairs
sharing endpoints less than `window` positions apart, then spacing of shared
endpoints, then separation of nearby edges. This heuristic has no global
optimality guarantee. Run `julia --project -t8 test/bench_frontierpaths.jl`
to compare scheduling time and conflicts.

These are internal interfaces. Callers only need the public construction
and path APIs.

### Type conventions

| Dispatch type | Methods supplied by each implementation |
|---|---|
| `AbstractDAGAlgo` | `workspace(algo, classes, nworker, timer)`, `groups(algo, ws, l)` |
| `AbstractEdgePolicy` | `connect!(builder, policy)`, `finish!(policy, L)` |
| `AbstractSchedulingStrategy` | `pick(strategy, queue, order)`, `record!(strategy, u, v, step)` |
| `AbstractNeighborhood` | `degreeof`, `adjacent`, `common_neighbor` |

Use these types for dispatch and keep concrete implementations in parameterized
fields. Internal positions use `Int`. Public path queries accept `Integer`.
Payload callbacks may be callable structs. The default key hooks leave both
arguments generic so that users can specialize just the term argument without
a dispatch ambiguity. Test inference at the boundaries of specialized methods
with `@inferred`.

## Provenance

Extracted from [TenetKit](https://github.com/KunyangDU/TenetKit.jl) `dev` at commit `a2e76f2`.

## License

No open-source license has been selected for this repository.
