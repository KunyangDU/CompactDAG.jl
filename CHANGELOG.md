# Changelog

## 0.1.0 (2026-12-15)

Initial release of CompactDAG for constructing and querying layered sparse-MPO
graphs. Requires Julia 1.10 or later.

- Build a `DAG{T,W}` with `LorRalgo()` for weighted terms
  or `LandRalgo()` for deterministic sharing with unit coefficients. Both
  algorithms require an explicit coefficient vector.
- Use `one(eltype(weights))` for unit coefficients. Support endpoint-aware
  weight constructors on every edge, including source and sink edges.
  Customize conversion with `CompactDAG.edgevalue`.
- Build the path index once. Rebuild the graph to change its read-only topology.
- Customize term equivalence through site, prefix and suffix keys.
  Choose recursive classification or independent keys.
- Set `nworker` to limit construction parallelism.
- Enumerate interval paths with `parallelpaths`, group them by destination
  with `orientate`, or traverse single-edge paths in propagation order with
  `frontierpaths`.
- Read node positions, payloads, edge weights and shared node locks directly
  from each `DirectedPath`.
