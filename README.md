# CompactDAG.jl

**Optimal compression of equal-length sequences into DAGs under prescribed sharing rules for sparse MPOs.**

CompactDAG turns operator strings into a layered directed acyclic graph (DAG).
Each site occupies one layer. Each distinct string follows one complete path.
MPS algorithms can query paths across a local window to reuse shared parts of
sparse matrix product operator (MPO) contractions.

| Algorithm | Sharing rule | What it minimizes |
|---|---|---|
| **LorR** | Share a local operator across terms with the same prefix or suffix. Edges carry term coefficients. | Nodes per layer and in total |
| **LandR** | Merge prefixes with identical sets of possible suffixes. All edge weights are one. | Deterministic states at each cut |

These guarantees apply under the respective sharing rules and consistent
operator keys. Neither algorithm guarantees the smallest general MPO bond dimension.

## Compression results

Compression is the ratio of unshared to compressed node counts, including
one source and one sink. Peak width counts nodes in the widest physical layer.

### [Long-range Ising Hamiltonian](examples/ising.jl)

$$
H = \sum_{1 \le i < j \le 12} \lambda^{j-i-1} Z_i Z_j,
\qquad \lambda = 0.8.
$$

Both graphs encode the same 66 Pauli strings. LorR stores the coupling on an
edge. LandR places $\lambda I$ at each site between the two $Z$ operators.

| Graph | Nodes | Peak layer width | Compression |
|---|---:|---:|---:|
| Unshared | 794 | 66 | 1.00× |
| LorR | 74 | 9 | 10.73× |
| LandR | 54 | 5 | 14.70× |

### [All-to-all correlations on 16 sites](examples/all2all.jl)

```math
C^{(k)}_{i_1,\ldots,i_k} = \prod_{a=1}^{k} O_k^{(i_a)},
\qquad 1 \le k \le 4,\quad 1 \le i_1 < \cdots < i_k \le 16.
```

Each order $k$ uses a distinct operator $O_k$ on the selected sites and the
identity elsewhere. A single graph holds all 2,516 strings across the four orders.

| Graph | Nodes | Peak layer width | Compression |
|---|---:|---:|---:|
| Unshared | 40,258 | 2,516 | 1.00× |
| LorR | 736 | 89 | 54.70× |
| LandR | 248 | 18 | 162.33× |

### [All-to-all benchmark on 100 sites](examples/all2all_100.jl)

The same four orders yield **4,087,975 strings** and 408,797,502 unshared
nodes. Both graphs have exactly 4,087,975 complete paths. LandR's peak
layer width stays at 18 in both the 16-site and 100-site examples.

| Metric | LorR | LandR |
|---|---:|---:|
| Nodes | 69,494 | 1,760 |
| Edges | 4,157,467 | 3,306 |
| Peak layer width | 1,580 | 18 |
| Compression | 5,882.49× | 232,271.31× |
| Median build time | 16.55 s | 15.63 s |
| Median cumulative allocations | 47.03 GiB | 23.20 GiB |
| Maximum process RSS | 13.03 GiB | 11.96 GiB |

Each algorithm ran in three separate processes on a 48 GiB Mac with Julia
1.11.5 and four threads. Build time and allocations cover only `construct`
after warm-up. Peak resident memory includes warm-up and sparse inputs.

[Usage guide](AGENTS.md) · [Technical reference](docs/reference.md) · [Release notes](CHANGELOG.md)
