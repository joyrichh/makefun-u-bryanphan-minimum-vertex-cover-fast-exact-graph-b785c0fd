# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) [![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/joyrichh/makefun-u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) [![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/joyrichh/makefun-u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty [Minimum Vertex Cover: Fast Exact Graph Kernel](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

`main.py` (Python 3 standard library only, imports just `os`/`sys` for fast
startup) reads one batch from `/input/<id>.in` — `T` graphs, each `N M`
followed by `M` undirected edges, `N <= 40`, `T <= 64`, duplicate edges
allowed — and writes the exact minimum vertex cover size of each graph, one
integer per line, to `/output/<id>.out`.

## How it wins: a layered exact kernel, not one search

Most exact solvers pick a single branch-and-bound and lose on the graph
family it is weak on. This entry routes each piece of the input to the
engine that is provably fastest for it, all on integer bitmasks:

1. **Component split** — mask-frontier BFS; cover sizes add over components,
   so disconnected inputs (disjoint cliques, forests, mixed batches)
   collapse immediately.
2. **Bipartite components via König's theorem** — BFS bipartition, then
   maximum matching (greedy warm start + Kuhn augmenting paths). Trees,
   paths, stars, grids and random bipartite graphs are solved in
   polynomial time, never searched.
3. **Kernel reductions** — isolated vertices dropped; every degree-1
   vertex forces its neighbour into the cover (all leaf neighbours taken
   simultaneously); universal vertices are taken outright. Each reduction
   re-splits the remainder, which can expose new bipartite components.
4. **Two exact engines for what is left**, chosen by measured crossover:
   - very sparse components (average degree ≤ 2.5) or a small cover
     already in hand: **bitmask branch-and-bound** on a maximum-degree
     vertex (take `v`, or exclude `v` and take all its neighbours), with a
     maximal-matching lower bound, a max-degree greedy upper bound, and
     memoisation on the vertex mask;
   - everything else: **maximum independent set** (`tau = n - alpha`) by
     maximum-clique branch-and-bound with a greedy-colouring bound on the
     complement graph, seeded by two greedy independent sets. The
     colouring bound is dramatically stronger than matching bounds on
     medium/dense and regular graphs (e.g. random cubic batches run
     ~4x faster through this engine than through cover branching).

## Verification (local)

- All 3 public examples (`ex1-brief`, `ex2-edges`, `p1-practice`) match the
  reference outputs exactly.
- Differential test vs brute-force enumeration: 6,000 random graphs
  (`N <= 16`, densities 0–1) plus 800 graphs forced through each engine
  separately — 0 mismatches.
- Stress, 64-graph batches, wall time including Python startup (best of 3,
  local machine): `G(40,p)` for p = 0.05/0.1/0.25/0.5/0.75/0.9 in
  37/66/81/59/58/58 ms; random cubic 133 ms; `K40` with every edge
  duplicated 74 ms; empty 30 ms; path 34 ms; star 33 ms; random bipartite
  38 ms; disjoint cliques 34–36 ms — every batch far under the 1.0 s
  public / 1.9 s hidden caps.
- Edge cases: `N=1, M=0`, duplicate/reversed edges, disconnected graphs,
  `T=64`.

## Run locally

```sh
python3 -P -s main.py input.in output.out   # or pipe a batch on stdin
```

In grading, the program is run as `python3 -P -s main.py` and uses the
`/input/<id>.in` → `/output/<id>.out` paths automatically.

## License

MIT — see [LICENSE](LICENSE).
