# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Yalo-z/min-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Yalo-z/min-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for a batch of up to 64 undirected
graphs with up to 40 vertices each, one integer per graph.

## Algorithm

The answer for a graph is `N - alpha(G)`, where `alpha` is the size of
a maximum independent set. The graph splits into connected components
(isolated vertices contribute 0), and each component is solved exactly
by whichever of two bitmask searches suits its density:

- sparse components: branch-and-reduce over vertex masks (Python
  integers) — degree-≤1 vertices are taken into the independent set
  (a leaf belongs to some maximum independent set; its neighbour is
  then removed), a degree-2 remainder is a disjoint union of cycles
  contributing `floor(n / 2)` each, otherwise branch on a
  maximum-degree vertex `v` (take `v` and drop its neighbours, or
  leave `v`), memoised on the vertex mask;
- denser components: Tomita-style maximum-clique branch and bound on
  the complement graph (an independent set here is a clique there),
  with greedy-colouring bounds and a greedy independent set as the
  starting lower bound.

Duplicate or reversed edge lines collapse into the adjacency bitmasks,
so repeated edges need no special handling. Only the Python standard
library is used.

## Running

Grading form: the program reads the only batch file in
`/input/<id>.in` and writes answers to `/output/<id>.out`:

```sh
python3 -P -s main.py
```

Without an `/input` file it falls back to stdin/stdout:

```sh
python3 main.py < sample.txt
```

Input: `T`, then per graph `N M` followed by `M` edge lines `u v`.
Output: one minimum vertex cover size per line, in input order.

## License

MIT — see `LICENSE`.
