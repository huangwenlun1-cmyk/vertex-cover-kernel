# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/huangwenlun1-cmyk/vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/huangwenlun1-cmyk/vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to
40 vertices each, in a single Python 3.13 standard-library program.

## How it works

Adjacency is stored as Python integer bitmasks, so neighbourhood
operations are single big-int ops and duplicate or reversed edge lines
collapse for free. Each graph is split into connected components
(isolated vertices never belong to a cover) while two-colouring them:

- A bipartite component is answered by König's theorem: the minimum
  vertex cover equals a maximum matching, found with augmenting paths
  from the smaller side.
- Any other component is solved through its complement. A minimum
  vertex cover is the complement of a maximum independent set, i.e. a
  maximum clique of the complement graph. That is found by a
  branch-and-bound search whose upper bound is a greedy colouring of
  the candidate set — each colour class is a clique of the original
  graph, so it contributes at most one vertex to an independent set —
  seeded with a greedy independent set (lowest degree first) as the
  lower bound. Sparse components whose degrees vary are first
  renumbered by degree, which makes the colouring bound tighter there.

Input is parsed with a single `map(int, data.split())` pass; answers
are written in input order, one integer per line.

## Running

```
python3 -P -s main.py
```

The program reads the single `<id>.in` file in `$MAKEFUN_INPUT_DIR`
(default `/input`) and writes `<id>.out` (mode 0644) to
`$MAKEFUN_OUTPUT_DIR` (default `/output`). Input format: first line
`T`, then per graph a line `N M` followed by `M` edge lines `u v`.
Output: `T` lines, the minimum vertex cover size of each graph.

## License

MIT, see [LICENSE](LICENSE).
