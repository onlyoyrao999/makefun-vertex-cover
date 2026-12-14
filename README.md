# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/onlyoyrao999/makefun-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/onlyoyrao999/makefun-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
with up to 40 vertices each, in pure Python 3.13 (standard library only).
Reads the single file in `/input/`, writes one integer per graph to the
matching file in `/output/`. Duplicate edges collapse naturally into
adjacency bitmasks.

## Approach

- Adjacency is stored as Python integer bitmasks, so neighbourhood
  operations are single big-int ops.
- Each graph is split into connected components by a layered bitmask BFS
  that 2-colours as it goes. Bipartite components (including forests) are
  solved exactly by a maximum matching (Kőnig's theorem).
- Other components use one of two exact branch-and-bound searches for a
  maximum independent set (cover = vertices outside it), chosen by density
  and low-degree vertex count:
  - Sparse, reducible graphs: branch on a maximum-degree vertex
    (exclude it, or include it and drop its closed neighbourhood), taking
    degree-≤1 vertices greedily, pruned by a greedy clique-cover bound.
  - Denser graphs: Tomita-style maximum-clique search on the complement
    graph with greedy colouring bounds, all candidate sets as bitmasks.

Verified against the public examples, brute force on hundreds of random
small graphs (including duplicate edges), and structured cases (complete,
empty, complete multipartite, Petersen, Kneser, Paley, circulant, grids,
crowns, disjoint unions, wheels, hypercube).
