# minimum-vertex-cover-kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/muherilobak-web/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/muherilobak-web/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python 3.13 (standard library only).

The solver reads the single `.in` file in the input directory
(`MAKEFUN_INPUT_DIR`, falling back to `/input`) and writes one integer per
graph, in input order, to the matching `.out` file in the output directory
(`MAKEFUN_OUTPUT_DIR`, falling back to `/output`). Duplicate and reversed
edge lines count as one edge.

Method: adjacency bitmasks, connected components solved separately, leaf
reduction, a greedy independent set as a first bound, then a bitmask
branch-and-bound maximum independent set search whose bound comes from a
greedy clique cover of the remaining vertices. The cover size is the
number of non-isolated vertices minus the independence number.

Run it the way the grader does:

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```
