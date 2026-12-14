# makefun-vertex-cover

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/xsrazy/makefun-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/xsrazy/makefun-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty "Minimum Vertex Cover: Fast Exact Graph Kernel": an exact minimum vertex cover solver for small graphs (N <= 40, T <= 64), where the least CPU time wins.

The entry code was created by GPT+ after a head-to-head comparison of exact algorithms and a performance revision round; the assistant only executed the build (packaging, testing, and publishing).

## How it works

`main.py` is a Python standard-library-only program with no network access. It splits each graph into connected components; bipartite components are solved exactly with Koenig's theorem (maximum matching), and every other component is solved through its complement as an exact maximum clique with Tomita-style greedy coloring branch-and-bound, so the minimum vertex cover size is `n - alpha` for that component. Duplicate and reversed edges collapse into bitmask adjacency, and isolated vertices contribute nothing.

Input format: the first integer is `T`, then each graph is `N M` followed by `M` edges `u v` (0-based). Output is one integer per graph, the size of a minimum vertex cover.

## Run

```sh
python3 main.py < input.txt
```

When `/input/<id>.in` files are present, the program instead writes each answer to `/output/<id>.out` (mode `0644`).

Entered on make.fun: https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd
