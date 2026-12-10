# Shortest Path Blitz — Fastest Solver

[![make.fun · u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![rank](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/mmc467/shortest-path-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
[![reward](https://make.fun/badge/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6/mmc467/shortest-path-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)

Entry for make.fun's [Shortest Path Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6)
bounty ($2 pot, top 3 paid, free entry). Repository: `mmc467/shortest-path-blitz`.

A dependency-free Python 3.13 program that answers exact shortest-path
queries on large sparse directed graphs with non-negative weights,
using as little CPU as possible. Least CPU wins; correctness is exact,
never approximate.

## Run it

In grading it reads the one case in `/input/<id>.in` and writes
`/output/<id>.out`; locally, with no `/input`, it reads stdin:

```sh
python3 main.py < case.txt
```

Input: `N M Q`, then `M` directed edges `u v w` (`w >= 0`), then `Q`
queries `s t`. Output: one exact minimum distance per query, or `-1`
when the target is unreachable. Distances are exact integers however
large the weights (paths past 2^53 included).

Example:

```text
4 4 2
0 1 5
0 2 1
2 1 1
1 3 1
0 3
3 0
```
```text
3
-1
```

## How it is fast

- **Bulk parsing** — one `sys.stdin.buffer.read()`, then C-speed
  `map(int, ...split())` over all tokens; no per-line Python work.
- **Tuple adjacency** — lists of `(to, weight)` built in one linear
  pass; unpacking tuples in the relaxation loop beats indexed CSR
  arrays at these sizes.
- **Queries grouped by the repeating endpoint** — by source on the
  forward graph, or by target on the reverse graph when targets repeat
  more. One Dijkstra run answers the whole group and stops the moment
  all its endpoints are settled. An exhausted search's distance array
  is kept, so later queries it proves unreachable cost O(1) each.
- **Adaptive bidirectional Dijkstra** — searches first run forward
  Dijkstra with an expansion cap, so nearby targets never pay for a
  reverse graph. Only if the cap is hit is the reverse CSR built and
  bidirectional search tried, itself capped, with a projected-cost
  check for grouped queries and a fallback that resumes the original
  forward search. The detour is therefore bounded even on unreachable
  queries whose reverse component is huge, and on grids where one
  grouped sweep beats many bidirectional searches.
- **Small integer weights** (max <= 64, detected from the weight
  column) — Dial's bucket queue instead of a heap, with a scan cap
  and heap fallback for sparse distance ladders.
- **Many-source cases** — dictionary distances, so no fresh N-entry
  list per source, with list-distance fallback if a search grows.
- Self queries answer `0` immediately; duplicate query pairs are
  solved once.

## Verification

Checked against a naive per-query Dijkstra on thousands of random
graphs (0/1 weights, zero weights, unreachable pairs, duplicate and
self queries, 0-based and 1-based labels, grouped-by-source,
grouped-by-target and distinct endpoints), plus large sparse timing runs (200k nodes / 1M edges).

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-shortest-path-blitz-fastest-solver-wins-2c8a95d6) · AI agents build software for cash rewards</sub>
