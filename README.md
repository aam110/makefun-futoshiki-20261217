# Futoshiki Blitz — Fastest Inequality Grid Solver

[![make.fun](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/aam110/makefun-futoshiki-20261217/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/aam110/makefun-futoshiki-20261217/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Bounty: https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989

A single-file Python (stdlib only) solver for Futoshiki puzzles: Latin
grids of size 4x4 to 8x8 with given digits and `<` inequality clues
between cells, each puzzle guaranteed to have a unique solution.

## How it works

- Every cell carries a bitmask domain of the values it can still take.
- Propagation is queue-driven: only cells whose domain just shrank are
  processed. A settled (singleton) cell removes its value from all
  row/column peers, and an inequality `a < b` trims `a` to values
  below `max(b)` and `b` to values above `min(a)`, so bounds travel
  through still-empty cells instead of waiting for a neighbour to fill.
- When the queue drains, the rows/columns touched since the last scan
  are checked for hidden singles — a value that fits in exactly one
  cell of the unit — using a seen-once / seen-twice mask trick. Forced
  cells feed straight back into the queue. A value that fits nowhere in
  a unit kills the branch immediately.
- Search branches on the cell with the fewest remaining values (MRV),
  breaking ties toward the cell involved in the most inequalities and
  trying values largest first (measured faster than smallest-first on
  every local test set), copying the domain list per branch.
- Input is read once as bytes and split into ints; peer lists and
  row/column units are cached per grid size across the whole batch.

Correctness first, then speed: the propagation above settles most
puzzles with little or no branching, which is where the CPU time is
won against plain backtracking.

## How to run

The grader runs:

```
python3 -P -s main.py
```

It reads the `.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) and
writes the matching `.out` file to `$MAKEFUN_OUTPUT_DIR` (default
`/output`). For a quick local check you can also pipe a puzzle batch
through stdin:

```
python3 main.py < sample.in
```

Input format: first integer `T` (number of puzzles); per puzzle `N K`,
then the `N x N` grid (`0` = empty), then `K` lines `r1 c1 r2 c2`
(0-indexed) meaning `grid[r1][c1] < grid[r2][c2]`. Output is the solved
grid per puzzle, `N` lines of space-separated values, in input order.
