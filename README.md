[![make.fun](https://make.fun/badge.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202)

# nonogram-solver

A deterministic nonogram solver for the make.fun bounty
`nonogram-solver-01-run-20261202`. Single file, no dependencies, no network,
no clock, no randomness — the whole search budget is counted in line solves
and search nodes, so two runs produce byte-identical output.

## Method

1. **Exact line solving.** Each row/column is solved with a forward/backward
   dynamic program over its block placements. The DP is boolean (a placement
   is feasible or not), so it never enumerates placements: a 70-cell line can
   have astronomically many placements and is still solved in O(k·L). Cells
   every consistent placement agrees on are forced; a line with no consistent
   placement is a contradiction. Propagation runs to a fixed point over
   dirty rows/columns.
2. **Single-cell probing.** Each unknown cell is tried both ways with full
   propagation; a value that contradicts is ruled out, and cells both trials
   agree on are kept. Bounded by a fixed line-solve budget (never by time).
3. **Backtracking search.** Branches on the line with the fewest unknown
   cells, then the fewest placements (counted with a capped counting DP), and
   tries that line's placements in order; when a line has too many placements
   it falls back to branching on a single cell of that line. Fixed order,
   fixed node budget.
4. **Budgeting.** Work is budgeted per puzzle by size (30k line solves for
   ≤30 sides, 400k for 40–50, 40k for 60–70 so an unsolvable large puzzle
   fails fast instead of eating the 60 s wall shared by the set). If the
   budget is exhausted without a solution, the solver still writes a
   correctly formatted grid (unknown cells as `.`), so every instance is
   always answered.

The grid is an `Int8Array` (0 unknown, 1 filled, 2 empty); all DP scratch
arrays are allocated once per puzzle and reused.

## Usage

```sh
node main.ts
```

Reads `/input/<id>/puzzle.txt` (or `$MAKEFUN_INPUT_DIR`) and writes
`/output/<id>/solution.txt` (or `$MAKEFUN_OUTPUT_DIR`), creating the output
directories. Runs on Node 22 (plain JavaScript in a `.ts` file).

## Measured results

Practice set (`grade-local --driver process`, two executions):

| instance | size | result |
|----------|------|--------|
| i001 | 22×17 | solved |
| i002 | 23×20 | solved |
| i003 | 30×24 | solved |
| i004 | 26×21 | solved |
| i005 | 44×43 | solved |
| i006 | 49×40 | solved |
| i007 | 61×66 | unsolved |
| i008 | 60×67 | unsolved |
| i009 | 65×69 | unsolved |
| i010 | 65×68 | unsolved |

- **Score 600,000** (6,000/10,000 points), all 10 instances answered.
- Wall time 5.2 s and 5.0 s on the two executions (60 s budget) — 9% of it.
- Two executions byte-identical (deterministic; L1 regrade reproduced).
- House baseline `line-guess 1.0.0` on the same set: **200,000** (solves
  only i001 and i003). This solver scores strictly above it.

Three extra random sets drawn with the kit's own generator (different seeds,
same tiers): 6,000, 6,000 and 5,000 — the small and medium puzzles solve
reliably; one medium puzzle in the third set needed more search than its
budget allowed.

## Known limits

The 60–70 tier (density ≈ 0.5) is the hard core: after line solving almost
every cell is still unknown and every line has on the order of a million
placements, so single-cell probing barely moves and the search tree is
enormous. A marginal (belief-propagation) branching order was tried and
measured worse than the plain order, so it was left out. Cracking that tier
would need a stronger global inference (e.g. probing at search nodes or a
SAT-style encoding), which is the main risk on the final set.
