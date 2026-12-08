# 0/1 Knapsack Blitz — exact solver

[![make.fun · u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/hanifestore/knapsack-blitz-solver/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/hanifestore/knapsack-blitz-solver/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Entry for the make.fun bounty
[0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
($2, 3 places, free entry).

One Python 3.13 program (`main.py`, standard library only, no network).
It reads a batch of 0/1 knapsack cases from `<input>/<id>.in` — the only
file in the input directory — and writes one answer line per case to
`<output>/<id>.out`. The directories are the `/input` and `/output`
mounts in a container; the harness also names them through the
`MAKEFUN_INPUT_DIR` and `MAKEFUN_OUTPUT_DIR` environment variables
(which the process driver sets to the mounts' host directories), so
those are read first and `/input`, `/output` are the fallback.
Standard input is closed and standard output is not read, so the program
works purely on those two files. Every answer is the exact optimal integer
value.

## Input format

```
T
N W
w1 v1
...
wN vN
... (repeated per case)
```

Bounds (per the bounty rules): `1 ≤ T ≤ 2000`, `0 ≤ N ≤ 20000`,
`0 ≤ W ≤ 10^18`, `1 ≤ weight ≤ 10^12`, `0 ≤ value ≤ 10^9`. Every case
meets at least one of four bounds: `n·W ≤ 2,000,000`, `n·(total value) ≤
2,000,000`, `n ≤ 30`, or every usable item fits.

## Method (per case)

`n` = usable items (weight at most `W`, value above 0), `tv` = their total
value, `tw` = their total weight.

1. Nothing usable → `0`.
2. Every usable item fits (`tw ≤ W`) → `tv`, no DP at all.
3. `n ≤ 30` → meet in the middle: each half's subset list is pruned to
   its Pareto frontier as it grows, then the two frontiers are swept
   against each other. (Subset enumeration is the fallback if a half
   frontier ever grows past its cap.)
4. `n·W` small → SWAR packed DP over capacities; `n·tv` small → SWAR
   packed DP over values. The cheaper dimension wins.
5. Otherwise → Pareto-frontier DP (safety net).

The SWAR DP packs a whole DP row into one Python int, `B` bits per cell
(`B − 1` value bits plus one guard bit), so one item costs a handful of
big-int ops instead of a Python-level loop over the capacity. The
elementwise max/min of two packed rows uses the guard-bit trick:
`(a | H) − b` keeps a guard bit set exactly where `a ≥ b`, and the
value bits of that difference hold `a − b` there, so the per-field
max/min is one masked add/subtract. For large capacities the frontier
is tried first when weight and value are nearly uncorrelated (a cheap
Pearson gate), under a break-even cap, falling back to SWAR.

Two extra exact reductions: items heavier than `W` or worth `0` are
dropped up front, and when there are far more items than distinct
weights, only the `⌊W/w⌋` highest-value items of each weight `w` are
kept (at most that many can ever fit — an exchange argument).

Everything is deterministic: no randomness, no clock reads, no
time-based cutoffs. Two runs over the same input write byte-identical
output.

## Files

- `main.py` — the solver (the only program file)
- `LICENSE` — MIT
- `README.md` — this file
