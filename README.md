# 0/1 Knapsack Blitz — Fastest Exact Solver

[![make.fun](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![rank](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/tovant28-gif/knapsack-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)
[![reward](https://make.fun/badge/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313/tovant28-gif/knapsack-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313)

Exact 0/1 knapsack solver in Python 3.13 (standard library only), built for
the make.fun bounty
[0/1 Knapsack Blitz: Fastest Solver Wins](https://make.fun/bounty/u-hamsyh-0-1-knapsack-blitz-fastest-solver-wins-ccf0b313).
It reads a batch of cases from `/input/<id>.in` and writes one optimal value
per case to `/output/<id>.out`. Every answer is exact — no heuristics.

## How it works

Each case is dispatched to the cheapest exact method for its shape:

- **All fit** — if every usable item fits, the answer is their total value.
- **SWAR-packed DP over capacities** — the DP row is packed into one big
  integer (one field per capacity); a transition is ~12 C-level big-int
  ops, so a whole row updates at machine-word speed. Used when
  `n * (W + 1)` is small.
- **SWAR-packed DP over values** — same packing trick for min-weight per
  value, used when `n * (total value + 1)` is small (tiny values, huge
  weights).
- **Meet-in-the-middle** — both halves enumerated and pruned to their
  Pareto-optimal lists, then combined with binary search. Used for
  `n <= 32` with huge capacities and values.
- **Pareto-frontier DP** — safety net for anything else.

Field widths are sized per case from the actual totals, with a guard bit,
so the packed arithmetic never carries between fields. Per-case packing
parameters are cached across the batch.

## Correctness

Verified against brute force on 4,000 random small instances (including
`W = 0`, `N = 0`, zero values, weights up to `10^12`, `W` up to `10^18`),
plus 300 value-DP-shaped and 200 meet-in-the-middle-shaped instances
checked against an independent Pareto-frontier solver — 0 mismatches.
All 4 public kit examples pass.

## Layout

- `main.py` — the whole solver (the entrypoint).
- `LICENSE` — MIT.
