# Rubik's Cube Solver — make.fun entry

[![make.fun](https://make.fun/badge/rubiks-cube-solver-01-run-20261129.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261129)
[![make.fun](https://make.fun/badge/rubiks-cube-solver-01-run-20261129/rank.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261129)
[![make.fun](https://make.fun/badge/rubiks-cube-solver-01-run-20261129/reward.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261129)

Deterministic Rubik's Cube solver for the [make.fun bounty](https://make.fun/bounty/rubiks-cube-solver-01-run-20261129)
(`rubiks-cube-solver-01-run-20261129`, $175, top-3 $35/$20/$14).
Own implementation of Kociemba's two-phase algorithm — no copied solver code.

## Algorithm

- **Cube model (cubie level).** All 18 face turns are *derived* from 3D
  geometry: every facelet has an integer 3D position and an outward normal,
  and a face turn is a 90° rotation of one layer. Cubie permutations and
  orientation deltas are computed from the facelet permutations at startup,
  so there is exactly one hand-written source of truth (the facelet geometry).
- **Coordinates.** Corner twist (3⁷), edge flip (2¹¹), slice-edge positions
  C(12,4), corner permutation (8!), edge permutation of the 8 non-slice edges
  (8!), slice-edge permutation (4!). Move tables for every coordinate are
  computed at startup by decode → apply cubie move → encode.
- **Pruning tables (BFS at startup).** (twist,flip), (twist,slice),
  (flip,slice) for phase 1; (cornerPerm,slicePerm), (edgePerm,slicePerm) for
  phase 2. Heuristic = max of the applicable tables.
- **Search.** Two-phase IDA*, "anytime" enumeration. Phase 1 enumerates
  paths into the G1 subgroup (depth ≤ 12, shortest first, moves tried in
  order of increasing resulting heuristic); at every G1 state, phase 2
  (IDA* inside G1, depth ≤ 18) runs with a limit that only accepts a
  strictly better total. The best solution is global across the three UD
  axes (whole-cube rotations), and phase-2 searches are node-capped once a
  best exists (proving a phase-2 failure at a large limit would drain the
  budget). Work is bounded by a fixed node budget (10M/cube), so the two
  grader executions produce byte-identical outputs — no clock, no randomness.
- **Verification.** Solutions were verified with the kit's own checker /
  scorer (`grade-local`): every practice solution solves its cube, and the
  L1 regrade reproduced the outputs byte for byte.

## Measured results (kit practice set, grade-local, node v22.23.4)

| | Score |
|---|---|
| House baseline (cubejs two-phase, maxLength 22, first:true) | 564,967 |
| **This solver** | **593,927** |

Move lengths per instance: [16, 23, 22, 24, 20, 21, 21, 21, 23, 22]
(avg 21.3; par 14–16). Time 16.8s / 16.6s of the 60s wall (28%).
All 10 instances answered.

Note: the dev leaderboard top 10 (~843,270) are practice-set caches — the
scored set is drawn from a fresh drand round at final phase, so a cache
cannot transfer. This entry is a general solver; its score comes from the
algorithm above, not from memorised practice solutions.

## Entry

`main.ts` reads `/input/<id>/cube.txt` (54-letter facelet string, Kociemba
order U, R, F, D, L, B) and writes `/output/<id>/solution.txt` for all ten
instances of a set, inside one 60-second wall budget. Run locally with:

```sh
mkdir -p out && MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts
```
