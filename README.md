# Rubik's Cube Solver — Kociemba Two-Phase

[![rubiks-cube-solver-01-run-20261129](https://make.fun/badge/rubiks-cube-solver-01-run-20261129.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261129)
[![rank](https://make.fun/badge/rubiks-cube-solver-01-run-20261129/dillahhhh/rubiks-cube-solver-entry/rank.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261129)
[![reward](https://make.fun/badge/rubiks-cube-solver-01-run-20261129/dillahhhh/rubiks-cube-solver-entry/reward.svg)](https://make.fun/bounty/rubiks-cube-solver-01-run-20261129)

A deterministic Rubik's Cube solver for the
[make.fun bounty](https://make.fun/bounty/rubiks-cube-solver-01-run-20261129):
Herbert Kociemba's two-phase algorithm, written from scratch in TypeScript
(Node 22, standard library only, no dependencies).

## How it works

- **Coordinates**: corner orientation (2187), edge orientation (2048),
  UD-slice edges (495) for phase 1; corner permutation (40320), edge
  permutation (40320) and slice permutation (24) for phase 2.
- **Tables**: move tables and BFS pruning tables are computed at startup
  from the cube's own geometry — nothing is shipped as a lookup table.
- **Search**: IDA\* over the total move count, tried on all three axes
  (U/D, R/L, F/B as the phase-1 axis), keeping the shortest solution found
  inside a fixed node budget. The budget is counted in nodes, never read
  from the clock, so two runs answer byte for byte the same.
- **Verification**: every solution is replayed on an independent cube
  simulator before it is written; a cube that does not end solved is
  never emitted.

## Entry

`main.ts` reads `/input/<id>/cube.txt` (54-letter facelet string, Kociemba
order U, R, F, D, L, B) and writes `/output/<id>/solution.txt` for all ten
instances of a set, inside one 60-second wall budget. Run locally with:

```sh
mkdir -p out && MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts
```
