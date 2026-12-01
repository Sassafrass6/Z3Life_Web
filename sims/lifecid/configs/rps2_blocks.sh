#!/usr/bin/env bash
# Isolated 2x2 blocks (2x2 live cells, all 12 surrounding cells empty) on the three triangle maps.
# Same grid, seeds and keys as configs/rps2_maps.sh and rps2_tilted.sh, so these runs reproduce exactly
# the same trajectories; only block counting is added (code lengths are already in runs/maps/*).
# late_blocks: per 1000 cells, averaged over the 10 final-state frames (frozen state after absorption):
# total, pure A/B/C, stable mixed, unstable mixed (3A+1B, 3B+1C) and the 15-composition histogram.
# Run from sims/lifecid: bash configs/rps2_blocks.sh   (~25 min)
set -euo pipefail
X=./target/release/lifecid
C="--rules RPS2 --triangle 40 --sizes 256,512 --seeds 4 --tau-max 10000 --bins 40 --snaps 0 --late-snaps 10 --late-from 0.5 --blocks"
$X sweep $C --est "" --alphas 0.91 --out runs/maps/blocks_a0.91.jsonl
$X sweep $C --est "" --alphas 0.85 --out runs/maps/blocks_a0.85.jsonl
$X sweep $C --est "" --alpha-plane 0.91,0.70,0.91 --time-alpha 0.91 --out runs/maps/blocks_tilted_0.91_0.70_0.91.jsonl
