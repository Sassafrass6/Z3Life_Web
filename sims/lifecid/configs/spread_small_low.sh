#!/bin/bash
# Spreading exponents at the Y+B-gas band edge (user, 2026-12-06; lower set, queued after spread_small.sh): w = (0.125, 0.175, 0.7), v7.4, alpha 0.9405, 0.941,
# 0.942, L 2048, 128 seeds, 30,000 steps. Patch mode of v5damage, no frames: reference = the frozen final board of
# band_fine L2048 alpha 0.94 seed 0 (runs/spread/sea_a0.940_s0_L2048.bin), twin = same board with a disc of fresh soup
# (radius 8) at the centre, shared noise. 40 log-spaced compares, each with a partner 2 steps later: D (footprint), R2
# from the centre, Na (extra active cells). A pair stops once Na = 0 at 3 consecutive partner compares.
# DP at the critical point: survival ~ t^-0.451, <Na> ~ t^0.230, R2 ~ t^1.133.
BIN=target/release/lifecid
D=D:/TriLife/runs/spread
echo "start $(date)"
$BIN v5damage --rule v7.4 --weights 0.125,0.175,0.7 --alphas 0.9405,0.941,0.942 --seeds 0..128 --l 2048 --burn 0 \
  --steps 30000 --log-compares 40 --quiet-stop 3 --init-board $D/sea_a0.940_s0_L2048.bin --patch 8 --max-mb 2400 \
  --out $D/small_patch_low_L2048.jsonl 2>&1 | tail -20
echo "done $(date)"
