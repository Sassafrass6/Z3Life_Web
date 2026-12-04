#!/bin/bash
# Y/B Ising gas, step 1 (user, 2026-12-04): find the metastable Y/B weights at alpha = 0.70.
# v7.4, decay 0, density 0.4, start with Y and B only (R cells split 50/50 into Y and B: --init-drop C --init-drop-even).
# Grid configs/yb_ising_grid.txt: w_R in {0, 0.1, ..., 0.5} x w_Y/w_B in {0.5, 0.6, ..., 1.0} (36 points), L 256, 8 seeds,
# 10 000 steps; stop when one species is left or the board settles. Frame maps for the phase census, activity every 10 steps.
BIN=target/release/lifecid
D=D:/TriLife/runs/yb_ising
mkdir -p $D
$BIN v5sweep --rule v7.4 --alphas 0.7 --tau-max 7000 --weights-file configs/yb_ising_grid.txt --l 256 --seeds 0..8 \
  --init-drop C --init-drop-even --snaps 30 --late-snaps 10 --bins 40 --est lz77 --no-shuffle --frame-maps --act-every 10 \
  --settle-window 100 --settle-frac 0.001 --stop-mono --out $D/search_a0.70_L256.jsonl 2>&1 | tail -1
