#!/bin/sh
# Fill-in for the v7.4 whole-triangle sweep (configs/v74_sweep.sh, identical settings; current build reproduces it exactly):
# alpha 0.88 0.92 0.94 0.96 0.97 0.98 0.99, 231 points, 8 seeds, L 256, cap 25000 steps (tau = 25000 alpha).
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v74/sweep_high.jsonl}
SER=${SER:-D:/TriLife/runs/v74/sweep_high_series.bin}
for a in 0.88 0.92 0.94 0.96 0.97 0.98 0.99; do
  tau=$(python -c "print(25000*$a - 1e-6)")
  $BIN v5sweep --rule v7.4 --triangle 20 --seeds 8 --l 256 --alphas $a --tau-max $tau --late-from 0.9 \
    --settle-window 100 --settle-frac 0 --stop-mono --out "$OUT" --series-out "$SER" 2>&1 | tail -1
done
