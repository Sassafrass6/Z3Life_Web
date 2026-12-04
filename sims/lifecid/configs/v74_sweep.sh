#!/bin/sh
# TriLife v7.4 (G is not a birth parent) with decay delta = 0: whole-triangle sweep (20 divisions, 231 points), 8 seeds, L = 256,
# alpha = 0.05 ... 1.00 by 0.05 (1.00 = synchronous). Each alpha runs to a cap of 25000 steps (tau = 25000 alpha).
# Absorbed only when no cell differs between configurations 100 steps apart (--settle-frac 0), or no
# cell can change at all; a monoculture (one species, no products: plain Life from then on) also stops.
# Late density statistics over the last 10% of the run; estimator frames over the last 25%.
set -e
BIN=${BIN:-./target-v74/release/lifecid.exe}
OUT=${OUT:-runs/v74/sweep.jsonl}
SER=${SER:-D:/TriLife/runs/v74/sweep_series.bin}
mkdir -p runs/v74 "$(dirname "$SER")"
for a in 0.05 0.10 0.15 0.20 0.25 0.30 0.35 0.40 0.45 0.50 0.55 0.60 0.65 0.70 0.75 0.80 0.85 0.90 0.95 1.00; do
  tau=$(python -c "print(25000*$a - 1e-6)")
  $BIN v5sweep --rule v7.4 --triangle 20 --seeds 8 --l 256 --alphas $a --tau-max $tau --late-from 0.9 \
    --settle-window 100 --settle-frac 0 --stop-mono --out "$OUT" --series-out "$SER"
done
