#!/bin/sh
# TriLife v7.3 with decay delta = 0: whole-triangle sweep (20 divisions, 231 points), 8 seeds, L = 256,
# alpha = 0.48 ... 0.66 by 0.02. Each alpha runs to a cap of 25000 steps (tau = 25000 alpha).
# Absorbed only when no cell differs between configurations 100 steps apart (--settle-frac 0), or no
# cell can change at all; a monoculture (one species, no products: plain Life from then on) also stops.
# Late density statistics over the last 10% of the run; estimator frames over the last 25%.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v73/sweep.jsonl}
SER=${SER:-D:/TriLife/runs/v73/sweep_series.bin}
mkdir -p runs/v73 "$(dirname "$SER")"
for a in 0.48 0.50 0.52 0.54 0.56 0.58 0.60 0.62 0.64 0.66; do
  tau=$(python -c "print(25000*$a - 1e-6)")
  $BIN v5sweep --rule v7.3 --triangle 20 --seeds 8 --l 256 --alphas $a --tau-max $tau --late-from 0.9 \
    --settle-window 100 --settle-frac 0 --stop-mono --out "$OUT" --series-out "$SER"
done
