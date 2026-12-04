#!/bin/sh
# TriLife v5.2 (v5.1 + plain pincer, no FRESH_C): whole-triangle sweep (20 divisions, 231 points), 8 seeds,
# L = 256, alpha = 0.52 ... 0.62. Each alpha runs to a cap of 50000 steps (tau = 50000 alpha).
# A run is called absorbed only when no cell differs between configurations 100 steps apart
# (--settle-frac 0), or when no cell can change at all; otherwise it runs to the cap.
# Late density statistics over the last 10% of the run; estimator frames over the last 25%.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v52/sweep.jsonl}
SER=${SER:-D:/TriLife/runs/v52/sweep_series.bin}
mkdir -p runs/v52 "$(dirname "$SER")"
for a in 0.52 0.54 0.56 0.58 0.60 0.62; do
  tau=$(python -c "print(50000*$a - 1e-6)")
  $BIN v5sweep --rule v5.2 --triangle 20 --seeds 8 --l 256 --alphas $a --tau-max $tau --late-from 0.9 \
    --settle-window 100 --settle-frac 0 --out "$OUT" --series-out "$SER"
done
