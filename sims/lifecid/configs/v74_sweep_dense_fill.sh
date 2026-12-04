#!/bin/sh
# Fill the gap of the dense whole-triangle windows (user, 2026-12-04): alpha = 0.924, 0.928, 0.932, 0.936 (evenly inside
# 0.920-0.940, whose endpoints exist) and 0.980. Settings identical to configs/v74_sweep_dense_crit.sh (231 points, 8 seeds,
# L 256, cap 25000 steps, tau = 25000 alpha); appends to the same jsonl so analysis/densecrit_map.py picks it up.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v74/sweep_dense_crit.jsonl}
SER=${SER:-D:/TriLife/runs/v74/sweep_dense_fill_series.bin}
for a in 0.924 0.928 0.932 0.936 0.980; do
  tau=$(python -c "print(25000*$a - 1e-6)")
  $BIN v5sweep --rule v7.4 --triangle 20 --seeds 8 --l 256 --alphas $a --tau-max $tau --late-from 0.9 \
    --settle-window 100 --settle-frac 0 --stop-mono --out "$OUT" --series-out "$SER" 2>&1 | tail -1
done
