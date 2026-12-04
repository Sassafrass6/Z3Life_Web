#!/bin/sh
# Dense alpha windows on the v7.4 whole triangle (user, 2026-12-03): gas death 0.900-0.920 and re-entry 0.940-0.960, step 0.002,
# interleaved so a stopped run covers both windows evenly. Settings identical to configs/v74_sweep.sh (231 points, 8 seeds,
# L 256, cap 25000 steps, tau = 25000 alpha; current build reproduces that sweep exactly).
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v74/sweep_dense_crit.jsonl}
SER=${SER:-D:/TriLife/runs/v74/sweep_dense_crit_series.bin}
for i in 0 1 2 3 4 5 6 7 8 9 10; do
  for base in 0.900 0.940; do
    a=$(python -c "print(f'{$base+0.002*$i:.3f}')")
    tau=$(python -c "print(25000*$a - 1e-6)")
    $BIN v5sweep --rule v7.4 --triangle 20 --seeds 8 --l 256 --alphas $a --tau-max $tau --late-from 0.9 \
      --settle-window 100 --settle-frac 0 --stop-mono --out "$OUT" --series-out "$SER" 2>&1 | tail -1
  done
done
