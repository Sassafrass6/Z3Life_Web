#!/bin/sh
# TriLife v5.1 (weighted births) stage 1, same protocol as v5: whole-triangle alpha sweep (n = 20 triangle, 231 points), 8 seeds, L = 256,
# tau_max = 4000, default product settings, 40% live start split equally between A, B, C.
# Order: 0.58, 0.59, 0.61, 0.62 first, then 0.7 to 1.0, then 0.3 to 0.65 (as requested); resumable (finished replicas in the output are skipped).
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v51/sweep.jsonl}
SER=${SER:-D:/TriLife/runs/v51/sweep_series.bin}
mkdir -p runs/v51 "$(dirname "$SER")"
$BIN v5sweep --triangle 20 --seeds 8 --l 256 --tau-max 4000 \
  --rule v5.1 --alphas 0.58,0.59,0.61,0.62,0.7,0.75,0.8,0.85,0.9,0.95,1.0,0.3,0.35,0.4,0.45,0.5,0.55,0.6,0.65 \
  --out "$OUT" --series-out "$SER"
