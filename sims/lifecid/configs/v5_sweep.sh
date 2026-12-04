#!/bin/sh
# TriLife v5 stage 1: whole-triangle alpha sweep (n = 20 triangle, 231 points), 8 seeds, L = 256,
# tau_max = 4000, default product settings, 40% live start split equally between A, B, C.
# Order gives a coarse overview first; resumable (finished replicas in the output are skipped).
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v5/sweep.jsonl}
SER=${SER:-D:/TriLife/runs/v5/sweep_series.bin}
mkdir -p runs/v5 "$(dirname "$SER")"
$BIN v5sweep --triangle 20 --seeds 8 --l 256 --tau-max 4000 \
  --alphas 0.65,0.9,1.0,0.5,0.3,0.8,0.95,0.75,0.85,0.7,0.6,0.55,0.45,0.4,0.35 \
  --out "$OUT" --series-out "$SER"
