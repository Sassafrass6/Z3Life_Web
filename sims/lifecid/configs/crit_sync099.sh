#!/bin/bash
# Synchronous criticality tests 1-3 (user-confirmed 2026-12-03): v7.4, alpha = 0.99 (tau-max 49500 = 50000 steps), density 0.4, cap 50000 steps.
# Point P = (0.1277,0.6842,0.1881); nearby NA (toward A) and NC (toward C), 0.02 moved from w_B;
# Conway control = the same run with a C-only start (one species alone is exactly Life B3/S23 at alpha 1, checked).
# Exact-period stop: state equal to the state 60 steps earlier (periods 1-6, 10, 12, 15, 20, 30, 60).
BIN=target/release/lifecid
D=D:/TriLife/runs/crit/sync099
mkdir -p $D
C="--rule v7.4 --alphas 0.99 --snaps 40 --late-snaps 0 --bins 60 --est lz77 --settle-window 60 --settle-frac 0 --frame-maps --act-every 10 --save-final --tau-max 49500"
for spec in 128:64 256:64 512:32 1024:16 2048:8; do
  L=${spec%:*}; N=${spec#*:}
  for cfg in "P:0.1277,0.6842,0.1881:" "NA:0.1477,0.6642,0.1881:" "NC:0.1277,0.6642,0.2081:" "life:0.1277,0.6842,0.1881:--init-species C"; do
    IFS=: read name w extra <<< "$cfg"
    mkdir -p $D/final_${name}_L$L
    $BIN v5sweep $C $extra --weights $w --l $L --seeds 0..$N --save-frames $D/final_${name}_L$L --out $D/${name}_L$L.jsonl 2>&1 | tail -1
  done
done
