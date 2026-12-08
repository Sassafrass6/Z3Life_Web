#!/bin/bash
# Is the chaos/activity edge of the Y+B-gas band critical? (user, 2026-12-06) Cutoff of C(r) against time at
# w = (0.125, 0.175, 0.7), v7.4, alpha 0.945 and 0.95 (just above the edge alpha_c ~ 0.94, configs/damage_alpha.sh) and
# 1.0 (deep in the chaotic gas, for comparison). 25 frames log-spaced in tau from 1 to 20000; L 2048 (4 seeds) and
# L 4096 (2 seeds); stop when quiet. Frames to D:/TriLife/frames/cutoff_band, analysis as Figures/scripts/P_scale/cutoff_vs_time.py.
BIN=target/release/lifecid
D=D:/TriLife/runs/crit
F=D:/TriLife/frames/cutoff_band
mkdir -p $F
echo "start $(date)"
for LS in "2048 0..4" "4096 0..2"; do
  set -- $LS
  $BIN v5sweep --rule v7.4 --snaps 25 --late-snaps 0 --bins 40 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 \
    --tau-max 20000 --seeds $2 --save-all-frames --save-frames $F --l $1 --stop-mono \
    --alphas 0.945,0.95,1.0 --weights 0.125,0.175,0.7 --out $D/cutoff_band_L$1.jsonl 2>&1 | grep -v 'batch of'
  echo "L $1 done $(date)"
done
echo "done $(date)"
