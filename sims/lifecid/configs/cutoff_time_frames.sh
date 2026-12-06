#!/bin/bash
# Does the correlation cutoff grow with time? (user, 2026-12-06). 25 frames log-spaced in tau from 1 to 20000,
# L 2048 and 4096, 2 seeds:
#   life: TriLife v7.4 with one species (B) only = plain Life, alpha 0.91 (near alpha_c, DP: cutoff should grow ~ t^0.57)
#   P:    w = (0.1277, 0.6842, 0.1881), alpha 1 (the G crystal: expected to grow, then arrest)
# Frames to D:/TriLife/frames/cutoff_time; analysis Figures/scripts/P_scale/cutoff_vs_time.py.
BIN=target/release/lifecid
D=D:/TriLife/runs/crit
F=D:/TriLife/frames/cutoff_time
mkdir -p $F
echo "start $(date)"
for L in 2048 4096; do
  $BIN v5sweep --rule v7.4 --snaps 25 --late-snaps 0 --bins 40 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 \
    --tau-max 20000 --seeds 0..2 --save-all-frames --save-frames $F --l $L \
    --alphas 0.91 --init-species B --weights 0.3333,0.3334,0.3333 --out $D/cutoff_time_life_L$L.jsonl 2>&1 | grep -v 'batch of'
  $BIN v5sweep --rule v7.4 --snaps 25 --late-snaps 0 --bins 40 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 \
    --tau-max 20000 --seeds 0..2 --save-all-frames --save-frames $F --l $L \
    --alphas 1.0 --stop-mono --weights 0.1277,0.6842,0.1881 --out $D/cutoff_time_P_L$L.jsonl 2>&1 | grep -v 'batch of'
  echo "L $L done $(date)"
done
echo "done $(date)"
