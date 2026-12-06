#!/bin/bash
# Point P = (0.1277, 0.6842, 0.1881) near alpha = 1 at L = 4096 (user, 2026-12-05): alpha 0.98, 0.99, 0.999, 0.9999, 0.99999, 1.
# Same settings as configs/crit_P_L2048_near1.sh except 8 seeds: v7.4 (decay 0), density 0.4 even A/B/C start, tau-max 20000,
# 60 log frames + 20 late frames with lz77 (+ shuffled null), halts: quiet (<= 0.1% of cells differ 100 steps apart) or one
# species left. Waits until no other lifecid process is running.
BIN=target/release/lifecid
D=D:/TriLife/runs/crit
while tasklist 2>/dev/null | grep -qi lifecid; do sleep 30; done
echo "start $(date)"
$BIN v5sweep --rule v7.4 --alphas ${ALPHAS:-0.98,0.99,0.999,0.9999,0.99999,1.0} --snaps 60 --late-snaps 20 --bins 40 --est lz77 \
  --settle-window 100 --settle-frac 0.001 --stop-mono --weights 0.1277,0.6842,0.1881 --tau-max 20000 --l 4096 --seeds 0..8 \
  --out $D/P_near1_L4096.jsonl 2>&1 | grep -v 'batch of'
echo "done $(date)"
