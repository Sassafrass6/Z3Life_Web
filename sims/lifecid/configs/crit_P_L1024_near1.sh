#!/bin/bash
# Point P = (0.1277, 0.6842, 0.1881) (the criticality-search point, configs/crit_alpha_scan.sh): alpha 0.90-1.00 step 0.01
# at L = 1024 (user, 2026-12-05). Same settings as that scan (whose L 1024 stage never ran): v7.4 (decay 0), density 0.4
# even A/B/C start, 16 seeds, tau-max 20000, 60 log frames + 20 late frames with lz77 (+ shuffled null), halts:
# quiet (<= 0.1% of cells differ 100 steps apart) or one species left.
# Waits until no other lifecid process is running before it starts (user: don't start until the other job finishes).
BIN=target/release/lifecid
D=D:/TriLife/runs/crit
W="0.1277,0.6842,0.1881"
A=$(python -c "print(','.join(f'{0.90+0.01*i:.2f}' for i in range(11)))")
while tasklist 2>/dev/null | grep -qi lifecid; do sleep 30; done
echo "start $(date)"
$BIN v5sweep --rule v7.4 --alphas $A --snaps 60 --late-snaps 20 --bins 40 --est lz77 --settle-window 100 --settle-frac 0.001 \
  --stop-mono --weights $W --tau-max 20000 --l 1024 --seeds 0..16 --out $D/P_near1_L1024.jsonl 2>&1 | grep -v 'batch of'
echo "done $(date)"
