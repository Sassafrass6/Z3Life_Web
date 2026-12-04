#!/bin/bash
# Test 2 at the end-2 point (user, 2026-12-03): w = (0.1180, 0.1341, 0.7480), v7.4 (decay 0), usual even A/B/C start (density 0.4),
# L 2048, 100,000 steps at every alpha, 8 seeds, alpha = 1.000, 0.999, 0.9975, 0.995, 0.9925, 0.990.
# Same halts as configs/crit_end2_sweep.sh (settle 100 / 0.001, stop on one species). Frames: 20 log-spaced plus a burst of 20
# over the last ~100 steps (--est-from 0.999) so gas and oscillators can be told apart (analysis/burst_motion.py).
BIN=target/release/lifecid
W=0.1180,0.1341,0.7480
D=D:/TriLife/runs/crit/end2_L2048
mkdir -p $D
for A in 1.0 0.999 0.9975 0.995 0.9925 0.990; do
  T=$(python -c "print(100000*$A)"); mkdir -p $D/frames_a$A
  $BIN v5sweep --rule v7.4 --alphas $A --tau-max $T --weights $W --l 2048 --seeds 0..8 --snaps 20 --late-snaps 20 --est-from 0.999 \
    --bins 40 --est lz77 --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --frame-maps --act-every 10 \
    --save-all-frames --save-frames $D/frames_a$A --out $D/a$A.jsonl 2>&1 | tail -1
done
