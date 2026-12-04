#!/bin/bash
# Gas or oscillators? Same runs as configs/crit_end2_sweep.sh (w = (0.1180, 0.1341, 0.7480), L 512, 32 seeds, cap 20000 steps,
# same halts) plus a burst of 20 full frames over the last ~100 steps of every run (--est-from 0.995, --late-snaps 20).
BIN=target/release/lifecid
W=0.1180,0.1341,0.7480
D=D:/TriLife/runs/crit/end2_burst
for A in 0.85 0.90 0.95 0.96 0.97 0.98 0.985 0.99 0.993 0.996 0.998 1.0; do
  T=$(python -c "print(20000*$A)"); mkdir -p $D/frames_a$A
  $BIN v5sweep --rule v7.4 --alphas $A --tau-max $T --weights $W --l 512 --seeds 0..32 --snaps 40 --late-snaps 20 --est-from 0.995 \
    --bins 40 --est lz77 --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --frame-maps --act-every 10 \
    --save-all-frames --save-frames $D/frames_a$A --out $D/a$A.jsonl 2>&1 | tail -1
done
