#!/bin/bash
# Size test at the centre point w = (1/3, 1/3, 1/3) near alpha = 1 (user, 2026-12-04). v7.4, decay 0,
# alpha 0.9, 0.99, 0.999, 0.9999; L = 64, 128, 256, 512, 1024, 2048, smallest L first (all alphas per L).
# End-2 style: 100,000 steps, settle 100 / 0.001, stop on one species, 20 log-spaced frames plus a 20-frame
# burst over the last ~100 steps (--est-from 0.999). Seeds: 64 at L <= 256, 32 at 512, 16 at 1024, 8 at 2048.
BIN=target/release/lifecid
W=0.333333,0.333333,0.333334
D=D:/TriLife/runs/crit/centre_size
mkdir -p $D
for spec in 64:64 128:64 256:64 512:32 1024:16 2048:8; do
  L=${spec%:*}; N=${spec#*:}
  for A in 0.9 0.99 0.999 0.9999; do
    T=$(python -c "print(100000*$A)"); F=$D/frames_L${L}_a$A; mkdir -p $F
    $BIN v5sweep --rule v7.4 --alphas $A --tau-max $T --weights $W --l $L --seeds 0..$N --snaps 20 --late-snaps 20 --est-from 0.999 \
      --bins 40 --est lz77 --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --frame-maps --act-every 10 \
      --save-all-frames --save-frames $F --out $D/L${L}_a$A.jsonl 2>&1 | tail -1
    echo "L$L a$A done $(date +%H:%M)"
  done
done
echo "centre size test done"
