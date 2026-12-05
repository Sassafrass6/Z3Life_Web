#!/bin/bash
# Follow-on to configs/centre_size_L64_2048.sh (user, 2026-12-04): the same centre-point runs at L = 4096, 4 seeds.
# Waits for the L 64-2048 script to finish (its log ends with "centre size test done").
BIN=target/release/lifecid
W=0.333333,0.333333,0.333334
D=D:/TriLife/runs/crit/centre_size
until grep -q "centre size test done" D:/TriLife/runs/crit/centre_size.log 2>/dev/null; do sleep 60; done
L=4096; N=4
for A in 0.9 0.99 0.999 0.9999; do
  T=$(python -c "print(100000*$A)"); F=$D/frames_L${L}_a$A; mkdir -p $F
  $BIN v5sweep --rule v7.4 --alphas $A --tau-max $T --weights $W --l $L --seeds 0..$N --snaps 20 --late-snaps 20 --est-from 0.999 \
    --bins 40 --est lz77 --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --frame-maps --act-every 10 \
    --save-all-frames --save-frames $F --out $D/L${L}_a$A.jsonl 2>&1 | tail -1
  echo "L$L a$A done $(date +%H:%M)"
done
echo "centre L4096 done"
