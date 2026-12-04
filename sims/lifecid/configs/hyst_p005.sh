#!/bin/bash
# Hysteresis protocol across the A/B composition transition near alpha 0.87 at p = (0.05, 0.05, 1) (user, 2026-12-03).
# Each run is prepared for 10000 steps at alpha 0.84 (below) or 0.90 (above), then switched (--switch-alpha) to a target
# alpha 0.840..0.900 step 0.005 and run 30000 more steps (40000 in all). Same seeds from both sides. L 256 and 512, 32 seeds.
BIN=target/release/lifecid
W=0.045455,0.045455,0.909091
D=D:/TriLife/runs/crit/hyst
mkdir -p $D
for L in 256 512; do
  for P in 0.84 0.90; do
    for i in $(seq 0 12); do
      A=$(python -c "print(f'{0.84+0.005*$i:.3f}')")
      TM=$(python -c "print(40000*$P)"); TS=$(python -c "print(10000*$P)")
      $BIN v5sweep --rule v7.4 --alphas $P --switch-alpha $A --switch-tau $TS --tau-max $TM --weights $W --l $L --seeds 0..32 \
        --snaps 30 --late-snaps 30 --est-from 0.2 --bins 40 --est lz77 --no-shuffle --settle-window 100 --settle-frac 0.001 \
        --stop-mono --frame-maps --act-every 10 --out $D/L${L}_from${P}_to$A.jsonl 2>&1 | tail -1
    done
  done
done
