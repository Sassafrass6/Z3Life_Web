#!/bin/bash
# (1) G hotspot lifetimes at p = (0.05, 0.05, 1): alpha 0.925 and 0.935, L 1024, 32 seeds, 40000 steps, a full frame + phase map
#     every 1000 steps (est-from 0, 41 late snaps). (2) Plain asynchronous Life alpha_c: A-only start (no one-species stop),
#     alpha 0.908..0.913 step 0.001, L 512 (32 seeds) and L 1024 (16 seeds), 40000 steps.
BIN=target/release/lifecid
W=0.045455,0.045455,0.909091
D=D:/TriLife/runs/crit/hotspots
for A in 0.925 0.935; do
  T=$(python -c "print(40000*$A)"); mkdir -p $D/frames_a$A
  $BIN v5sweep --rule v7.4 --alphas $A --tau-max $T --weights $W --l 1024 --seeds 0..32 --snaps 0 --late-snaps 41 --est-from 0 \
    --bins 40 --est lz77 --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --frame-maps --act-every 10 \
    --save-all-frames --save-frames $D/frames_a$A --out $D/a$A.jsonl 2>&1 | tail -1
done
D=D:/TriLife/runs/crit/lifeA_fine
mkdir -p $D
for L in 512 1024; do
  N=$([ $L = 512 ] && echo 32 || echo 16)
  for i in $(seq 0 5); do
    A=$(python -c "print(f'{0.908+0.001*$i:.3f}')"); T=$(python -c "print(40000*$A)")
    $BIN v5sweep --rule v7.4 --alphas $A --tau-max $T --weights $W --l $L --seeds 0..$N --init-species A --snaps 40 --late-snaps 10 \
      --bins 40 --est lz77 --no-shuffle --settle-window 100 --settle-frac 0.001 --frame-maps --act-every 10 \
      --out $D/L${L}_a$A.jsonl 2>&1 | tail -1
  done
done
