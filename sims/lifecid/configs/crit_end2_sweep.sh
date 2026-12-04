#!/bin/bash
# Alpha sweep at w = (0.1180, 0.1341, 0.7480) (user, 2026-12-03; = end 2 of the hidden-order line, cyclic B gas / G crystal / C gas
# at alpha 0.70). User expects the critical point very close to alpha = 1. v7.4, L 512, 32 seeds, cap 20000 steps at every alpha.
BIN=target/release/lifecid
W=0.1180,0.1341,0.7480
D=D:/TriLife/runs/crit/end2
mkdir -p $D
for A in 0.70 0.80 0.85 0.90 0.92 0.94 0.95 0.96 0.97 0.98 0.985 0.99 0.993 0.996 0.998 1.0; do
  T=$(python -c "print(20000*$A)"); mkdir -p $D/final_a$A
  $BIN v5sweep --rule v7.4 --alphas $A --tau-max $T --weights $W --l 512 --seeds 0..32 --snaps 40 --late-snaps 20 --bins 40 \
    --est lz77 --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --frame-maps --act-every 10 \
    --save-final --save-frames $D/final_a$A --out $D/a$A.jsonl 2>&1 | tail -1
done
