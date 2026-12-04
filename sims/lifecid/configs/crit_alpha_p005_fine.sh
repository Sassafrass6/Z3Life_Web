#!/bin/bash
# Where does criticality first appear going up in alpha? User's point p = (0.05, 0.05, 1.0) -> w = (0.045455, 0.045455, 0.909091).
# v7.4, decay 0, L 512, FINE: alpha 0.880..0.940 step 0.005, 64 seeds, cap 5000 steps at every alpha (tau-max = 5000 alpha).
# Halts: frozen, quiet (<= 0.1% of cells differ 100 steps apart), single species (no products). Activity every 10 steps.
BIN=target/release/lifecid
D=D:/TriLife/runs/crit/p005fine
mkdir -p $D
for i in $(seq 0 12); do
  A=$(python -c "print(f'{0.88+0.005*$i:.3f}')"); T=$(python -c "print(5000*$A)")
  mkdir -p $D/final_a$A
  $BIN v5sweep --rule v7.4 --alphas $A --tau-max $T --weights 0.045455,0.045455,0.909091 --l 512 --seeds 0..64 \
    --snaps 40 --late-snaps 10 --bins 40 --est lz77 --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono \
    --frame-maps --act-every 10 --save-final --save-frames $D/final_a$A --out $D/a$A.jsonl 2>&1 | tail -1
done
