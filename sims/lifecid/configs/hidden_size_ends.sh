#!/bin/bash
# Size effects at the two ends of the hidden-order line (user's probabilities p = (0.25,0.05,1) and (0.16,0.18,1),
# i.e. w = p / sum p). v7.4, alpha 0.70, decay 0, cap 20000 steps, phase block maps on every classified frame.
BIN=target/release/lifecid
D=D:/TriLife/runs/hidden
W="0.192308,0.038462,0.769231;0.119403,0.134328,0.746269"
C="--rule v7.4 --alphas 0.7 --snaps 40 --late-snaps 10 --bins 40 --est lz77 --settle-window 100 --settle-frac 0.001 --stop-mono --frame-maps --weights $W --tau-max 14000"
for spec in 128:32 256:32 512:32 1024:16 2048:8; do
  L=${spec%:*}; N=${spec#*:}
  $BIN v5sweep $C --l $L --seeds 0..$N --out $D/ends_L$L.jsonl 2>&1 | tail -1
done
