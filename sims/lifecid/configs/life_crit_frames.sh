#!/bin/bash
# Positive control for the scale-invariance test (Figures/scripts/P_scale): plain alpha-asynchronous Life at its
# absorbing critical point alpha_c ~ 0.91 (directed percolation), plus 0.90 and 0.92 off-critical. TriLife v7.4 with
# one species (B) only: no attacks, so no products, so exactly Life. Density 0.4, tau-max 20000, 20 late frames +
# final saved to D:/TriLife/frames/life_crit_frames. No --stop-mono (one species from the start); stops when quiet.
# usage: ALPHAS=0.90,0.91,0.92 LS="1024 2048 4096" bash configs/life_crit_frames.sh   (user, 2026-12-06)
BIN=target/release/lifecid
D=D:/TriLife/runs/crit
F=D:/TriLife/frames/life_crit_frames
mkdir -p $F
echo "start $(date)"
for L in ${LS:-1024 2048 4096}; do
  $BIN v5sweep --rule v7.4 --alphas ${ALPHAS:-0.90,0.91,0.92} --init-species B --snaps 0 --late-snaps 20 --bins 40 \
    --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 --weights 0.3333,0.3334,0.3333 --tau-max 20000 \
    --l $L --seeds ${SEEDS:-0..2} --frame-maps --save-all-frames --save-frames $F --out $D/life_crit_frames_L$L.jsonl \
    2>&1 | grep -v 'batch of'
  echo "L $L done $(date)"
done
echo "done $(date)"
