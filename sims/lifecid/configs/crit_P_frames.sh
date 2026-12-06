#!/bin/bash
# Point P = (0.1277, 0.6842, 0.1881): save boards for a scale-invariance test (spatial correlations, structure factor,
# cluster sizes of changing cells, collapse across L). Same rule and stopping as configs/crit_P_L1024_near1.sh
# (v7.4, decay 0, density 0.4 even start, tau-max 20000, stop when quiet or one species left), plus 20 evenly spaced
# late frames over the second half and the final board, all saved to D:/TriLife/frames/crit_P_frames.
# usage: ALPHA=0.7 LS="1024 2048 4096" SEEDS=0..2 bash configs/crit_P_frames.sh   (user, 2026-12-06: alpha 0.7 first)
BIN=target/release/lifecid
D=D:/TriLife/runs/crit
F=D:/TriLife/frames/crit_P_frames
W="0.1277,0.6842,0.1881"
ALPHA=${ALPHA:-0.7}
mkdir -p $F
echo "start $(date)"
for L in ${LS:-1024 2048 4096}; do
  $BIN v5sweep --rule v7.4 --alphas $ALPHA --snaps 0 --late-snaps 20 --bins 40 --est '' --no-shuffle \
    --settle-window 100 --settle-frac 0.001 --stop-mono --weights $W --tau-max 20000 --l $L --seeds ${SEEDS:-0..2} \
    --frame-maps --save-all-frames --save-frames $F --out $D/P_frames_a${ALPHA}_L$L.jsonl 2>&1 | grep -v 'batch of'
  echo "L $L done $(date)"
done
echo "done $(date)"
