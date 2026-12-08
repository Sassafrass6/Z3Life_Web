#!/bin/bash
# Fine alpha scan across the frozen window of the Y+B-gas band, w = (0.125, 0.175, 0.7) (configs/band_alpha.sh;
# user, 2026-12-06): alpha 0.910-0.960 step 0.005, L 512, 1024, 2048, 16 seeds, tau-max 20000, stop when quiet or
# one species left, final boards to D:/TriLife/frames/band_fine. Does the window close with L, and where do the
# survival curves of different L cross at each edge?
BIN=target/release/lifecid
D=D:/TriLife/runs/band_alpha
F=D:/TriLife/frames/band_fine
mkdir -p $D $F
A=$(python -c "print(','.join(f'{0.910+0.005*i:.3f}' for i in range(11)))")
echo "start $(date)"
for L in ${LS:-512 1024 2048}; do
  $BIN v5sweep --rule v7.4 --weights 0.125,0.175,0.7 --alphas $A --seeds 16 --l $L --tau-max 20000 --snaps 0 --late-snaps 0 \
    --bins 40 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --save-final --frame-maps \
    --save-frames $F/L$L --out $D/band_fine_L$L.jsonl 2>&1 | grep -v 'batch of'
  echo "L $L done $(date)"
done
echo "done $(date)"
