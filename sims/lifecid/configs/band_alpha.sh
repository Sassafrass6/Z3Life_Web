#!/bin/bash
# Absorbing transition inside the two gas bands of the w_R = 0.7 line (configs/line_R07.sh; user, 2026-12-06):
#   Ygas  = (0.175, 0.125, 0.7): Y gas in a G+Y crystal at alpha 0.9 (band 0.15 < w_Y < 0.2)
#   YBgas = (0.125, 0.175, 0.7): Y+B gas in a B+Y crystal at alpha 0.9 (band 0.10 < w_Y < 0.15)
# alpha 0.90-1.00 step 0.01, L 256, 512, 1024, 16 seeds, tau-max 20000, stop when quiet or one species left,
# final boards to D:/TriLife/frames/band_alpha. Look for crossing of survival curves across L.
BIN=target/release/lifecid
D=D:/TriLife/runs/band_alpha
F=D:/TriLife/frames/band_alpha
mkdir -p $D $F
printf '0.175,0.125,0.7\n0.125,0.175,0.7\n' > $D/pts.txt
A=$(python -c "print(','.join(f'{0.90+0.01*i:.2f}' for i in range(11)))")
echo "start $(date)"
for L in ${LS:-256 512 1024}; do
  $BIN v5sweep --rule v7.4 --weights-file $D/pts.txt --alphas $A --seeds 16 --l $L --tau-max 20000 --snaps 0 --late-snaps 0 \
    --bins 40 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --save-final --frame-maps \
    --save-frames $F/L$L --out $D/band_L$L.jsonl 2>&1 | grep -v 'batch of'
  echo "L $L done $(date)"
done
echo "done $(date)"
