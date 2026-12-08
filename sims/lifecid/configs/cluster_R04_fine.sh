#!/bin/bash
# Is the frozen window at w = (0.5, 0.1, 0.4) real at large size? (user, 2026-12-06) Fine alpha scan 0.910-0.950 step
# 0.005, L 1024 and 2048, 16 seeds, otherwise as configs/cluster_R04_alpha.sh (tau-max 20000, stop when quiet or one
# species left, final boards to D:/TriLife/frames/cluster_R04).
BIN=target/release/lifecid
D=D:/TriLife/runs/cluster_R04
F=D:/TriLife/frames/cluster_R04
mkdir -p $D $F
printf '0.5,0.1,0.4\n' > $D/pts.txt
A=$(python -c "print(','.join(f'{0.910+0.005*i:.3f}' for i in range(9)))")
echo "start $(date)"
for L in ${LS:-1024 2048}; do
  $BIN v5sweep --rule v7.4 --weights-file $D/pts.txt --alphas $A --seeds 16 --l $L --tau-max 20000 --snaps 0 --late-snaps 0 \
    --bins 40 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --save-final --frame-maps \
    --save-frames $F/fine_L$L --out $D/fine_L$L.jsonl 2>&1 | grep -v 'batch of'
  echo "L $L done $(date)"
done
echo "done $(date)"
