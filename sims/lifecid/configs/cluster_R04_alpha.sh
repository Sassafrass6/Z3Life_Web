#!/bin/bash
# Baseline alpha scan at the centre of the fully active cluster in the upper right of the alpha = 1 triangle
# (Figures/scripts/alpha1_triangle/alpha1_active.png; user, 2026-12-06): w = (0.5, 0.1, 0.4), the only grid point of
# that cluster whose six neighbours are also active in 8/8 seeds at alpha = 1 (v74 whole-triangle sweep, L 256).
# Same settings as configs/band_alpha.sh: alpha 0.90-1.00 step 0.01, L 512, 16 seeds, tau-max 20000, stop when quiet
# or one species left, final boards to D:/TriLife/frames/cluster_R04.
BIN=target/release/lifecid
D=D:/TriLife/runs/cluster_R04
F=D:/TriLife/frames/cluster_R04
mkdir -p $D $F
printf '0.5,0.1,0.4\n' > $D/pts.txt
A=$(python -c "print(','.join(f'{0.90+0.01*i:.2f}' for i in range(11)))")
echo "start $(date)"
for L in ${LS:-512}; do
  $BIN v5sweep --rule v7.4 --weights-file $D/pts.txt --alphas $A --seeds 16 --l $L --tau-max 20000 --snaps 0 --late-snaps 0 \
    --bins 40 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --save-final --frame-maps \
    --save-frames $F/L$L --out $D/alpha_L$L.jsonl 2>&1 | grep -v 'batch of'
  echo "L $L done $(date)"
done
echo "done $(date)"
