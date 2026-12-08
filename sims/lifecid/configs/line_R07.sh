#!/bin/bash
# Search for a critical point on the line w = (w_Y, w_B, 0.7) from (0.25, 0.1, 0.7) to (0.1, 0.25, 0.7) at alpha 0.9
# (user, 2026-12-06). 31 points, step 0.005 in w_Y. p_R = 1, p_Y = w_Y/0.7 and p_B = w_B/0.7 trade between 0.36 and 0.14;
# no cannibalism (w_B <= 1/3). Vote tie lines at w_Y = 0.2, 0.15, 0.1.
# Quick look: L 512, 16 seeds, cap 20,000 steps (tau-max 18000 at alpha 0.9), stop when quiet or one species left,
# final boards to D:/TriLife/frames/line_R07. Rerun with L=256 / L=1024 for finite-size curves.
# usage: L=512 bash configs/line_R07.sh
BIN=target/release/lifecid
D=D:/TriLife/runs/line_R07
F=D:/TriLife/frames/line_R07
L=${L:-512}
mkdir -p $D $F
python -c "
for k in range(31):
    y = round(0.25 - 0.005 * k, 6); b = round(0.3 - y, 6)
    print(f'{y!r},{b!r},0.7')" > $D/pts.txt
echo "start L $L $(date)"
$BIN v5sweep --rule v7.4 --weights-file $D/pts.txt --alphas 0.9 --seeds 16 --l $L --tau-max 18000 --snaps 0 --late-snaps 0 \
  --bins 40 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --save-final --frame-maps \
  --save-frames $F/L$L --out $D/line_L$L.jsonl 2>&1 | grep -v 'batch of'
echo "done L $L $(date)"
