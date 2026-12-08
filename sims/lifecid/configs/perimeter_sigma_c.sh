#!/bin/bash
# Search for the critical surface (note 04) around the triangle perimeter (user, 2026-12-07).
# v7.4, decay 0. Points: the 30 edge points of the 0.1 grid (one weight = 0, corners included).
# alpha 1.00 -> 0.70 step 0.05 (7 values). Coarse first pass; fill in later. Two parts per point and alpha:
#  1. activity: v5sweep, L 1024, 8 seeds, tau-max 20000, stop when quiet (<= 0.1% of cells differ 100 steps apart) or one
#     species left; final boards saved (one byte per cell) -> where the board freezes or stays active.
#  2. damage twins: v5damage, L 1024, seeds 0..8, burn-in 2,000 steps, one flipped cell, shared noise, 5,000 steps,
#     compared every 10 steps -> where the gas is chaotic.
# Phase per (w, alpha): C = active + damage spreads, F = frozen, N = active + damage heals.
# L 1024 because L 512 can turn an activity dip into a fake frozen window (cluster_R04 at alpha 0.93).
BIN=target/release/lifecid
D=D:/TriLife/runs/perimeter_sigma_c
F=D:/TriLife/frames/perimeter_sigma_c
mkdir -p $D $F
python - $D <<'PY'
import sys
pts = []
for i in range(11):
    for j in range(11 - i):
        k = 10 - i - j
        if 0 in (i, j, k):
            pts.append((i / 10, j / 10, k / 10))
with open(f"{sys.argv[1]}/pts.txt", "w") as f:
    f.write("".join(f"{a:.2f},{b:.2f},{c:.2f}\n" for a, b, c in pts))
print(len(pts), "points")
PY
A=$(python -c "print(','.join(f'{1.0-0.05*i:.2f}' for i in range(7)))")
echo "start $(date) alphas $A"
$BIN v5sweep --rule v7.4 --weights-file $D/pts.txt --alphas $A --seeds 8 --l 1024 --tau-max 20000 --snaps 0 --late-snaps 0 \
  --bins 40 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --save-final \
  --save-frames $F --out $D/activity_L1024.jsonl 2>&1 | grep -v 'batch of' | tail -5
echo "activity done $(date)"
W=$(paste -sd';' $D/pts.txt)
$BIN v5damage --rule v7.4 --weights "$W" --alphas $A --seeds 0..8 --l 1024 --burn 2000 --steps 5000 --every 10 \
  --out $D/damage_L1024.jsonl 2>&1 | grep -v "^$" | tail -5
echo "done $(date)"
