#!/bin/bash
# Damage spreading at the chaotic spot w = (0.5, 0.1, 0.4) and its edge (user, 2026-12-05). v7.4, decay 0, alpha 0.99
# unless scanned; burn-in 2,000 steps, one flipped cell, shared noise (lifecid v5damage).
#  1. confirm: the spot at L 256 and 512, 64 seeds, twins compared every 2 steps, 3,000 steps
#  2a. weight line at w_Y = 0.5: w_B = 0 ... 0.30 (21 points, step 0.015), 64 seeds, L 256, 20,000 steps
#  2b. alpha scan at the spot: 0.90 ... 1.00 step 0.01, 64 seeds, L 256, 20,000 steps
BIN=target/release/lifecid
D=D:/TriLife/runs/damage
mkdir -p $D
SPOT=0.5,0.1,0.4
for L in 256 512; do
  $BIN v5damage --rule v7.4 --weights $SPOT --alphas 0.99 --seeds 0..64 --l $L --burn 2000 --steps 3000 --every 2 \
    --out $D/spot_L$L.jsonl 2>&1 | tail -1
done
echo "confirm done $(date +%H:%M)"
LINE=$(python -c "print(';'.join(f'0.5,{b:.3f},{0.5-b:.3f}' for b in [0.015*i for i in range(21)]))")
$BIN v5damage --rule v7.4 --weights "$LINE" --alphas 0.99 --seeds 0..64 --l 256 --burn 2000 --steps 20000 --every 20 \
  --out $D/line_wY05.jsonl 2>&1 | tail -1
echo "line done $(date +%H:%M)"
$BIN v5damage --rule v7.4 --weights $SPOT --alphas 0.90,0.91,0.92,0.93,0.94,0.95,0.96,0.97,0.98,0.99,1.0 --seeds 0..64 --l 256 \
  --burn 2000 --steps 20000 --every 20 --out $D/alpha_spot.jsonl 2>&1 | tail -3
echo "damage edge done $(date +%H:%M)"
