#!/bin/bash
# Steps 1 and 2 of configs/damage_edge.sh again at alpha = 1 (user, 2026-12-05): the spot w = (0.5, 0.1, 0.4) at
# L 256 and 512 (64 seeds, every 2 steps, 3,000 steps), and the weight line w_Y = 0.5, w_B = 0 ... 0.30 (21 points,
# 64 seeds, L 256, 20,000 steps). Burn-in 2,000 steps, one flipped cell, shared noise.
BIN=target/release/lifecid
D=D:/TriLife/runs/damage
SPOT=0.5,0.1,0.4
for L in 256 512; do
  $BIN v5damage --rule v7.4 --weights $SPOT --alphas 1 --seeds 0..64 --l $L --burn 2000 --steps 3000 --every 2 \
    --out $D/spot_L${L}_a1.jsonl 2>&1 | tail -1
done
echo "confirm a1 done $(date +%H:%M)"
LINE=$(python -c "print(';'.join(f'0.5,{b:.3f},{0.5-b:.3f}' for b in [0.015*i for i in range(21)]))")
$BIN v5damage --rule v7.4 --weights "$LINE" --alphas 1 --seeds 0..64 --l 256 --burn 2000 --steps 20000 --every 20 \
  --out $D/line_wY05_a1.jsonl 2>&1 | tail -1
echo "damage edge a1 done $(date +%H:%M)"
