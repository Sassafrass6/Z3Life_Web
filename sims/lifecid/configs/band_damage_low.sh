#!/bin/bash
# N1 test at the Y+B band (user, 2026-12-07): is the active phase BELOW the frozen window (alpha < 0.925) chaotic?
# Damage twins at w = (0.125, 0.175, 0.7), v7.4, decay 0, alpha 0.86-0.92 step 0.01, L 1024, 16 seeds, burn-in 2,000
# steps, one flipped cell, shared noise, 5,000 steps, every 10 (same as configs/damage_alpha.sh, cluster_R04_damage.sh).
BIN=target/release/lifecid
D=D:/TriLife/runs/damage
A=$(python -c "print(','.join(f'{0.86+0.01*i:.2f}' for i in range(7)))")
echo "start $(date) alphas $A"
$BIN v5damage --rule v7.4 --weights 0.125,0.175,0.7 --alphas $A --seeds 0..16 --l 1024 --burn 2000 --steps 5000 \
  --every 10 --out $D/band_low_L1024.jsonl 2>&1 | grep -v "^$" | tail -5
echo "done $(date)"
