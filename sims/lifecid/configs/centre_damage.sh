#!/bin/bash
# Damage twins at the centre w = (1/3, 1/3, 1/3) (user, 2026-12-07), to fill the damage panel of
# Figures/scripts/dense_points/dense_points_alpha.py. Same settings as configs/cluster_R04_damage.sh: v7.4, decay 0,
# alpha 0.80-1.00 step 0.01, L 1024, 16 seeds, burn-in 2,000 steps, one flipped cell, shared noise, 5,000 steps, every 10.
BIN=target/release/lifecid
D=D:/TriLife/runs/centre_damage
mkdir -p $D
A=$(python -c "print(','.join(f'{0.80+0.01*i:.2f}' for i in range(21)))")
echo "start $(date) alphas $A"
$BIN v5damage --rule v7.4 --weights 0.333333,0.333333,0.333334 --alphas $A --seeds 0..16 --l ${L:-1024} --burn 2000 \
  --steps 5000 --every 10 --out $D/damage_L${L:-1024}.jsonl 2>&1 | grep -v "^$" | tail -5
echo "done $(date)"
