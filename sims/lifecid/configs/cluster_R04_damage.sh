#!/bin/bash
# Is the gas above the frozen window chaotic and the active phase below it not (note 04, conjecture N1)? (user, 2026-12-06)
# Damage spreading at w = (0.5, 0.1, 0.4) (centre of the upper-right active cluster at alpha = 1), v7.4, decay 0,
# alpha 0.90-1.00 step 0.01 plus 0.925, 0.935, L 1024, 16 seeds, burn-in 2,000 steps at the same alpha, one flipped
# cell, shared noise, 5,000 steps after, twins compared every 10 steps. Same settings as configs/damage_alpha.sh.
BIN=target/release/lifecid
D=D:/TriLife/runs/cluster_R04
A=$(python -c "print(','.join(sorted([f'{0.90+0.01*i:.3f}' for i in range(11)]+['0.925','0.935'])))")
echo "start $(date) alphas $A"
$BIN v5damage --rule v7.4 --weights 0.5,0.1,0.4 --alphas $A --seeds 0..16 --l ${L:-1024} --burn 2000 --steps 5000 \
  --every 10 --out $D/damage_L${L:-1024}.jsonl 2>&1 | grep -v "^$" | tail -20
echo "done $(date)"
