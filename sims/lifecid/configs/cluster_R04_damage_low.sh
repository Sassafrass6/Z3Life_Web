#!/bin/bash
# Where does the chaos at w = (0.5, 0.1, 0.4) end? (user, 2026-12-07) The gas there is chaotic down to alpha 0.90 with no
# frozen window at L >= 1024 (configs/cluster_R04_damage.sh, cluster_R04_fine.sh). Continue down: alpha 0.80-0.89 step 0.01,
# same settings: v7.4, decay 0, L 1024, 16 seeds, burn-in 2,000 steps, one flipped cell, shared noise, 5,000 steps, every 10.
BIN=target/release/lifecid
D=D:/TriLife/runs/cluster_R04
A=$(python -c "print(','.join(f'{0.80+0.01*i:.3f}' for i in range(10)))")
echo "start $(date) alphas $A"
$BIN v5damage --rule v7.4 --weights 0.5,0.1,0.4 --alphas $A --seeds 0..16 --l ${L:-1024} --burn 2000 --steps 5000 \
  --every 10 --out $D/damage_low_L${L:-1024}.jsonl 2>&1 | grep -v "^$" | tail -20
echo "done $(date)"
