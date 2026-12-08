#!/bin/bash
# Does the chaos switch off where the gas dies? (user, 2026-12-06) Damage spreading at the Y+B-gas band centre
# w = (0.125, 0.175, 0.7), v7.4, decay 0, alpha 0.935 ... 1.0 step 0.005, L 1024, 16 seeds, burn-in 2,000 steps,
# one flipped cell, shared noise, 5,000 steps after, twins compared every 10 steps. Compare the front speed v(alpha)
# with the gas survival of configs/band_fine.sh (upper edge near alpha 0.937).
BIN=target/release/lifecid
D=D:/TriLife/runs/damage
A=$(python -c "print(','.join(f'{0.935+0.005*i:.3f}' for i in range(14)))")
echo "start $(date) alphas $A"
$BIN v5damage --rule v7.4 --weights 0.125,0.175,0.7 --alphas $A --seeds 0..16 --l ${L:-1024} --burn 2000 --steps 5000 \
  --every 10 --out $D/alpha_band_L${L:-1024}.jsonl 2>&1 | grep -v "^$" | tail -20
echo "done $(date)"
