#!/usr/bin/env bash
# RPS2 near the B corner on the A-B edge (w_C = 0): does adding A (w_A > 0) re-activate the frozen
# pure-B Life above alpha_c(Life) = 0.911, and how does the threshold w_A,c(alpha) leave the Life critical point?
# First pass: w_A = 0.00-0.30 step 0.01 x alpha = 0.88-1.00 step 0.005, L = 256, 512, 4 seeds, tau = 2e4.
# Start: 60 % live, split between A and B in proportion to the birth weights (so w_A = 0 is exactly Life).
# Run from sims/lifecid: bash configs/rps2_ab_corner.sh   (~15 min)
set -euo pipefail
X=./target/release/lifecid
OUT=runs/ab_corner/firstpass.jsonl
mkdir -p runs/ab_corner
for i in $(seq 0 30); do
  WA=$(python -c "print(f'{$i/100:.2f}')"); WB=$(python -c "print(f'{1-$i/100:.2f}')")
  IA=$(python -c "print(f'{0.6*$i/100:.4f}')"); IB=$(python -c "print(f'{0.6*(1-$i/100):.4f}')")
  $X sweep --rules RPS2 --weights "$WA,$WB,0" --init "0.4,$IA,$IB,0" --alphas 0.88:1.00:0.005 \
    --sizes 256,512 --seeds 4 --tau-max 20000 --bins 50 --snaps 0 --out $OUT 2>&1 | grep "replicas in"
done
