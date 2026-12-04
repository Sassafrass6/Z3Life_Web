#!/bin/sh
# Symmetry lab, step 1: the centre w = (1/3, 1/3, 1/3), the only point the rotation leaves fixed, where the symmetric
# core keeps its full Z3 symmetry. alpha 0.05 ... 1.00 by 0.05, 64 seeds, L = 256, cap 25000 steps, decay 0.
# Rules: the symmetric core, and the core plus each break that is active at the centre (liquid and cannibalism need
# some w > 1/3 and are exactly off here): G not a parent, C pincer, and both (= v7.4 at the centre).
set -e
BIN=${BIN:-./target-v74c/release/lifecid.exe}
for rule in core 011,000,000,000 111,001,000,000 v7.4; do
  tag=$(echo $rule | tr ',' '_')
  for a in 0.05 0.10 0.15 0.20 0.25 0.30 0.35 0.40 0.45 0.50 0.55 0.60 0.65 0.70 0.75 0.80 0.85 0.90 0.95 1.00; do
    tau=$(python -c "print(25000*$a - 1e-6)")
    $BIN v5sweep --rule lab:$rule --weights-file runs/lab/centre.txt --seeds 64 --l 256 --alphas $a --tau-max $tau \
      --late-from 0.9 --settle-window 100 --settle-frac 0 --stop-mono --out runs/lab/centre_$tag.jsonl
  done
done
echo "centre scan done"
