#!/bin/sh
# Symmetry lab, step 2: the active window of the symmetric core at the centre (alpha ~0.85-0.95 in the coarse scan).
# alpha 0.800 ... 1.000 by 0.005, 64 seeds, L = 256, cap 25000 steps; core, core + G not a parent, core + C pincer.
set -e
BIN=${BIN:-./target-v74c/release/lifecid.exe}
for rule in core 011,000,000,000 111,001,000,000; do
  tag=$(echo $rule | tr ',' '_')
  for a in $(python -c "print(' '.join(f'{0.8+0.005*k:.3f}' for k in range(41)))"); do
    tau=$(python -c "print(25000*$a - 1e-6)")
    $BIN v5sweep --rule lab:$rule --weights-file runs/lab/centre.txt --seeds 64 --l 256 --alphas $a --tau-max $tau \
      --late-from 0.9 --settle-window 100 --settle-frac 0 --stop-mono --out runs/lab/fine_$tag.jsonl
  done
done
echo "centre fine scan done"
