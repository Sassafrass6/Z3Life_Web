#!/bin/sh
# Symmetry lab: finite-size test of the core's active-window edges at the centre (prepared 2026-12-03, not yet run).
# The fine scan (L = 256, step 0.005) put the lower edge near alpha 0.867 (abrupt) and the upper near 0.925
# (smooth). Here: alpha 0.855 ... 0.875 and 0.905 ... 0.935 by 0.001 (52 values), L = 128, 256, 512,
# 64 seeds, cap 25000 steps, same stop rules as the fine scan; core, core + G not a parent, core + C pincer.
# Smallest L first, so partial results come early. A first-order edge should sharpen with L at a fixed alpha;
# a continuous one should drift with L as a power law; Griffiths behaviour shows as halting-time tails that
# widen with L in a window below the edge.
set -e
BIN=${BIN:-./target-v74/release/lifecid.exe}
AL=$(python -c "print(' '.join([f'{0.855+0.001*k:.3f}' for k in range(21)] + [f'{0.905+0.001*k:.3f}' for k in range(31)]))")
for L in 128 256 512; do
  for rule in core 011,000,000,000 111,001,000,000; do
    tag=$(echo $rule | tr ',' '_')
    for a in $AL; do
      tau=$(python -c "print(25000*$a - 1e-6)")
      $BIN v5sweep --rule lab:$rule --weights-file runs/lab/centre.txt --seeds 64 --l $L --alphas $a --tau-max $tau \
        --late-from 0.9 --settle-window 100 --settle-frac 0 --stop-mono --out runs/lab/size_L${L}_$tag.jsonl
    done
  done
done
echo "size test done"
