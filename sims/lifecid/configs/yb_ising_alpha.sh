#!/bin/bash
# Y/B Ising gas, step 2 (user, 2026-12-04): alpha sweep at the weakest-drift Y/B point of the alpha 0.70 search
# (configs/yb_ising_search.sh, analysis/yb_search.py): w = (0.236842, 0.263158, 0.5), i.e. w_Y/w_B = 0.9, w_R = 0.5.
# v7.4, decay 0, density 0.4, Y+B-only start (R cells split 50/50: --init-drop C --init-drop-even); L 1024, 8 seeds,
# 50 000 steps; alpha = 0.850 ... 1.000 step 0.025. Stops: one species left, or settled. Frames: 20 log-spaced plus a
# burst of 20 over the last ~100 steps (gas vs oscillators); frame maps, activity every 10 steps.
BIN=target/release/lifecid
W=0.236842,0.263158,0.5
D=D:/TriLife/runs/yb_ising/alpha
mkdir -p $D
for A in 0.850 0.875 0.900 0.925 0.950 0.975 1.0; do
  T=$(python -c "print(50000*$A)"); mkdir -p $D/frames_a$A
  $BIN v5sweep --rule v7.4 --alphas $A --tau-max $T --weights $W --l 1024 --seeds 0..8 --init-drop C --init-drop-even \
    --snaps 20 --late-snaps 20 --est-from 0.998 --bins 40 --est lz77 --no-shuffle --frame-maps --act-every 10 \
    --settle-window 100 --settle-frac 0.001 --stop-mono --save-all-frames --save-frames $D/frames_a$A --out $D/a$A.jsonl 2>&1 | tail -1
done
