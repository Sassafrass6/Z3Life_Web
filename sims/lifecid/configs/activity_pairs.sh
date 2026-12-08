#!/bin/bash
# Activity maps at the Y+B-gas band edge (user, 2026-12-06): w = (0.125, 0.175, 0.7), v7.4, alpha 0.94, 0.9425, 0.945,
# L 4096, 8 seeds, 25 frames log-spaced in tau to 20000, each with a partner frame 2 steps later (--pair-gap 2);
# cells that differ between the pair = active cells. Stop when quiet or one species left. ~20 GB of frames.
BIN=target/release/lifecid
D=D:/TriLife/runs/crit
F=D:/TriLife/frames/activity_pairs
mkdir -p $F
echo "start $(date)"
$BIN v5sweep --rule v7.4 --snaps 25 --late-snaps 0 --bins 40 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 \
  --tau-max 20000 --seeds 0..8 --save-all-frames --save-frames $F --l 4096 --stop-mono --pair-gap 2 \
  --alphas 0.94,0.9425,0.945 --weights 0.125,0.175,0.7 --out $D/activity_pairs_L4096.jsonl 2>&1 | grep -v 'batch of'
echo "done $(date)"
