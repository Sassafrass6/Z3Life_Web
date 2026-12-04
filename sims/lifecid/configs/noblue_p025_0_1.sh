#!/bin/bash
# Special test (user, 2026-12-03): v7.4 (decay 0), alpha = 1, p = (0.25, 0, 1) -> w = (0.2, 0, 0.8), L 2048, 10000 steps, seeds 0 and 1.
# Start with NO B: the B cells of the usual density-0.4 grid are recoloured as A or C, picked by the weights (A 20%, C 80%) (--init-drop B).
# 30 log-spaced early frames plus 100 evenly spaced frames from step 100, every frame saved in full (.bin) with its phase block map.
BIN=target/release/lifecid
D=D:/TriLife/runs/special/noblue_p025_0_1
mkdir -p $D/frames
$BIN v5sweep --rule v7.4 --alphas 1 --snaps 30 --late-snaps 100 --late-from 0.01 --est lz77 --no-shuffle --bins 40 --frame-maps \
  --act-every 10 --save-all-frames --save-frames $D/frames --weights 0.2,0,0.8 --init-drop B --tau-max 10000 --l 2048 --seeds 0..2 --out $D/run.jsonl 2>&1 | tail -1
