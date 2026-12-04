#!/bin/bash
# End 2 of the hidden-order line (p = 0.16, 0.18, 1 -> w = 0.119403, 0.134328, 0.746269): B nucleates, four-phase window, then
# the B/G/R cycle. One run, seed 0 (same grid as the page's shots), L 2048, alpha 0.70, to step 10000 (tau 7000): 30 log-spaced
# early frames plus 100 evenly spaced frames from step 100, every frame saved in full (.bin) with its phase block map.
# (first planned for end 1; the user switched to end 2)
BIN=target/release/lifecid
D=D:/TriLife/runs/hidden/end2_movie
mkdir -p $D/frames
$BIN v5sweep --rule v7.4 --alphas 0.7 --snaps 30 --late-snaps 100 --late-from 0.01 --est lz77 --no-shuffle --bins 40 --frame-maps \
  --save-all-frames --save-frames $D/frames --weights 0.119403,0.134328,0.746269 --tau-max 7000 --l 2048 --seeds 0..1 --out $D/run.jsonl 2>&1 | tail -1
