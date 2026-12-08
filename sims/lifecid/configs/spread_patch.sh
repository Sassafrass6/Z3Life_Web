#!/bin/bash
# Spreading from one patch at the Y+B-gas band edge (user, 2026-12-06): w = (0.125, 0.175, 0.7), v7.4, alpha 0.94,
# 0.9425, 0.945, L 2048, 32 seeds, tau-max 10000. Start: the frozen final board of band_fine L2048 alpha 0.94 seed 0
# (sea_a0.940_s0_L2048.bin; it still flickers, ~0.05% of cells per step) with a disc of fresh random soup (radius 64)
# at the centre. Control: the same board without the disc, same seeds = same noise; the patch's influence = cells where
# patch and control differ. 14 log-spaced frames, each with a partner 2 steps later. DP spreading at the critical point:
# survival ~ t^-0.451, active cells ~ t^0.230, R^2 ~ t^1.133; a moving front: R ~ t.
BIN=target/release/lifecid
D=D:/TriLife/runs/spread
F=D:/TriLife/frames/spread_patch
SEA=$D/sea_a0.940_s0_L2048.bin
mkdir -p $F/patch $F/control
C=(--rule v7.4 --snaps 14 --late-snaps 0 --bins 20 --est '' --no-shuffle --settle-window 100 --settle-frac 0 --tau-max 10000
   --seeds 0..32 --save-all-frames --l 2048 --pair-gap 2 --act-every 10 --init-board $SEA --alphas 0.94,0.9425,0.945
   --weights 0.125,0.175,0.7)
echo "start $(date)"
$BIN v5sweep "${C[@]}" --init-disc 64 --save-frames $F/patch --out $D/patch_L2048.jsonl 2>&1 | grep -v 'batch of'
echo "patch done $(date)"
$BIN v5sweep "${C[@]}" --save-frames $F/control --out $D/control_L2048.jsonl 2>&1 | grep -v 'batch of'
echo "done $(date)"
