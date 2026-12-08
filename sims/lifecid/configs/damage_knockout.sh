#!/bin/bash
# What turns on the chaos (user, 2026-12-06): damage spreading at the Y+B-gas band centre w = (0.125, 0.175, 0.7),
# alpha = 1, L 1024, 16 seeds, burn-in 2,000, 5,000 steps after one flipped cell, shared noise, with one ingredient removed:
#   p111   attack rolls removed: every attack succeeds (--attack-p 1,1,1); at alpha 1 only the conversion coin is random
#   nocan  cannibalism off (lab:011,001,010,000)
#   p000   attacks off (--attack-p 0,0,0)
#   p111 at alpha 0.95 and 0.97: clock noise back, attack rolls still removed
#   life   plain Life (one species) at alpha 1: fully deterministic reference
# Baseline v7.4 at the same point: D:/TriLife/runs/damage/band_L1024.jsonl (configs/damage_band.sh).
BIN=target/release/lifecid
D=D:/TriLife/runs/damage/knockout
mkdir -p $D
W=0.125,0.175,0.7
C=(--weights $W --seeds 0..16 --l 1024 --burn 2000 --steps 5000 --every 10)
echo "start $(date)"
$BIN v5damage --rule v7.4 --alphas 1.0 --attack-p 1,1,1 "${C[@]}" --out $D/p111.jsonl 2>&1 | tail -1
$BIN v5damage --rule lab:011,001,010,000 --alphas 1.0 "${C[@]}" --out $D/nocan.jsonl 2>&1 | tail -1
$BIN v5damage --rule v7.4 --alphas 1.0 --attack-p 0,0,0 "${C[@]}" --out $D/p000.jsonl 2>&1 | tail -1
$BIN v5damage --rule v7.4 --alphas 0.95,0.97 --attack-p 1,1,1 "${C[@]}" --out $D/p111_alpha.jsonl 2>&1 | tail -1
$BIN v5damage --rule v7.4 --alphas 1.0 --init-species A "${C[@]}" --out $D/life.jsonl 2>&1 | tail -1
echo "done $(date)"
# fully deterministic (user, 2026-12-06): alpha 1, every attack succeeds, every random pick takes the first option
# (--det-pick: birth-vote tie, neighbour pick, conversion pick); cannibalism is 0 at w_B = 0.175, so no draw is left
$BIN v5damage --rule v7.4 --alphas 1.0 --attack-p 1,1,1 --det-pick "${C[@]}" --out $D/p111_det.jsonl 2>&1 | tail -1
