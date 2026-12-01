#!/usr/bin/env bash
# alpha = 0.94 study. 1. full triangle map (n = 40, 861 points), L = 256, 512, 4 seeds, tau = 1e4, default start;
#    final state tau >= 5000 with 10 frames carrying LZ77 / ctx4 / ctx12 and isolated-block counts (one run).
# 2. high-symmetry points: A, B, C, M_AB, M_BC, M_CA, O, M_BC-O, M_AB-O, M_CA-O, A-O, B-O, C-O, at alpha 0.94 and 0.91
#    (same protocol for comparison): L = 256, 512, 1024, 8 seeds, tau = 2e4, blocks + events + LZ77 / ctx4.
# Run from sims/lifecid: bash configs/rps2_a094.sh
set -euo pipefail
X=./target/release/lifecid
mkdir -p runs/a094 runs/maps
$X sweep --rules RPS2 --triangle 40 --alphas 0.94 --sizes 256,512 --seeds 4 --tau-max 10000 --bins 40 --snaps 0 \
  --late-snaps 10 --late-from 0.5 --blocks --est lz77,ctx4,ctx12 --no-shuffle --out runs/maps/a0.94.jsonl
SYM="1,0,0;0,1,0;0,0,1;1,1,0;0,1,1;1,0,1;1,1,1;2,5,5;5,5,2;5,2,5;4,1,1;1,4,1;1,1,4"
for A in 0.94 0.91; do
  $X sweep --rules RPS2 --weights "$SYM" --alphas $A --sizes 256,512,1024 --seeds 8 --tau-max 20000 --bins 50 --snaps 0 \
    --late-snaps 10 --late-from 0.5 --blocks --events --est lz77,ctx4 --no-shuffle --out runs/a094/sym_a$A.jsonl
done
