#!/usr/bin/env bash
# Competition as the control parameter near the B-corner pocket. Two paths, default mixed start
# (40 % empty, 20 % each species), L = 256 and 512, 4 seeds, tau = 2e4. On 10 final-state frames per run:
# event classification (births, deaths, conversions B->A, rescues, pincers, kills, and their
# opportunities; late_events) and LZ77 / ctx4 code lengths.
#   P1: straight path at alpha = 0.94 from (0.30, 0.50, 0.20) into the pocket at (0.04, 0.96, 0), 41 points
#   P2: alpha path at w = (0.09, 0.91, 0), alpha = 0.900-0.960 step 0.0025
# Run from sims/lifecid: bash configs/rps2_competition.sh   (~15-20 min)
set -euo pipefail
X=./target/release/lifecid
mkdir -p runs/competition
C="--rules RPS2 --sizes 256,512 --seeds 4 --tau-max 20000 --bins 50 --snaps 0 --late-snaps 10 --events --est lz77,ctx4 --no-shuffle"
$X sweep $C --path "(0.30,0.50,0.20)>(0.04,0.96,0)" --npts 41 --alphas 0.94 --out runs/competition/p1_w_path.jsonl
$X sweep $C --weights "0.09,0.91,0" --alphas 0.900:0.960:0.0025 --out runs/competition/p2_alpha_path.jsonl
