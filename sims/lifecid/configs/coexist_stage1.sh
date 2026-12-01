#!/usr/bin/env bash
# Coexistence with inherited births (rule RPS2+inh: v2 attacks always succeed, newborns take the majority
# species of their three parents, 1-1-1 tie uniform; a lost species never returns). The triangle point sets
# the start: 60 % live split between A, B, C in proportion to w. Each run records when each species dies out,
# stopping when one species is left, the lattice freezes, or tau = 5e4.
# Stage 1: 12-division triangle (91 points, edges = two-species starts), alpha 0.5-1.0, L = 64, 128, 256, 8 seeds.
# Run from sims/lifecid: bash configs/coexist_stage1.sh   (X=<binary> to override)
set -euo pipefail
X=${X:-./target/release/lifecid}
mkdir -p runs/coexist
$X coexist --rules RPS2+inh --init-from-w 0.6 --triangle 12 --alphas 0.5,0.6,0.7,0.8,0.85,0.9,0.95,1.0 \
  --sizes 64,128,256 --seeds 8 --max-tau 50000 --out runs/coexist/stage1.jsonl
