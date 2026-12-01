#!/usr/bin/env bash
# The line through the user's three points (least-squares fit; runs/user_line.json):
#   (0.142, 0.522, 0.336) dies quickly, (0.193, 0.395, 0.412) long-lived blocks, (0.342, 0.161, 0.498) rapid block turnover.
# From the B-rich edge (0, 0.759, 0.241) to the A-C edge (0.429, 0, 0.571), 61 points.
# 1. sweeps at alpha 0.91 (main), 0.85 and the tilted plane: L = 256, 512, 4 seeds, tau = 2e4, default start;
#    10 final-state frames with isolated blocks, events and LZ77 / ctx4.
# 2. movies at 9 points (alpha 0.91, L = 256, 3000 frames every step) on D:/TriLife/runs/movies/user_line.
# Run from sims/lifecid: bash configs/rps2_user_line.sh   (~20 min)
set -euo pipefail
X=./target/release/lifecid
mkdir -p runs/user_line
LINE="(0,0.759,0.241)>(0.429,0,0.571)"
C="--rules RPS2 --path $LINE --npts 61 --sizes 256,512 --seeds 4 --tau-max 20000 --bins 50 --snaps 0 --late-snaps 10 --blocks --events --est lz77,ctx4 --no-shuffle"
$X sweep $C --alphas 0.91 --out runs/user_line/a0.91.jsonl
$X sweep $C --alphas 0.85 --out runs/user_line/a0.85.jsonl
$X sweep $C --alpha-plane 0.91,0.70,0.91 --time-alpha 0.91 --out runs/user_line/tilted.jsonl
M=D:/TriLife/runs/movies/user_line
mkdir -p "$M"
for S in -0.12 -0.08 -0.045 0.0 0.05 0.10 0.17 0.244 0.33; do
  W=$(python -c "
import json; L=json.load(open('runs/user_line.json')); c,d=L['c'],L['d']; w=[c[k]+$S*d[k] for k in range(3)]; s=sum(w); print(','.join(f'{x/s:.4f}' for x in w))")
  $X record --w "$W" --alpha 0.91 --l 256 --burn-tau 5000 --frames 3000 --every 1 --out "$M/s${S}_a0.91_L256"
done
