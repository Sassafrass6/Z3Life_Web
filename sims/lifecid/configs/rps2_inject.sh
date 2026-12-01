#!/usr/bin/env bash
# One active patch in a frozen field of isolated 2x2 blocks, at three points of the user line (alpha 0.91):
#   long-lived s = -0.045, middle s = 0.10, turnover s = 0.244. Synthetic block densities 0-8 per 1000 cells,
#   plus the real frozen state recorded at s = -0.12. 400 runs per setting, L = 256 (512 at turnover), tau <= 2000.
# Run from sims/lifecid: bash configs/rps2_inject.sh
set -euo pipefail
X=./target/release/lifecid
mkdir -p runs/inject
W() { python -c "
import json; L=json.load(open('runs/user_line.json')); c,d=L['c'],L['d']; w=[c[k]+$1*d[k] for k in range(3)]; s=sum(w); print(','.join(f'{x/s:.4f}' for x in w))"; }
D="0,0.5,1,2,3,4,6,8"
$X inject --w "$(W -0.045)" --alpha 0.91 --l 256 --runs 400 --blocks $D --tau-max 2000 --out runs/inject/s-0.045.jsonl
$X inject --w "$(W -0.045)" --alpha 0.91 --l 256 --runs 400 --background D:/TriLife/runs/movies/user_line/s-0.12_a0.91_L256.json --tau-max 2000 --out runs/inject/s-0.045.jsonl
$X inject --w "$(W 0.10)" --alpha 0.91 --l 256 --runs 400 --blocks $D --tau-max 2000 --out runs/inject/s0.10.jsonl
$X inject --w "$(W 0.244)" --alpha 0.91 --l 512 --runs 200 --blocks $D --tau-max 2000 --out runs/inject/s0.244.jsonl
