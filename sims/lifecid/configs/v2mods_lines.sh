#!/usr/bin/env bash
# Six-line scan for a modified v2 rule, same protocol as configs/rps2_lines.sh (plain v2):
# 41 points per line, alpha = 0.30-1.00 step 0.01, L = 256, 3 seeds, tau = 3000, CID + ctx4 at the end;
# medians start 40 % empty / 20 % each species, edges leave out the species with zero birth weight.
# Usage (from sims/lifecid): bash configs/v2mods_lines.sh <mods>   with <mods> one of lp, b2, bc, b2+bc
#   lp: loose pincer (one fresh C opposite any C converts A)       b2: B attacks C with >= 2 B neighbours
#   bc: B converts C into B instead of killing it
set -euo pipefail
M=$1
X=./target/release/lifecid
D=runs/v2mods/$M
mkdir -p $D viz/v2mods
C="--rules RPS2+$M --npts 41 --alphas 0.30:1.00:0.01 --sizes 256 --seeds 3 --tau-max 3000 --bins 20 --snaps 2 --est lz77,ctx4"
$X sweep $C --path "A>O>M_BC" --out $D/med_A.jsonl
$X sweep $C --path "B>O>M_CA" --out $D/med_B.jsonl
$X sweep $C --path "C>O>M_AB" --out $D/med_C.jsonl
$X sweep $C --path "A>B" --init 0.4,0.3,0.3,0 --out $D/edge_AB.jsonl
$X sweep $C --path "B>C" --init 0.4,0,0.3,0.3 --out $D/edge_BC.jsonl
$X sweep $C --path "C>A" --init 0.4,0.3,0,0.3 --out $D/edge_CA.jsonl
python analysis/rps2_lines_summary.py $D --out viz/v2mods/$M.json
