#!/usr/bin/env bash
# RPS2 along the high-symmetry lines of the birth-weight triangle: the three medians
# (vertex -> O -> opposite edge midpoint; default start) and the three edges (face start,
# the species with zero birth weight left out). 41 points per line, alpha 0.30-1.00 step 0.01.
# Run from sims/lifecid: bash configs/rps2_lines.sh   (~10-15 min on an RTX 3060)
set -euo pipefail
X=./target/release/lifecid
C="--rules RPS2 --npts 41 --alphas 0.30:1.00:0.01 --sizes 256 --seeds 3 --tau-max 3000 --bins 20 --snaps 2 --est lz77,ctx4"
mkdir -p runs/lines
$X sweep $C --path "A>O>M_BC" --out runs/lines/med_A.jsonl
$X sweep $C --path "B>O>M_CA" --out runs/lines/med_B.jsonl
$X sweep $C --path "C>O>M_AB" --out runs/lines/med_C.jsonl
$X sweep $C --path "A>B" --init 0.4,0.3,0.3,0 --out runs/lines/edge_AB.jsonl
$X sweep $C --path "B>C" --init 0.4,0,0.3,0.3 --out runs/lines/edge_BC.jsonl
$X sweep $C --path "C>A" --init 0.4,0.3,0,0.3 --out runs/lines/edge_CA.jsonl
