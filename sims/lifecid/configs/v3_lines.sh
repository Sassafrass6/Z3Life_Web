#!/usr/bin/env bash
# RPS3 (rule v3: inherited births, attacks with probability w_X / max(w)) along the six high-symmetry lines:
# medians A>O>M_BC, B>O>M_CA, C>O>M_AB and edges A>B, B>C, C>A; 41 points each;
# alpha = 0.3-1.0 step 0.1 plus 0.75, 0.85, 0.95; L = 256, 4 seeds, tau = 3000; start 40 % empty, 20 % each
# species (TriLife app default) on every line; CID and ctx4 with site-shuffle nulls at the end.
# Run from sims/lifecid: bash configs/v3_lines.sh
set -euo pipefail
X=./target/release/lifecid
mkdir -p runs/v3/lines
C="--rules RPS3 --npts 41 --alphas 0.3,0.4,0.5,0.6,0.7,0.75,0.8,0.85,0.9,0.95,1.0 --sizes 256 --seeds 4 --tau-max 3000 --bins 20 --snaps 2 --est lz77,ctx4"
$X sweep $C --path "A>O>M_BC" --out runs/v3/lines/med_A.jsonl
$X sweep $C --path "B>O>M_CA" --out runs/v3/lines/med_B.jsonl
$X sweep $C --path "C>O>M_AB" --out runs/v3/lines/med_C.jsonl
$X sweep $C --path "A>B" --out runs/v3/lines/edge_AB.jsonl
$X sweep $C --path "B>C" --out runs/v3/lines/edge_BC.jsonl
$X sweep $C --path "C>A" --out runs/v3/lines/edge_CA.jsonl
