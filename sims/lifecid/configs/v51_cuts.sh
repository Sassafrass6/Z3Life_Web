#!/bin/sh
# TriLife v5.1, alpha = 0.59: finite-size study across five boundaries (analysis/v51_cuts_make.py):
# equal-length (0.06) cuts perpendicular to the boundary line, 25 points each (runs/v51/cuts/<cut>.txt).
# Stop rules: settled (<= 10% of cells changed over 100 steps), frozen, monoculture (one species, no
# products: from then on plain Life), or 60000 steps. Seeds 0..63 at L = 128, 256, 512; at L = 1024,
# 16 seeds for the crystal|crystal cuts and 8 for the cuts with a gas side.
set -e
BIN=${BIN:-./target/release/lifecid.exe}
D=runs/v51/cuts
run() {  # cut L seeds
  $BIN v5sweep --rule v5.1 --weights-file $D/$1.txt --alphas 0.59 --seeds $3 --l $2 --tau-max 35400 \
    --snaps 0 --late-snaps 0 --bins 30 --est "" --settle-window 100 --settle-frac 0.1 --stop-mono \
    --out $D/$1_L$2.jsonl
}
for c in SS1 SS2 SS3; do for L in 128 256 512; do run $c $L 64; done; run $c 1024 16; done
for c in LS1 LL1; do for L in 128 256 512; do run $c $L 64; done; done
for c in LS1 LL1; do run $c 1024 8; done
