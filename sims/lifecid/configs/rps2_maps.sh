#!/usr/bin/env bash
# Dense RPS2 triangle maps at fixed alpha (stage 1: maps only, no boundary analysis).
# Triangle grid n = 40 (861 points), L = 256 and 512, 4 seeds, tau = 1e4, default start everywhere.
# "Final state" = tau >= 0.5 tau_max: chi, rho, shares averaged over it; LZ77, ctx4 and ctx12 on 10
# evenly spaced frames in the same window (frozen configuration used after absorption).
# Run from sims/lifecid: bash configs/rps2_maps.sh [alpha ...]   (default 0.91 0.85; ~10 min each)
set -euo pipefail
X=./target/release/lifecid
mkdir -p runs/maps
for A in "${@:-0.91 0.85}"; do
  for a in $A; do
    $X sweep --rules RPS2 --triangle 40 --alphas "$a" --sizes 256,512 --seeds 4 --tau-max 10000 \
      --bins 40 --snaps 0 --late-snaps 10 --late-from 0.5 --est lz77,ctx4,ctx12 --no-shuffle \
      --out "runs/maps/a$a.jsonl"
  done
done
