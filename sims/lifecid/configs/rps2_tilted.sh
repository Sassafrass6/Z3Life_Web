#!/usr/bin/env bash
# RPS2 triangle map with alpha on a tilted plane over the birth-weight triangle (model A):
#   alpha(w) = 0.91 wA + 0.70 wB + 0.91 wC = 0.91 - 0.21 wB      (A and C corners 0.91, B corner 0.70)
# Every cell of a run updates with that point's alpha. Time: tau = 0.91 x steps at every point (same
# number of steps everywhere); frames also record updates per cell = alpha(w) x steps.
# Same grid and runs as configs/rps2_maps.sh: n = 40, L = 256 and 512, 4 seeds, tau = 1e4, default start,
# final state tau >= 5000 with LZ77, ctx4 and ctx12 on 10 late frames. Separate output file, keyed by
# alpha and time_alpha, so it never mixes with the fixed-alpha maps.
# Run from sims/lifecid: bash configs/rps2_tilted.sh   (~10 min)
set -euo pipefail
X=${X:-./target/release/lifecid}
mkdir -p runs/maps
$X sweep --rules RPS2 --triangle 40 --alpha-plane 0.91,0.70,0.91 --time-alpha 0.91 --sizes 256,512 --seeds 4 \
  --tau-max 10000 --bins 40 --snaps 0 --late-snaps 10 --late-from 0.5 --est lz77,ctx4,ctx12 --no-shuffle \
  --out runs/maps/tilted_0.91_0.70_0.91.jsonl
