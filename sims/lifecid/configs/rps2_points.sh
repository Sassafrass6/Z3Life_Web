#!/usr/bin/env bash
# Run configurations for the symmetry points of the RPS2 (coordination-order RPS v2) triangle.
# Run from sims/lifecid:  bash configs/rps2_points.sh <stage>
#   stage = profile   alpha profiles at every point (both initial conditions)        ~1 min
#           mbc       M_BC absorbing transition: decay + stationary fluctuations      ~45 min
#           vertex    vertex A as a Life control (matches the paper's protocol)      ~10 min
#           refs      stationary references at M_AB, M_CA, O, O*                     ~5 min
#           firstpass alpha sweeps at M_CA, M_AB, M_xy-O and vertex-O midpoints     ~15 min
# Every command appends to its output and skips replicas already present.
# "Face" initial conditions leave out the species whose birth weight is zero, keeping 60 % live cells.
set -euo pipefail
X=./target/release/lifecid
mkdir -p runs

# point          w                      face init (empty,A,B,C)
# A              1,0,0                  0.4,0.6,0,0
# B              0,1,0                  0.4,0,0.6,0
# C              0,0,1                  0.4,0,0,0.6
# M_AB           0.5,0.5,0              0.4,0.3,0.3,0
# M_BC           0,0.5,0.5              0.4,0,0.3,0.3
# M_CA           0.5,0,0.5              0.4,0.3,0,0.3
# O              1/3,1/3,1/3            0.4,0.2,0.2,0.2 (default)
# O*             0.305,0.351,0.344      0.4,0.2,0.2,0.2 (equal populations at every alpha, +-0.01)

case "${1:-}" in
profile)
  C="--rules RPS2 --alphas 0.30:1.00:0.01 --sizes 256 --seeds 4 --tau-max 3000 --bins 30 --snaps 0 --out runs/rps2_points_alpha.jsonl"
  $X sweep $C --init 0.4,0.2,0.2,0.2 --weights "1,0,0;0,1,0;0,0,1;0.5,0.5,0;0,0.5,0.5;0.5,0,0.5;0.333333,0.333333,0.333334;0.305,0.351,0.344"
  $X sweep $C --weights "1,0,0"     --init 0.4,0.6,0,0
  $X sweep $C --weights "0,1,0"     --init 0.4,0,0.6,0
  $X sweep $C --weights "0,0,1"     --init 0.4,0,0,0.6
  $X sweep $C --weights "0.5,0.5,0" --init 0.4,0.3,0.3,0
  $X sweep $C --weights "0,0.5,0.5" --init 0.4,0,0.3,0.3
  $X sweep $C --weights "0.5,0,0.5" --init 0.4,0.3,0,0.3
  ;;
mbc)
  # absorbing transition at alpha_c ~ 0.722 (active below, frozen B/C ash above)
  # 1. decay from the random state: alpha_c from the drift of delta_eff, delta, finite-size collapse
  $X sweep --rules RPS2 --weights "0,0.5,0.5" --init 0.4,0,0.3,0.3 \
     --alphas 0.716:0.728:0.001 --sizes 512,1024,2048 --seeds 16 --tau-max 50000 \
     --bins 70 --snaps 12 --est lz77,ctx4 --out runs/rps2_mbc_decay.jsonl
  # 2. stationary fluctuations on the active side: beta, nu_par (chi and CID autocorrelation)
  $X fluct --rules RPS2 --weights "0,0.5,0.5" --init 0.4,0,0.3,0.3 \
     --alphas 0.68,0.69,0.70,0.705,0.71,0.713,0.716 --sizes 512 --seeds 4 \
     --burn-tau 10000 --run-tau 100000 --window 256 --est lz77 --est-every 50 --out runs/rps2_mbc_fluct.jsonl
  ;;
vertex)
  # vertex A with only A present is Life B3/S23 exactly: control against alpha_c = 0.911 (d0 = 0.35 as in the paper)
  $X sweep --rules RPS2 --weights "1,0,0" --init 0.65,0.35,0,0 \
     --alphas 0.905:0.917:0.002 --sizes 256,512 --seeds 8 --tau-max 40000 \
     --snaps 12 --est lz77,ctx4 --out runs/rps2_vertexA_decay.jsonl
  ;;
refs)
  # no transition in alpha at these points: stationary values, CID and fluctuations as references
  for P in "0.5,0.5,0|0.4,0.3,0.3,0" "0.5,0,0.5|0.4,0.3,0,0.3" "0.333333,0.333333,0.333334|0.4,0.2,0.2,0.2" "0.305,0.351,0.344|0.4,0.2,0.2,0.2"; do
    W=${P%%|*}; I=${P##*|}
    $X sweep --rules RPS2 --weights "$W" --init "$I" --alphas 0.3,0.4,0.5,0.6,0.7,0.8,0.9,0.95,1.0 \
       --sizes 256,512 --seeds 4 --tau-max 5000 --snaps 10 --est lz77,ctx4 --out runs/rps2_refs_sweep.jsonl
    $X fluct --rules RPS2 --weights "$W" --init "$I" --alphas 0.5,0.7,0.9,1.0 --sizes 256 --seeds 2 \
       --burn-tau 2000 --run-tau 20000 --window 128 --est lz77 --est-every 20 --out runs/rps2_refs_fluct.jsonl
  done
  ;;
firstpass)
  # first-pass alpha sweeps (no convergence of alpha_c): alpha 0.30-1.00 step 0.01, L = 256, 512, tau = 1e4
  C="--rules RPS2 --alphas 0.30:1.00:0.01 --sizes 256,512 --seeds 4 --tau-max 10000 --bins 40 --snaps 8 --est lz77,ctx4"
  # group 1: edge midpoints M_CA, M_AB (face start), midpoints of M_xy-O (O = centroid; weights are normalised)
  $X sweep $C --weights "0.5,0,0.5" --init 0.4,0.3,0,0.3 --out runs/rps2_fp1.jsonl
  $X sweep $C --weights "0.5,0.5,0" --init 0.4,0.3,0.3,0 --out runs/rps2_fp1.jsonl
  $X sweep $C --weights "2,5,5;5,5,2;5,2,5" --out runs/rps2_fp1.jsonl
  # group 2: midpoints of vertex-O segments
  $X sweep $C --weights "4,1,1;1,4,1;1,1,4" --out runs/rps2_fp2.jsonl
  ;;
*) echo "usage: bash configs/rps2_points.sh profile|mbc|vertex|refs|firstpass"; exit 1 ;;
esac
