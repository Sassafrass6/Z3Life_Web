#!/bin/sh
# Edge continuation sweeps (hysteresis test), TriLife v7.4 (decay 0), alpha = 0.70, L = 512, 16 seeds (0-15).
# Same points as the fresh-start edge scans (runs/traj/edge{AB,BC,AC}_pts.txt, 59 per edge), but one run per seed walks
# a stretch of the edge: start from the usual random board (density 0.4, Y/B/R even) at the first point, hold each point
# for HOLD = 3000 steps, then switch the weights to the next point and keep the board (--schedule, no jitter).
#
# Only stretches where both edge species survive in the fresh runs (>= 8 of 16 seeds with both alive at 3000 steps):
# outside them the board loses a species within a few hundred steps and a continuation sweep stays stuck for good.
#   YB1  edgeAB points 1-24   w_B 0.004-0.32      YB2  edgeAB points 34-41  w_B 0.52-0.66
#   BR1  edgeBC points 1-41   w_R 0.004-0.66      YR1  edgeAC points 19-57  w_R 0.38-0.996
# fwd = file order (increasing distance from the first corner: Y for AB and AC, B for BC), rev = the reverse.
#
# No stop rule: every run holds every point. One late frame at the end of every hold (--late-snaps N+1 --est-from 0:
# steps 0, HOLD, 2 HOLD, ...), each classified (--frame-maps: rho, active fraction rho_b, label) and saved to D:;
# changed cells every 100 steps (--act-every 100). Frame k (k >= 1) is the end of the k-th point of the sweep.
# Compare with the fresh-start runs at the same point at 3000 steps (runs/traj/edge*.jsonl).
set -e
BIN=${BIN:-./target/release/lifecid.exe}
A=0.7
HOLD=${HOLD:-3000}
D=${D:-D:/TriLife/runs/edge_hyst}
F=${F:-D:/TriLife/frames/edge_hyst}
mkdir -p $D
for S in "YB1 AB 1 24" "YB2 AB 34 41" "BR1 BC 1 41" "YR1 AC 19 57"; do
  set -- $S; NAME=$1; E=$2; I0=$3; I1=$4
  for DIR in fwd rev; do
    OUT=$D/${NAME}_${DIR}.jsonl
    if [ -s $OUT ]; then echo "skip $OUT (exists)"; continue; fi
    mkdir -p $F/${NAME}_${DIR}
    # first point -> --weights, the rest -> schedule
    set -- $(python - runs/traj/edge${E}_pts.txt $I0 $I1 $DIR $HOLD <<'PY'
import sys
pts = [l.strip() for l in open(sys.argv[1]) if l.strip()]
pts = [",".join(repr(float(x)) for x in p.split(",")) for p in pts][int(sys.argv[2]):int(sys.argv[3]) + 1]
if sys.argv[4] == "rev":
    pts = pts[::-1]
print(pts[0], ";".join(f"{sys.argv[5]}:0>{p}" for p in pts[1:]), len(pts))
PY
)
    W0=$1; SCHED=$2; N=$3
    TAU=$(python -c "print($N*$HOLD*$A-1e-6)")
    echo "== $NAME $DIR: $N points from $W0, tau_max $TAU"
    $BIN v5sweep --rule v7.4 --weights $W0 --schedule "$SCHED" --alphas $A --seeds 16 --l 512 --tau-max $TAU \
      --snaps 0 --late-snaps $((N+1)) --est-from 0 --est '' --no-shuffle --bins 60 --frame-maps --act-every 100 \
      --save-all-frames --save-frames $F/${NAME}_${DIR} --out $OUT
  done
done
echo "edge hysteresis sweeps done"
