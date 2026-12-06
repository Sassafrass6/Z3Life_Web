#!/bin/sh
# Fresh-start sweep all the way around the triangle edge, one direction: Y -> B -> R -> Y (user, 2026-12-05).
# TriLife v7.4 (decay 0), alpha = 0.70, L = 256, seeds 0-15. Every point starts from a fresh random board
# (density 0.4, Y/B/R even); the initial board depends only on the seed, so seed s starts from the same board at every point.
# Points: the 59-point grids of the edge scans (runs/traj/edge{AB,BC,AC}_pts.txt) joined in order
#   Y -> B (edgeAB, file order), B -> R (edgeBC, file order), R -> Y (edgeAC, reversed), shared corners once: 174 points.
# Stop: one species left with no products (--stop-mono), or frozen / quiet (<= 0.1% of cells differ 100 steps apart),
# or the cap of 25,000 steps. Phase label of the final frame in every record; every final board saved to D: (--save-final).
set -e
BIN=${BIN:-./target/release/lifecid.exe}
A=0.7
D=${D:-D:/TriLife/runs/perimeter}
mkdir -p $D $D/final
python - $D <<'PY'
import sys
def load(e):
    return [tuple(float(x) for x in l.split(",")) for l in open(f"runs/traj/edge{e}_pts.txt") if l.strip()]
yb, br, ry = load("AB"), load("BC"), load("AC")[::-1]
assert yb[-1] == br[0] and br[-1] == ry[0] and ry[-1] == yb[0]
pts = yb + br[1:] + ry[1:-1]
with open(f"{sys.argv[1]}/perimeter_pts.txt", "w") as f:
    for k, p in enumerate(pts):
        f.write(",".join(repr(x) for x in p) + "\n")
print(len(pts), "points")
PY
$BIN v5sweep --rule v7.4 --weights-file $D/perimeter_pts.txt --alphas $A --seeds 16 --l 256 \
  --tau-max $(python -c "print(25000*$A-1e-6)") --snaps 0 --late-snaps 0 --bins 40 --est '' --no-shuffle \
  --settle-window 100 --settle-frac 0.001 --stop-mono --save-final --save-frames $D/final --out $D/perimeter.jsonl
echo "perimeter sweep done"
