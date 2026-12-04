#!/bin/sh
# TriLife v7.4 (decay 0) at alpha = 0.70: the dense routine used for v7.3 at alpha = 0.58.
#  stage 0: dense triangle (100 divisions, 5151 points), seeds 0-1, L = 256, cap 4000 steps, strict stop rule
#           (no cell differs between states 100 steps apart), freezing, or a monoculture.
#  stages 1-3: at every point with a seed still moving at 4000 steps, 16 new seeds (2..17) with the loose stop rule
#           (<= 0.1% of cells differ 100 steps apart); cap 25000 steps, then the runs still moving to 80000, then 150000.
#           Same seeds and noise, so each stage repeats the earlier steps exactly.
# Phase labels on every final frame; coexistence frames saved under D:/TriLife/frames/.
set -e
BIN=${BIN:-./target-v74/release/lifecid.exe}
A=0.7
D=runs/v74
tau() { python -c "print($1*$A - 1e-6)"; }
mkdir -p $D
$BIN v5sweep --rule v7.4 --triangle 100 --alphas $A --seeds 2 --l 256 --tau-max $(tau 4000) \
  --snaps 0 --late-snaps 0 --bins 30 --est lz77,ctx4,ctx12 --no-shuffle \
  --settle-window 100 --settle-frac 0 --stop-mono --out $D/dense070.jsonl
python - <<'PY'
import json
pts = {}
for l in open("runs/v74/dense070.jsonl"):
    r = json.loads(l)
    moving = r["absorbed_step"] is None and r["settled_step"] is None and r["mono_step"] is None
    pts.setdefault(tuple(r["w"]), False)
    pts[tuple(r["w"])] |= moving
raised = [w for w, m in pts.items() if m]
with open("runs/v74/raised070_pts.txt", "w") as f:
    for w in raised:
        f.write(",".join(repr(float(x)) for x in w) + "\n")
print(f"stage 0: {len(pts)} points, {len(raised)} with a seed still moving at 4000 steps")
PY
COMMON="--rule v7.4 --alphas $A --l 256 --snaps 0 --late-snaps 0 --bins 40 --est lz77,ctx4,ctx12 --settle-window 100 --settle-frac 0.001 --stop-mono"
$BIN v5sweep $COMMON --weights-file $D/raised070_pts.txt --seeds 2..18 --tau-max $(tau 25000) --out $D/seeds070_s1.jsonl
python analysis/v73_stage.py $D/seeds070_s1.jsonl $D/seeds070_s2_runs.txt
[ -s $D/seeds070_s2_runs.txt ] && $BIN v5sweep $COMMON --runs-file $D/seeds070_s2_runs.txt --tau-max $(tau 80000) --out $D/seeds070_s2.jsonl
python analysis/v73_stage.py $D/seeds070_s2.jsonl $D/seeds070_s3_runs.txt
[ -s $D/seeds070_s3_runs.txt ] && $BIN v5sweep $COMMON --runs-file $D/seeds070_s3_runs.txt --tau-max $(tau 150000) --out $D/seeds070_s3.jsonl
python analysis/v73_stage.py $D/seeds070_s3.jsonl $D/seeds070_s4_runs.txt
echo "all stages done"
