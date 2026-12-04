#!/bin/sh
# TriLife v7.3 (decay 0), alpha = 0.58: runs still moving at 25000 steps under the loose stop rule
# (runs/v73/loose_moving_pts_s{0,1}.txt, written from runs/v73/dense058_loose.jsonl), rerun to an 80000-step cap
# (tau = 46400) with the same loose rule (stop once at most 0.1% of cells differ between states 100 steps apart).
set -e
BIN=${BIN:-./target/release/lifecid.exe}
OUT=${OUT:-runs/v73/dense058_80k.jsonl}
python - <<'PY'
import json
caps = {0: [], 1: []}
for l in open("runs/v73/dense058_loose.jsonl"):
    r = json.loads(l)
    if r["mono_step"] is None and r["settled_step"] is None and r["absorbed_step"] is None:
        caps[r["seed"]].append(r["w"])
for s, ws in caps.items():
    with open(f"runs/v73/loose_moving_pts_s{s}.txt", "w") as f:
        for w in ws:
            f.write(",".join(repr(float(x)) for x in w) + "\n")
    print("seed", s, len(ws), "runs", flush=True)
PY
for s in 0 1; do
  [ -s runs/v73/loose_moving_pts_s$s.txt ] || continue
  $BIN v5sweep --rule v7.3 --weights-file runs/v73/loose_moving_pts_s$s.txt --alphas 0.58 --seeds $s..$((s+1)) --l 256 \
    --tau-max 46399.999999 --snaps 0 --late-snaps 0 --bins 40 --est lz77,ctx4,ctx12 --no-shuffle \
    --settle-window 100 --settle-frac 0.001 --stop-mono --out "$OUT"
done
