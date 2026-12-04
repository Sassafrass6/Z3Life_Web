#!/bin/sh
# Fill in the final-grid crops for the alpha = 0.70 dense routine (configs/v74_dense070.sh) after it finishes.
# The binary used for stages 0 and 1 stored a crop only for the first seed of each point; reruns are exact (same seeds
# and noise), so rerunning a run reproduces its final grid.
#  (a) stage 0, seed 1 (strict rule, cap 4000)      -> runs/v74/crops070_s0.jsonl
#  (b) stage-1 runs that halted by 25000 steps with no crop and no saved frame -> runs/v74/crops070_s1.jsonl
set -e
BIN=${BIN:-./target-v74/release/lifecid.exe}
A=0.7
D=runs/v74
tau() { python -c "print($1*$A - 1e-6)"; }
$BIN v5sweep --rule v7.4 --triangle 100 --alphas $A --seeds 1..2 --l 256 --tau-max $(tau 4000) \
  --snaps 0 --late-snaps 0 --bins 30 --est lz77,ctx4,ctx12 --no-shuffle \
  --settle-window 100 --settle-frac 0 --stop-mono --out $D/crops070_s0.jsonl
python - <<'PY'
import json
from pathlib import Path
later = set()
for s in ("s2", "s3"):
    p = Path(f"runs/v74/seeds070_{s}.jsonl")
    if p.exists():
        for l in open(p):
            r = json.loads(l); later.add((tuple(r["w"]), r["seed"]))
n = 0
with open("runs/v74/crops070_s1_runs.txt", "w") as f:
    for l in open("runs/v74/seeds070_s1.jsonl"):
        r = json.loads(l)
        k = (tuple(r["w"]), r["seed"])
        if k in later or r.get("crop64") or (r.get("frame_file") and Path(r["frame_file"]).exists()):
            continue
        f.write(",".join(repr(float(x)) for x in r["w"]) + f",{r['seed']}\n"); n += 1
print(f"stage-1 runs to rerun for crops: {n}")
PY
$BIN v5sweep --rule v7.4 --alphas $A --l 256 --snaps 0 --late-snaps 0 --bins 40 --est lz77,ctx4,ctx12 \
  --settle-window 100 --settle-frac 0.001 --stop-mono --runs-file $D/crops070_s1_runs.txt --tau-max $(tau 25000) \
  --out $D/crops070_s1.jsonl
echo "crops done"
