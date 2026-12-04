#!/bin/sh
# TriLife v7.4 alpha = 0.70 dense routine, finished with the caged stop (prepared 2026-12-03, not yet run).
# The original stage 1 (runs/v74/seeds070_s1.jsonl) was stopped at 48000 of 57344 runs on 2026-12-02.
#  1. the 9344 missing stage-1 runs: same seeds and settings, plus the caged stop (--stop-caged 100 --caged-reach 1):
#     a run also stops once, at 100 consecutive checks (10000 steps), every changed cell has had only its own family
#     among its 8 neighbours and the moving blocks stayed inside the zone where the streak began. Tested on 200
#     random still-moving stage-1 runs: 90 stopped (35 of 108 caged gases, 53 of 84 open one-family gases), median
#     at step 15300, none of them changed family densities by more than 2% by step 25000.
#                                                                               -> seeds070_s1b.jsonl
#  2. every stage-1 run still moving at 25000 steps (both files), replayed with the caged stop to 80000 steps;
#     same seeds and noise, so it repeats stage 1 exactly until it stops        -> seeds070_s2.jsonl
#  3. the runs still moving after that, to 150000 steps                         -> seeds070_s3.jsonl
# A caged stop also sets settled_step; the record's "caged" field tells it apart from the quiet stop.
set -e
# STAGES=2 stops after stage 2 (80000 steps)
BIN=${BIN:-./target-v74/release/lifecid.exe}
A=0.7
D=runs/v74
tau() { python -c "print($1*$A - 1e-6)"; }
COMMON="--rule v7.4 --alphas $A --l 256 --snaps 0 --late-snaps 0 --bins 40 --est lz77,ctx4,ctx12 --settle-window 100 --settle-frac 0.001 --stop-mono --stop-caged 100 --caged-reach 1"
python - <<'PY'
import json
done = set()
for l in open("runs/v74/seeds070_s1.jsonl"):
    r = json.loads(l); done.add((tuple(round(x, 6) for x in r["w"]), r["seed"]))
pts = [tuple(float(x) for x in l.split(",")) for l in open("runs/v74/raised070_pts.txt") if l.strip()]
miss = [(p, s) for p in pts for s in range(2, 18) if (tuple(round(x, 6) for x in p), s) not in done]
with open("runs/v74/seeds070_s1b_runs.txt", "w") as f:
    for p, s in miss:
        f.write(",".join(repr(x) for x in p) + f",{s}\n")
print(f"stage 1: {len(miss)} runs still to do")
PY
[ -s $D/seeds070_s1b_runs.txt ] && $BIN v5sweep $COMMON --runs-file $D/seeds070_s1b_runs.txt --tau-max $(tau 25000) --out $D/seeds070_s1b.jsonl
cat $D/seeds070_s1.jsonl $D/seeds070_s1b.jsonl > $D/seeds070_s1_all.tmp
python analysis/v73_stage.py $D/seeds070_s1_all.tmp $D/seeds070_s2_runs.txt
rm -f $D/seeds070_s1_all.tmp
[ -s $D/seeds070_s2_runs.txt ] && $BIN v5sweep $COMMON --runs-file $D/seeds070_s2_runs.txt --tau-max $(tau 80000) --out $D/seeds070_s2.jsonl
python analysis/v73_stage.py $D/seeds070_s2.jsonl $D/seeds070_s3_runs.txt
[ "${STAGES:-3}" -lt 3 ] && { echo "stopping after stage 2 (STAGES=$STAGES)"; exit 0; }
[ -s $D/seeds070_s3_runs.txt ] && $BIN v5sweep $COMMON --runs-file $D/seeds070_s3_runs.txt --tau-max $(tau 150000) --out $D/seeds070_s3.jsonl
python analysis/v73_stage.py $D/seeds070_s3.jsonl $D/seeds070_s4_runs.txt
echo "dense070 finished"
