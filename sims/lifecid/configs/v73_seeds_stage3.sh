#!/bin/sh
# TriLife v7.3 16-seed rerun, stage 3 only (split out of v73_seeds_stages.sh so the v7.4 scan could run between
# stages 2 and 3): runs still moving at 80000 steps, rerun to 150000. Same seeds and noise.
set -e
BIN=${BIN:-./target-dev/release/lifecid.exe}
COMMON="--rule v7.3 --alphas 0.58 --l 256 --snaps 0 --late-snaps 0 --bins 40 --est lz77,ctx4,ctx12 --settle-window 100 --settle-frac 0.001 --stop-mono"
python analysis/v73_stage.py runs/v73/seeds_s2.jsonl runs/v73/seeds_s3_runs.txt
[ -s runs/v73/seeds_s3_runs.txt ] && $BIN v5sweep $COMMON --runs-file runs/v73/seeds_s3_runs.txt --tau-max 86999.999999 --out runs/v73/seeds_s3.jsonl
python analysis/v73_stage.py runs/v73/seeds_s3.jsonl runs/v73/seeds_s4_runs.txt
echo "all stages done"
