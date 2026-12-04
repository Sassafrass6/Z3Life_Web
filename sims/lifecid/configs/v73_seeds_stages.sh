#!/bin/sh
# TriLife v7.3 (decay 0), alpha = 0.58, 16-seed rerun: stages 2 and 3. After stage 1 (configs/v73_seeds_stage1.sh,
# cap 25000), every run still moving is rerun to 80000 steps (stage 2), and those still moving then to 150000
# (stage 3). Same seeds and noise, so each stage repeats the earlier steps exactly. Loose stop rule throughout.
# Needs the --runs-file option (target-dev build).
set -e
BIN=${BIN:-./target-dev/release/lifecid.exe}
COMMON="--rule v7.3 --alphas 0.58 --l 256 --snaps 0 --late-snaps 0 --bins 40 --est lz77,ctx4,ctx12 --settle-window 100 --settle-frac 0.001 --stop-mono"
python analysis/v73_stage.py runs/v73/seeds_s1.jsonl runs/v73/seeds_s2_runs.txt
[ -s runs/v73/seeds_s2_runs.txt ] && $BIN v5sweep $COMMON --runs-file runs/v73/seeds_s2_runs.txt --tau-max 46399.999999 --out runs/v73/seeds_s2.jsonl
python analysis/v73_stage.py runs/v73/seeds_s2.jsonl runs/v73/seeds_s3_runs.txt
[ -s runs/v73/seeds_s3_runs.txt ] && $BIN v5sweep $COMMON --runs-file runs/v73/seeds_s3_runs.txt --tau-max 86999.999999 --out runs/v73/seeds_s3.jsonl
python analysis/v73_stage.py runs/v73/seeds_s3.jsonl runs/v73/seeds_s4_runs.txt
echo "all stages done"
