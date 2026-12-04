#!/bin/sh
# TriLife v7.4 (decay 0), alpha = 0.59: three-stage weight schedule requested 2026-12-02 (second schedule, new seeds 16-31).
#   stage 1: w = (0.293, 0.484, 0.223) for 100 +- 20 steps
#   stage 2: w = (0.322, 0.587, 0.091) for 1400 +- 200 steps
#   stage 3: w = (1/3, 1/3, 1/3) for at least 50000 steps (cap 51720 total = 100+20+1400+200+50000)
#   durations jittered per seed and stage, uniform, whole steps. Frozen/quiet stops held until stage 3.
# Control: the same seeds started directly at the stage-3 weights. 16 seeds (16-31), L = 256, every snapshot frame saved.
set -e
BIN=${BIN:-./target-v74/release/lifecid.exe}
A=0.59
D=runs/v74
tau() { python -c "print($1*$A - 1e-6)"; }
COMMON="--rule v7.4 --alphas $A --l 256 --seeds 16..32 --tau-max $(tau 51720) --snaps 18 --late-snaps 0 --bins 44 --est lz77,ctx4,ctx12 --settle-window 100 --settle-frac 0.001 --stop-mono --save-all-frames"
$BIN v5sweep $COMMON --weights 0.293,0.484,0.223 --schedule "100:20>0.322,0.587,0.091;1400:200>0.3333333333333333,0.3333333333333333,0.3333333333333333" --out $D/sched059b.jsonl
$BIN v5sweep $COMMON --weights 0.3333333333333333,0.3333333333333333,0.3333333333333333 --out $D/sched059b_control.jsonl
echo "schedule done"
