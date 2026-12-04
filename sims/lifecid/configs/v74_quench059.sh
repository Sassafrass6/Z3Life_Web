#!/bin/sh
# TriLife v7.4 (decay 0), alpha = 0.59: weight quench requested 2026-12-02.
#   start at w = (0.366, 0.456, 0.178); switch to w = (0.23, 0.52, 0.25) at 620 steps (tau = 0.59*620 = 365.8),
#   jittered per seed by U(-20, +20) in tau; then run to a 50000-step cap (or freeze / quiet / monoculture,
#   held until after the switch). 16 seeds, L = 256.
# Control: the same seeds started directly at the final weights.
set -e
BIN=${BIN:-./target-v74/release/lifecid.exe}
A=0.59
D=runs/v74
tau() { python -c "print($1*$A - 1e-6)"; }
COMMON="--rule v7.4 --alphas $A --l 256 --seeds 16 --tau-max $(tau 50000) --snaps 16 --late-snaps 0 --bins 40 --est lz77,ctx4,ctx12 --settle-window 100 --settle-frac 0.001 --stop-mono"
$BIN v5sweep $COMMON --weights 0.366,0.456,0.178 --switch-to 0.23,0.52,0.25 --switch-tau $(python -c "print(620*$A)") --switch-jitter 20 --save-all-frames --out $D/quench059.jsonl
$BIN v5sweep $COMMON --weights 0.23,0.52,0.25 --save-all-frames --out $D/quench059_control.jsonl
echo "quench done"
