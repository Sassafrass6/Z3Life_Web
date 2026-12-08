#!/bin/bash
# Redo of the activity half of configs/perimeter_sigma_c.sh WITHOUT --stop-mono (2026-12-07): on the edges most runs
# collapse to one species, which is plain async Life and can stay active; --stop-mono halted 999/1680 runs at ~80 steps.
# Same points (D:/TriLife/runs/perimeter_sigma_c/pts.txt), alphas, L 1024, 8 seeds, tau-max 20000, quiet stop kept.
BIN=target/release/lifecid
D=D:/TriLife/runs/perimeter_sigma_c
F=D:/TriLife/frames/perimeter_sigma_c_nomono
mkdir -p $F
A=$(python -c "print(','.join(f'{1.0-0.05*i:.2f}' for i in range(7)))")
echo "start $(date) alphas $A"
$BIN v5sweep --rule v7.4 --weights-file $D/pts.txt --alphas $A --seeds 8 --l 1024 --tau-max 20000 --snaps 0 --late-snaps 0 \
  --bins 40 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 --save-final \
  --save-frames $F --out $D/activity_nomono_L1024.jsonl 2>&1 | grep -v 'batch of' | tail -5
echo "done $(date)"
