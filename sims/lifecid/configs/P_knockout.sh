#!/bin/bash
# What sets the ~200-cell length at point P = (0.1277, 0.6842, 0.1881)? (user, 2026-12-06)
# Knock-out at fixed weights (the birth vote unchanged): Y's attack success p_Y in {0.05, 0.1, 0.19 (as at P), 0.4, 1}
# via --attack-p (p_B = 1 and p_R = 0.2749 as at P), cannibalism on (lab:011,001,010,010 = v7.4, checked identical)
# or off (lab:011,001,010,000), alpha 0.95 and 1. L 2048, seeds 0..2, tau-max 4000 (P freezes by ~1,100 steps),
# 12 log-spaced snapshots (densities only) and the final board, saved to D:/TriLife/frames/P_knockout.
# One output file per (cannibalism, p_Y): resume would otherwise skip runs that differ only in --attack-p.
BIN=target/release/lifecid
D=D:/TriLife/runs/crit/P_knockout
F=D:/TriLife/frames/P_knockout
W="0.1277,0.6842,0.1881"
PR=0.27491961414790994
mkdir -p $D $F
echo "start $(date)"
for CAN in 010 000; do
  for PY in 0.05 0.1 0.18664133294358376 0.4 1; do
    $BIN v5sweep --rule lab:011,001,010,$CAN --attack-p $PY,1,$PR --weights $W --alphas 0.95,1.0 --seeds 0..2 --l 2048 \
      --tau-max 4000 --snaps 12 --late-snaps 0 --bins 30 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 \
      --stop-mono --save-final --save-frames $F/can${CAN}_pY${PY:0:4} --out $D/can${CAN}_pY${PY:0:4}.jsonl 2>&1 | grep -v 'batch of'
  done
done
echo "done $(date)"
# Added after the first pass: every attack deterministic (p = 1, 1, 1), alpha 1, cannibalism on and off.
for CAN in 010 000; do
  $BIN v5sweep --rule lab:011,001,010,$CAN --attack-p 1,1,1 --weights $W --alphas 1.0 --seeds 0..2 --l 2048 --tau-max 4000 \
    --snaps 12 --late-snaps 0 --bins 30 --est '' --no-shuffle --settle-window 100 --settle-frac 0.001 --stop-mono --save-final \
    --save-frames $F/can${CAN}_all1 --out $D/can${CAN}_all1.jsonl 2>&1 | grep -v 'batch of'
done
