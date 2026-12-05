#!/bin/bash
# Lifetime of the Y gas at the centre point w = (1/3, 1/3, 1/3) (user, 2026-12-04). v7.4, decay 0, even Y/B/R start.
# Two events per run: G lost (last G cell gone; read from last_seen_tau, the run keeps going - no --stop-mono) and
# death (board frozen: absorbed, or the quiet stop settle 100 / 0.001). Survival curves of both give tau(L);
# ln tau against L^2 (active phase) or log tau against log L (critical) classifies the gas.
# Estimators off (--est empty): the Hilbert scan needs L = 2^m. L : seeds : steps (SPECS overrides). 256 seeds up to L 96, 128 from L 112. No frames; activity every 100 steps.
BIN=target/release/lifecid
W=0.333333,0.333333,0.333334
D=D:/TriLife/runs/crit/centre_life
mkdir -p $D
for spec in ${SPECS:-48:256:1000000 64:256:1000000 80:256:1000000 96:256:1000000 112:128:500000 128:128:500000 160:128:300000 192:128:200000}; do
  IFS=: read L N S <<< "$spec"
  for A in 0.9 0.99 0.9999; do
    T=$(python -c "print($S*$A)")
    $BIN v5sweep --rule v7.4 --alphas $A --tau-max $T --weights $W --l $L --seeds 0..$N --snaps 0 --late-snaps 0 --est '' \
      --no-shuffle --settle-window 100 --settle-frac 0.001 --act-every 100 --out $D/L${L}_a$A.jsonl 2>&1 | tail -1
    echo "L$L a$A done $(date +%H:%M)"
  done
done
echo "centre lifetime done"
