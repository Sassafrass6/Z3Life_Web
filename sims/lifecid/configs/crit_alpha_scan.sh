#!/bin/bash
# Criticality search at w=(0.1277,0.6842,0.1881) (p = 0.187,1,0.275): alpha scan 0.70..1.00, sizes 128..1024, v7.4.
BIN=target/release/lifecid
D=D:/TriLife/runs/crit
W="0.1277,0.6842,0.1881"
A=$(python -c "print(','.join(f'{0.70+0.02*i:.2f}' for i in range(16)))"),0.99
C="--rule v7.4 --alphas $A --snaps 60 --late-snaps 20 --bins 40 --est lz77 --settle-window 100 --settle-frac 0.001 --stop-mono --weights $W --tau-max 20000"
for spec in 128:64 256:64 512:32 1024:16; do
  L=${spec%:*}; N=${spec#*:}
  $BIN v5sweep $C --l $L --seeds 0..$N --out $D/scan_L$L.jsonl 2>&1 | tail -1
done
