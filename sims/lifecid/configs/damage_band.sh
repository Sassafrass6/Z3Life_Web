#!/bin/bash
# Damage spreading at the Y+B-gas band centre w = (0.125, 0.175, 0.7) (user, 2026-12-06): is the alpha = 1 gas chaotic?
# alpha 1.0, 0.97, 0.93 (0.93 sits in the frozen window: control). v7.4, decay 0, burn-in 2,000 steps, one flipped cell,
# shared noise, 5,000 steps after the flip, twins compared every 10 steps, L 512 and 1024, 16 seeds.
# PT=Y runs the Y-gas band centre (0.175, 0.125, 0.7) instead, to band_Ygas_L<L>.jsonl (user, 2026-12-06).
BIN=target/release/lifecid
D=D:/TriLife/runs/damage
mkdir -p $D
echo "start $(date)"
if [ "$PT" = Y ]; then W=0.175,0.125,0.7; TAG=band_Ygas; else W=0.125,0.175,0.7; TAG=band; fi
for L in ${LS:-512 1024}; do
  $BIN v5damage --rule v7.4 --weights $W --alphas 1.0,0.97,0.93 --seeds 0..16 --l $L --burn 2000 --steps 5000 \
    --every 10 --out $D/${TAG}_L$L.jsonl 2>&1 | tail -1
  echo "L $L done $(date)"
done
