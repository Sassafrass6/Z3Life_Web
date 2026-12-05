#!/bin/bash
# Whole-rule classification, step 1 (user, 2026-12-05): damage spreading over the weight triangle.
# v7.4, decay 0, density 0.4 even Y/B/R start; triangle grid 0.1 (66 points), 16 seeds, L 256;
# 2,000 burn-in steps, one cell flipped (half live -> empty, half empty-next-to-live -> live), then 20,000 steps,
# twins compared every 20 steps. Reference: plain asynchronous Life (A only), 64 seeds.
# usage: ALPHAS="0.99" bash configs/damage_map.sh
BIN=target/release/lifecid
D=D:/TriLife/runs/damage
mkdir -p $D
for A in ${ALPHAS:-0.99}; do
  $BIN v5damage --rule v7.4 --triangle 10 --alphas $A --seeds 0..16 --l 256 --burn 2000 --steps 20000 --every 20 \
    --out $D/map_a$A.jsonl 2>&1 | tail -1
  $BIN v5damage --rule v7.4 --weights 1,0,0 --init-species A --alphas $A --seeds 0..64 --l 256 --burn 2000 --steps 20000 --every 20 \
    --out $D/life_a$A.jsonl 2>&1 | tail -1
  echo "damage a$A done $(date +%H:%M)"
done
