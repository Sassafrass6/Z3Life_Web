#!/bin/bash
# Noise vs starting grid at w = (0.4485, 0.1160, 0.4355), v7.4, alpha 0.70, L 256, same stop rules as the dense map.
# 32 starting grids x 32 noise streams: seed s uses grid s/32 and its own noise (--grid-div 32).
BIN=target/release/lifecid
OUT=${OUT:-D:/TriLife/runs/chaos/split_p1.jsonl}
$BIN v5sweep --rule v7.4 --alphas 0.7 --l 256 --snaps 0 --late-snaps 0 --bins 40 --est lz77 \
  --settle-window 100 --settle-frac 0.001 --stop-mono --stop-caged 100 --caged-reach 1 \
  --weights 0.4485,0.1160,0.4355 --seeds 0..1024 --grid-div 32 --tau-max 56000 --out $OUT
