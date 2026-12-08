#!/bin/sh
# TriLife v7.4, seed 16, L 256: run along a path in (weights, alpha), every frame saved (v5path, CPU, bit-identical to GPU).
#   alpha(t) = Boltzmann sigmoid, shifted so alpha(0) = 0, levelling at AMAX: 0.6 * (s(t) - s(0)) / (1 - s(0)),
#              s(t) = 1 / (1 + exp(-(t - T0)/TAU)), T0 = 5, TAU = 2 (tentative; designed with the user 2026-12-07)
#   weights:   frames 1-5 at the triple point (1/3, 1/3, 1/3); later stages to be added with --wsched
# Seed 16 = the sched059b seed (same initial grid and noise key). Replaying with more steps reproduces frames 0-5 exactly.
set -e
BIN=${BIN:-./target-path/release/lifecid.exe}
$BIN v5path --rule v7.4 --seed 16 --l 256 --steps 5 --alpha sigmoid:0.6,5,2 --w 1,1,1 --out D:/TriLife/frames/v74_path_s16
