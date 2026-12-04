#!/bin/bash
# Y/B surface tension, suggestion 2 (user, 2026-12-04): two straight walls (left half Y, right half B: --init-halves) on a
# periodic L 1024 board (user: use 1024; an L 512 start was stopped, partial in walls_L512_partial); track the wall heights h(x, t) for the capillary-wave spectrum <|h_q|^2> ~ T_eff/(sigma q^2) and
# the mode relaxation rate ~ mu sigma q^2 (compare with mu sigma from shrinking droplets). v7.4, decay 0, alpha 0.70,
# density 0.4, 16 seeds, 5 000 steps, a full frame every ~20 steps. Three fields:
#   (0.028260, 0.029747, 0.941993)  p_Y = 0.03 on the w_Y/w_B = 0.95 line: the zero-field end
#   (0.236842, 0.263158, 0.5)       the weakest-drift point of the alpha 0.70 Y/B search
#   (0.316081, 0.332717, 0.351201)  p_Y = 0.9: the strongest field on the line
BIN=target/release/lifecid
D=D:/TriLife/runs/yb_ising/walls
for W in 0.028260,0.029747,0.941993 0.236842,0.263158,0.5 0.316081,0.332717,0.351201; do
  tag=$(echo $W | tr ',' '_'); mkdir -p $D/frames_$tag
  $BIN v5sweep --rule v7.4 --alphas 0.7 --tau-max 3500 --weights $W --l 1024 --seeds 0..16 --init-halves \
    --snaps 10 --late-snaps 250 --late-from 0.004 --bins 40 --est lz77 --no-shuffle --act-every 10 \
    --save-all-frames --save-frames $D/frames_$tag --out $D/walls_$tag.jsonl 2>&1 | tail -1
done
