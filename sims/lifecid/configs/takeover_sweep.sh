#!/bin/sh
# Y/B takeover times against the b/y weights, TriLife v7.4 (decay 0), alpha = 0.70, L = 1024.
# Start: two straight walls on the torus (--init-halves): live cells (density 0.4) left half Y (A), right half B.
# Every run stops at a monoculture (--stop-mono, checked every step) or at the cap. Takeover time = the loser's
# last_seen_tau / alpha_eff (A = index 0, B = index 1 of last_seen_tau); with two walls the front speed is
# v = L / (4 T). Same seeds at every weight, so every point starts from the same boards.
#
# In a Y/B-only board the weights act only through
#   births:  mixed-parent births go to the higher count x weight; with r = w_B / w_Y the outcome is fixed in
#            three bands, f = w_B / (w_Y + w_B) < 1/3 (Y wins), 1/3-2/3 (majority), > 2/3 (B wins), ties at 1/3, 2/3;
#   attacks: Y converts B (3+ Y neighbours) to G with p_Y = w_Y / max(w); B has no attack on Y (it attacks R).
#   (P liquid / cannibal at w_B > 1/3 never acts: no P forms without R.)
# So the time is a step function of the ratio, and the slow, near-neutral regime is the majority band.
#
# sweep 1 (ratio): R = 0 edge, w = (1 - f, f, 0); dense around the band edges f = 1/3 and 2/3 (exact ties included)
#                  and through f = 0.5-2/3 where p_Y = (1 - f) / f falls from 1 to 0.5.
# sweep 2 (attack): majority band at w_Y = w_B = x, w_R = 1 - 2x (x <= 1/3), so p_Y = x / (1 - 2x) from 1 down to 0;
#                  the approach to the neutral point p_Y = 0, where neither side has an advantage.
# Pilot (L 256, 4 seeds, scratch): Y-vote T ~ 220, B-vote T ~ 215, majority p_Y = 1 T ~ 3100, majority p_Y < 1 mostly
# unfinished at 30000; L 1024 check: 740, 780, 10950 steps (fronts ~0.35, 0.33, 0.023 cells/step).
set -e
BIN=${BIN:-./target/release/lifecid.exe}
A=0.7
D=${D:-D:/TriLife/runs/takeover}
SEEDS=${SEEDS:-8}
CAP=${CAP:-100000}                                   # steps
mkdir -p $D
python - "$D" <<'PY'
import sys
d = sys.argv[1]
f1 = [0, 0.1, 0.2, 0.3, 0.32, 1/3, 0.34, 0.36, 0.4, 0.45, 0.5, 0.52, 0.54, 0.56, 0.58, 0.6, 0.62, 0.64, 0.65, 0.66,
      2/3, 0.67, 0.68, 0.7, 0.8, 0.9, 1.0]
with open(f"{d}/ratio_weights.txt", "w") as fh:
    for f in f1:
        fh.write(f"{1 - f!r},{f!r},0.0\n")
p2 = [1, 0.8, 0.6, 0.5, 0.4, 0.3, 0.2, 0.15, 0.1, 0.07, 0.05, 0.03, 0.02, 0.01, 0]
with open(f"{d}/attack_weights.txt", "w") as fh:
    for p in p2:
        x = p / (1 + 2 * p)                            # p_Y = x / (1 - 2x)
        fh.write(f"{x!r},{x!r},{1 - 2 * x!r}\n")
PY
COMMON="--rule v7.4 --alphas $A --seeds $SEEDS --l 1024 --tau-max $(python -c "print($CAP*$A-1e-6)") --snaps 0 --late-snaps 0 --bins 120 --no-shuffle --init-halves --stop-mono"
$BIN v5sweep $COMMON --est '' --weights-file $D/ratio_weights.txt --out $D/ratio.jsonl
$BIN v5sweep $COMMON --est '' --weights-file $D/attack_weights.txt --out $D/attack.jsonl
echo "takeover sweeps done"
