# TriLife v11: rules

v11 is v9 (the v8 symmetry-lab rules plus the colour palettes, [RULES_v9.md](RULES_v9.md)) with one change: **α is the birth probability, not the update probability.**

## What α does

| | v9 (and every earlier version) | v11 |
|---|---|---|
| Which cells apply the rule each step | each cell with probability α | every cell, every step |
| Birth (empty cell with exactly 3 live neighbours) | happens if the cell is selected (α) | happens with probability α |
| Life death, attacks, pincer, cannibalism, conversions, reversions, product death, decay | happen only if the cell is selected (α) | happen every step |
| Time | τ = α × steps | τ = steps |

The slider is labelled **Birth rate α** in v11.

## What the weights do

Unchanged from v9:

- **Births:** the weights decide which species is born (the weighted parent vote, ties broken at random). They do not change how often births happen; that is α alone.
- **Attacks:** A's attack, B's attack and C's pincer succeed with p_S = w_S / max(w).
- **Cannibalism:** succeeds with ramp(w_S), so only where w_S > 1/3.
- **Decay:** δ × (1 − ramp(w)) per step, for the families whose decay switch is on. In v11 this applies every step rather than per update, so the same δ removes cells α⁻¹ times faster than in v9 when measured in steps.

The pick among several qualifying conversions is still random with equal chances.

## Checks

- At α = 1 nothing is gated, and v11 reproduces v9 bit for bit (every lab preset, three weight points).
- One step at α = 0.2 from a random grid: 21% of possible births happen (v9: 20%), and 100% of Life deaths (v9: 21%).
- At α = 0.2 and w = (0.1, 0.6, 0.3), 17.8% of B cells under A's attack turn G (p_A = 0.167).
