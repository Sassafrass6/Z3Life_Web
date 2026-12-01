# α-asynchronous versions of other Life-like rules

The same α-asynchronous updating as for Life (each cell applies the rule
with probability α per step), applied to the seven other rules from the
synchronous study. Time is measured in **updates per cell** (α × steps), so
low-α runs aren't penalized by a slower clock.

| File | What it does |
|---|---|
| `async_rules.py` | α-asynchronous step for any B/S rule |
| `scan_rules.py` | Coarse scan: 7 rules × 13 α (0.1–1.0), L = 256, 20,000 steps |
| `refine_rules.py`, `refine_extra.py` | Fine sweeps around each transition, 10,000 updates per cell, L = 256 (3–9 runs per α) and 128 (3 runs) |
| `analyze_rules_async.py` | `fig_async_rules.png`, `fig_async_rules_snapshots.png`, `async_rules_summary.json` |

## Coarse scan: which rules have an asynchrony-induced transition

| Rule | Behaviour | Transition |
|---|---|---|
| HighLife B36/S23 | Like Life: active below α_c, frozen still lifes above | **α_c ≈ 0.961** |
| Seeds B2/S | Inverted: dies out below α_c, chaotic above | **α_c ≈ 0.392** |
| 2x2 B36/S125 | Inverted: dense and active below, nearly frozen above (never fully absorbed) | **crossover at α ≈ 0.245** |
| Day & Night B3678/S34678 | Domain walls freeze at low α, keep moving (coarsening) at high α | **wall freezing at α ≈ 0.32–0.38, strongly size-dependent** |
| Morley B368/S245 | Freezes for every α < 1 | none |
| Maze B3/S12345 | Freezes into the maze for every α < 1, within ~20–150 updates per cell | none |
| Anneal B4678/S35678 | Coarsens at every α; only the speed changes | none |

## Fine sweeps (L = 256 unless noted)

| Rule | α_c (L = 256 / 128) | β | δ near α_c | τ peak: active fraction / CID | τ(CID)/τ(active), mean | Static CID ratio at α_c |
|---|---|---|---|---|---|---|
| Life (earlier) | 0.911 / — | 0.61–0.65 | 0.40–0.60 (bracket) | at α_c / at α_c | 1.00 | kink |
| HighLife | 0.961 / 0.963 | 0.67–1.19 (unstable) | 0.47 | 0.955 / 0.960 | 1.19 | kink, flat beyond |
| Seeds | 0.3925 / 0.405 | 0.77–1.34 (unstable) | 0.61 at 0.391 (just below α_c) | 0.391 / 0.391 | 1.29 | sharp minimum (0.62) |
| 2x2 | 0.245 (τ peak; no absorption) | — | — | 0.245 / 0.245 | 1.14 | sharp minimum (0.87), both sizes |
| Day & Night | 0.315 / 0.375 | 0.40–0.49 | 0.79 | 0.38 / 0.45 (edge) | 1.58 | no clear feature |
| DP reference | | 0.583 | 0.451 | | | |

β is fitted with α_c shifted by −0.005 / 0 / +0.005; the spread is the α_c
uncertainty.

### Rule by rule

* **HighLife** behaves like Life, with a higher threshold (0.961 vs 0.911).
  The critical decay δ = 0.47 is close to directed percolation's 0.451. β
  can't be pinned down: survival near α_c is a coin flip even with 9 runs per
  α (6/9, 5/9, 3/9, 4/9 at α = 0.955–0.97).
* **Seeds** has an inverted transition: asynchrony *rescues* it. The
  synchronous rule is chaotic, but with too little updating every live cell
  eventually dies. Survival jumps from 0/6 at α = 0.391 to 6/6 at 0.394, and
  the active fraction then rises continuously (0.017 at 0.394, 0.063 at 0.40,
  0.15 at 0.42), so the transition is sharp but continuous. Directed
  percolation would be the default expectation, but β isn't pinned down well
  enough to confirm it. CID marks this transition most clearly of all: both
  relaxation times peak at 0.391, and CID/CID(shuffled) drops to a sharp
  minimum of 0.62 at α_c, from ~0.99 deep in the chaotic phase.
* **2x2** also has an inverted change: dense and active at α ≤ 0.2, nearly
  frozen at α ≥ 0.27, with the active fraction falling about 1000-fold between
  0.18 and 0.30. No board fully froze within 10,000 updates per cell, so it is
  not (yet) an absorbing-state transition. It could be a sharp crossover, or a
  transition into a state with very rare activity. Even so, relaxation times
  of both the active fraction and CID peak sharply at α = 0.245, and the CID
  ratio has a pronounced minimum there at both sizes.
* **Day & Night** is a different kind of transition. Below α ≈ 0.32 the
  domain walls become smooth and freeze (no active cells, mixed density).
  Above it they stay rough and keep coarsening. The threshold moves from 0.315
  (L = 256) to 0.375 (L = 128), so it is strongly size-dependent; smaller
  boards freeze more easily. Its "active fraction" is wall activity that
  decays as domains grow, so it has no steady state. The exponents fitted
  here therefore don't have the usual meaning. CID doesn't mark it:
  relaxation times don't peak at the transition and the CID ratio is noisy.
* **Morley, Maze, Anneal:** no transition. Morley and Maze freeze at every
  α < 1, Maze into the same maze (CID ratio 0.93–0.95 at all α). Anneal
  coarsens at every α.

## What CID shows across rules

* For the three absorbing-type transitions (HighLife, Seeds, and Life itself)
  and the 2x2 crossover, CID relaxation times peak where the active fraction's
  do, with τ(CID)/τ(active) = 1.0–1.3.
* The static CID ratio marks the transition in every one of those four:
  a kink for Life and HighLife, a sharp minimum for Seeds and 2x2. That's
  stronger than for Life, where it was only a kink.
* For the Day & Night wall-freezing transition, CID shows nothing clear:
  τ(CID)/τ(active) = 1.6, with no peak at the transition and no static feature.

## Caveats

* Only 3 runs per α at L = 128 (3–9 at L = 256); survival fractions near
  α_c are coarse, and β is not reliable for HighLife or Seeds.
* 10,000 updates per cell may be too short near α_c (critical slowing down),
  especially for 2x2, where the absorbing question stays open.
* Day & Night's threshold shifts by 0.06 between L = 128 and 256; larger
  boards are needed before quoting a value.
* As far as I could find, the transitions in HighLife, Seeds, 2x2 and Day &
  Night under α-asynchrony haven't been reported before. Fatès (2010) lists
  asynchrony-induced transitions in several threshold variants of Life
  without critical values, and Reia & Kinouchi (2015) studied fully
  asynchronous updating across many rules, measuring density only. A proper
  literature check is still worth doing before relying on that.
