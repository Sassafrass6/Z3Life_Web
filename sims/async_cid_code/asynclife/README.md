# Asynchronous Game of Life: an absorbing-state transition seen by every metric

Each step, every cell independently applies the Life rule with probability α
(α = 1 is ordinary Life). Uses `cid.py` (DK kit), `life.py` (Life folder) and
`run_structure.py` (coarsening folder) for S(k) and C(r).

| File | What it does |
|---|---|
| `asynclife.py` | Asynchronous step; active cells = cells the rule would change |
| `find_alpha_c.py` | First scan: active fraction vs time near the transition (L = 512) |
| `run_async.py` | Main sweep: 19 α × L = 128 (4 runs), 256 (3), 512 (1), up to 40,000 steps; active fraction, density, CID, shuffled CID, S(k), C(r); debris decomposition for absorbed runs |
| `run_fluct.py` | Steady-state fluctuations at L = 256 (7 α in the active phase, 200,000 steps each); activity-field S(k) |
| `analyze_async.py` | `fig_async_overview.png`, `fig_async_structure.png`, `fig_async_snapshots.png`, `async_summary.json` |

```bash
python run_async.py      # ~23 min on 2 cores (part B there is superseded by run_fluct.py)
python run_fluct.py      # ~12 min
python analyze_async.py
```

## The two phases

* **α < α_c (active):** patches of persistent activity drifting among still
  lifes. At these α it doesn't look like a labyrinth. The active fraction
  decreases continuously to zero at α_c.
* **α_c < α < 1 (absorbing):** activity dies out and the board freezes into
  still lifes only. Asynchronous updating destroys oscillators, so unlike
  ordinary Life ash there are no blinkers. α = 1 is a special point where
  blinkers survive.

## Critical point

**α_c = 0.911 ± 0.0015.** At L = 512 the single board survives at 0.909 and
dies at 0.912. Fits of the active fraction with α_c free give 0.9115
(L = 256) and 0.9135 (L = 512). All exponent fits below are repeated at
α_c = 0.9100 / 0.9115 / 0.9130, so the α_c uncertainty shows as a
systematic range.

## Exponents, by metric (2+1-dimensional directed percolation in the last column)

| Quantity | Measured (α_c = 0.9100 / 0.9115 / 0.9130) | DP |
|---|---|---|
| β, steady active fraction, L = 256 | 0.55 / 0.61 / 0.67 | 0.583 |
| β, L = 512 | 0.51 / 0.65 / 0.75 | 0.583 |
| ν∥, steady-state autocorrelation of active fraction (L = 256) | 1.05 / 1.20 / 1.33 | 1.295 |
| ν∥, steady-state autocorrelation of CID (128² window) | 0.93 / 1.05 / 1.16 | 1.295 |
| ν⊥, activity-field correlation length (Ornstein–Zernike fit) | 0.47 / 0.54 / 0.60 | 0.733 |
| δ, active fraction at α = 0.909 / 0.912 (brackets α_c) | 0.40 / 0.60 | 0.451 |
| "ν∥" from relaxation fits after a quench, active side | 0.5–0.8 (all three: active fraction, density, CID) | 1.295 |

* β, ν∥ (from the active fraction) and δ are **consistent with directed
  percolation** within the α_c uncertainty, as expected for a transition into
  an absorbing state with no extra symmetry. ν⊥ comes out low. The
  correlation lengths reached (ξ ≈ 6–18 sites) are probably too short for
  the asymptotic regime, and the Ornstein–Zernike form is only approximate.
* **The relaxation-time route used in the paper doesn't give ν∥ here.** Fits
  of A e^(−t/τ) t^(−δ) + y∞ after a quench from a random soup give effective
  exponents of 0.5–0.8 on the active side. On the absorbing side τ rises again
  toward α = 1, where ordinary Life's long transients take over. An earlier
  version of this analysis reported ν∥ ≈ 1.29 from these fits. That was an
  artifact: one fit at α = 0.912 hit its upper bound and dominated a joint
  fit of both sides.

## What CID shows

* **Critical slowing down:** τ(CID) = τ(active fraction) at every α, mean
  ratio 0.995 (range 0.87–1.08). Both peak at α_c. CID locates the transition
  dynamically without being told the order parameter.
* **Steady-state fluctuations:** CID autocorrelation times also diverge
  toward α_c, giving ν∥ = 0.93–1.16, a little below the active-fraction value.
  The CID window is 128², so estimator noise is larger.
* **Static CID:** CID/CID(shuffled) falls steadily through the active phase
  and has a **kink at α_c**: a local minimum at α_c for L = 128 and 256,
  a slope change for L = 512. There is no sharp cusp like the conserved
  lattice gas in the paper. There, the number of absorbing states collapses
  to one at the critical density. Here the active state and the frozen debris
  share the same ingredients (still lifes), so the order changes smoothly.
* **Critical decay:** CID falls as ~t^(−0.19 to −0.24) near α_c, much slower
  than the active fraction (δ ≈ 0.45). CID mixes the vanishing activity with
  the slowly settling still lifes, so its decay isn't δ.
* **Frozen debris (α > α_c):** which-objects order 0.067–0.072,
  where-they-sit and beyond-constellations order zero within ±0.004 (single
  boards). Compare Life ash: 0.064 and 0.003, the latter from traffic lights.
  With blinkers destroyed there are no traffic lights, and the arrangement
  order disappears with them. Census: 55–65% blocks, 14–21% beehives, then
  boats and loaves; blocks become rarer and beehives commoner as α → 1.
* **Occupation-field length** (C(r) = 1/2): peaks at α_c but changes only from
  0.62 to 0.72 sites. The occupation field doesn't carry the critical
  correlations; the activity field does.

## Size checks

* Steady active fraction at L = 256 and 512 agrees within ~10% up to α = 0.906.
  L = 128 boards fall into the absorbing state near α_c (0/4 alive at 0.906),
  and L = 256 does at 0.909 (1/3 alive). That's the usual finite-size
  absorption, so near-critical values come from L = 512 or are excluded.
* Steady-state fluctuations were measured at L = 256, which survived 200,000
  steps at every α used (up to 0.906); a first attempt at L = 128 died near
  α_c.
* CID ratios on the absorbing side drift with L as before (estimator sequence
  length); comparisons are at equal L.
