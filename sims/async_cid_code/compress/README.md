# Other compressors: LZ77 vs general-purpose vs context models

Snapshots regenerated with the original seeds (bit-identical: CID values match
the stored runs to 5 decimals), then coded by seven static estimators and a
space-time context model. All are code lengths, i.e. upper bounds on entropy.

| File | What it does |
|---|---|
| `compressors.py` | LZ77 (ours), zlib, bz2, lzma (xz -9e), 2D context models ctx4/8/12 (adaptive KT, exact code length from context counts), space-time model st9 (3x3 previous-frame context) |
| `gen_snapshots.py` | Elementary rules (as `eca_cid.py`) and Seeds at α = 0.391-0.44 (as `run_seeds.decay_job`, seed 0, L = 512) |
| `run_compare.py` | All estimators on every frame (+ site-shuffled copies) -> `compare.json` |
| `analyze_compare.py` | Tables, `fig_compressors.png`, `compare_summary.json` |

Validation: on Bernoulli(0.05) ctx4 gives 0.286 bits/site (h = 0.286) and on a
Markov chain 0.140 (h = 0.141); general-purpose coders overshoot by 25-40%
before normalisation by fair-coin data (K = 1 for random).

## Results

**Elementary rules** (K; window = 256 x 256 space-time, Hilbert scan for LZ-type
coders, raster rows = time for context models):

| Rule | row LZ77 | row ctx12 | window LZ77 | window lzma | window ctx8 | row given previous row (bits/site) |
|---|---|---|---|---|---|---|
| 30 | 1.001 | 1.003 | 0.864 | 0.763 | 0.033 | 0.0017 |
| 90 | 0.999 | 0.999 | 0.945 | 0.927 | 0.042 | 0.0017 |
| 110 | 0.123 | 0.098 | 0.244 | 0.225 | 0.017 | 0.0017 |
| 54 | 0.485 | 0.429 | 0.458 | 0.420 | 0.020 | 0.0017 |
| 184 | 0.061 | 0.048 | 0.042 | 0.056 | 0.004 | 0.0012 |

The context model's template includes the cells of the previous time row, so it
learns the rule: Rule 30 and 90 space-time drops from 0.86/0.95 to 0.03/0.04.
Coding a row given the previous row costs only the learning overhead (0.002
bits/site) for every deterministic rule. Single Rule 30 rows stay incompressible
under every estimator, as they must.

**Seeds, steady state (last 3 frames):** ctx12 is the tightest bound at every α
(e.g. K = 0.052 vs LZ77 0.075 at α = 0.395). R = K/K(site-shuffled) falls
monotonically toward α_c for every estimator (0.62-0.74 at α = 0.395, 0.87-0.95 at
α = 0.44), so the static signature of the transition does not depend on the coder;
its depth does.

**Dynamical entropy (exact check):** given the previous 3x3 neighbourhood, an
unstable cell changes with probability α and a stable one never does, so the
true rate is χ h2(α) bits/cell. The space-time model gives 1.01-1.22 times that
(mean 1.04 over 98 frame pairs), never below; the excess is the cost of learning
2^9 contexts and grows when few cells are unstable. Adding 4 causal neighbours
from the new frame makes it worse (1.15x): given the previous frame the new
cells are independent.

**Decay at α = 0.395 ≈ α_c (seed 0, t = 100-15000):** density and activity decay
as t^-0.49. K decays as t^-0.41 (LZ77, zlib, lzma), t^-0.45 (bz2), t^-0.44 to
t^-0.46 (context models): the context models track the order parameter more
closely than LZ-type coders.

Caveat: the last frame of each Seeds run has no following step; it is excluded
from the dynamical checks (an earlier pass paired it with itself).

---

# Asynchronous Life-like rules (`run_async_rules.py`, `analyze_async_rules.py`)

The original runs were repeated with their original seeds at L = 256, and the
densities match the stored runs exactly. The runs cover:
- Life: 19 α values × 3 seeds, 40,000 steps.
- HighLife, 2x2, Day & Night: the fine sweeps, 10,000 updates per cell.
- Morley, Maze, Anneal: the coarse scan, 13 α values, 20,000 steps.

At each recorded time the frame was coded by every estimator, along with a
site-shuffled copy and the space-time model. For runs that froze, the frozen
configuration itself is recorded. "Late" in the table means the mean of the
last 3 frames, or the frozen frame for runs that froze.

| Rule | Late-time R, LZ77 | Late-time R, ctx12 | What the context model adds |
|---|---|---|---|
| Life | 0.735 (α = 0.906) → 0.68–0.695 frozen | 0.571 → **0.407 ± 0.002**, the same for every α > α_c | The step at α_c is 3× larger (0.16 vs 0.055). The frozen debris is equally ordered for every α. |
| HighLife | 0.70 → 0.68–0.70 | 0.52–0.54 → 0.400–0.407 | Same picture as Life. Runs that froze at α = 0.955 drop to the frozen value. |
| 2x2 | minimum 0.880 at α = 0.24, then rises to 0.92 | falls monotonically, then is flat at 0.76 for α ≥ 0.255 | The LZ77 minimum is an artifact of the estimator at low density. The crossover shows up as a kink. |
| Day & Night | 0.12–0.16, noisy | 0.06–0.09, noisy | No feature (as with LZ77) |
| Morley | 0.57–0.64, noisy | 0.45–0.50, slowly rising with α | Little |
| Maze | 0.93–0.95, flat | **0.80 → 0.73** as α goes 0.1 → 1 | The maze becomes steadily more regular as α rises. LZ77 does not see this. |
| Anneal | — | — | Most runs freeze into a single domain by the end, so late R is not meaningful there. |

**Exact dynamical check.** Given the previous frame, a cell changes with
probability α exactly when it is unstable. The true rate is therefore χ·h2(α)
for every rule.
- Over 1,809 frames with at least 500 unstable cells and α < 1, the
  space-time model was **never below the exact rate**.
- Its excess is 0.80–0.91 (median per rule) of the KT learning-cost bound,
  Σ_c(½ log2 n_c + 1)/N. Subtracting that bound brings the ratio to
  0.85–0.97, which brackets the exact value.
- Adding causal neighbours from the new frame makes it worse (1.2–2.3×).

**Decay at the transition.** The table gives exponents of t_eff^−x, fitted
from t_eff = 30 to the end of the run.

| Run | χ | ρ | LZ-type | ctx12 |
|---|---|---|---|---|
| Life α = 0.909, 3 seeds | 0.34–0.52 | 0.23–0.29 | 0.17–0.23 | 0.23–0.30 |
| Life α = 0.912, 3 seeds | 0.43–0.54 | 0.27–0.31 | 0.20–0.24 | 0.27–0.32 |
| HighLife α = 0.96 / 0.965 | 0.56 / 0.64 | 0.36 / 0.40 | 0.27–0.31 | 0.36 / 0.40 |
| Day & Night α = 0.32 / 0.34 | 0.74 / 0.69 | ~0 | 0.31–0.34 | 0.43 / 0.44 |
| 2x2 α = 0.245 | 0.33 | 0.23 | 0.13–0.15 | 0.18 |

For Life and HighLife the ctx12 exponent equals the density exponent run by
run, to within ±0.006. The compressed size per live cell is therefore constant
in time. Static K is a density-like observable, not an activity-like one.
LZ-type coders fall about 25% short. In Day & Night, ctx12 (0.44) is closer
than LZ77 (0.33) to the t^−1/2 expected for the wall density under
curvature-driven coarsening.

`async_rules_compare_v1.jsonl` is the first pass, kept for the record. It used
pre-freeze frames as "late" and had Life seed 0 only.
