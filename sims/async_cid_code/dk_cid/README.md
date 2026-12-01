# CID on the Domany–Kinzel automaton

A starter kit for computing the computable information density (CID) of
Martiniani, Chaikin & Levine, PRX 9, 011031 (2019), tested on a model with
known answers: the 1+1D Domany–Kinzel cellular automaton on its site directed
percolation (DP) line.

## Files

| File | What it does |
|---|---|
| `cid.py` | Exact unrestricted LZ77 (overlapping longest previous factor) via suffix array + Crochemore–Ilie; code length from Eq. A3; CID with Bernoulli normalization (Eq. C5); shuffled-row null model |
| `dk.py` | Domany–Kinzel simulator (vectorized numpy), DP critical points and exponents |
| `test_cid.py` | Checks: the paper's `abcbabababab` example (6 factors), brute-force LPF on random strings, Bernoulli entropies, speed |
| `run_sweep.py` | Sweeps p along p1 = p2 = p; records density, CID, shuffled CID at log-spaced times |
| `analyze.py` | Fits y(t) = A e^(−t/τ) t^(−δ) + y∞ (the paper's form), fits τ ~ \|p − p_c\|^(−ν∥), makes the figure |
| `autocorr.py` | Active phase: long steady-state runs, autocorrelation of density and CID fluctuations |
| `excess_order.py` | Active phase: CID vs site- and block-shuffled rows, at four system sizes |
| `critical_line.py` | Critical points along the DK line (3 DP points + compact DP), incl. space-time CID |
| `analyze_followups.py` | Figures and `followups.json` for the three follow-ups |

Requires only numpy, scipy, matplotlib.

## Reproduce

```bash
python test_cid.py
python run_sweep.py --side below --rho0 0.5 --out below.npz   # ~4 min on 2 cores
python run_sweep.py --side above --rho0 1.0 --out above.npz   # ~6 min on 2 cores
python analyze.py below.npz above.npz

# follow-ups (~15 min total on 2 cores)
python critical_line.py
python excess_order.py
python autocorr.py --L 2048 --samples 4000 --seeds 8
python analyze_followups.py
```

`cid.py` also has `hilbert_flatten` (2^m × 2^m arrays, e.g. 2D snapshots or
space-time windows) and `block_shuffle`.

Defaults: L = 2^15, t_max = 8×10^4, 4 seeds, |p − p_c| from 0.006 to 0.1.

## First results (L = 32768, 4 seeds)

| | from density | from CID | DP literature |
|---|---|---|---|
| ν∥, absorbing side (p < p_c) | 1.61 ± 0.01 | 1.58 ± 0.01 | 1.734 |
| ν∥, active side (p > p_c) | 1.51 ± 0.48 | 1.30 ± 0.71 | 1.734 |

Errors are bootstrap over seeds only; they don't include systematics.

* **Absorbing side:** CID and density give the same relaxation times at every
  p, as in the paper's Figs. 1(c)–4(c). Both come out ~7% below the literature
  value, by the same amount. That points to corrections to scaling (the closest
  point is only |Δp| = 0.006), not to a CID problem. The free fit there gives
  δ ≈ 0.15 for the density (DP: 0.159).
* **Active side:** weak. Starting from a full row, the density only falls from
  ~0.8 to its steady value, and the CID only moves between ~0.8 and 0.9, so τ
  is poorly constrained. Fixing δ per side tightens the density fit
  (ν∥ ≈ 1.65), but the CID stays noisy. A better active-side estimator is the
  steady-state autocorrelation time of CID fluctuations. Not implemented yet.
* **Spatial order beyond density:** in the active steady state,
  CID / CID(shuffled) falls from 1.00 (p ≥ 0.8) to 0.84 at p − p_c = 0.006.
  Shuffling keeps the density, so this drop is spatial correlation the
  dynamics creates as ξ⊥ grows. It's the same for both initial conditions.
  The raw CID alone mixes this with the density change, so the raw peak near
  p ≈ 0.74 isn't a transition.

## Notes and caveats

* The CID estimator overestimates entropy at low density (Bernoulli p = 0.05:
  CID 0.34 vs H = 0.29 at n = 2^15). The Eq. C5 normalization pins only the
  p = 1/2 point. That's another reason to compare against shuffled rows rather
  than against H(ρ).
* Cost: ~0.06 s per CID at n = 2^15, ~1 s at 2^17 (pure numpy/Python).
* p_c(site DP) = 0.705489 is taken from the literature, not fitted.

## Follow-ups

### 1. Active-side ν∥ from steady-state fluctuations (`fig_autocorr.png`)

L = 2048, 8 seeds, 4000 samples per run spanning ~270 autocorrelation times.

| | ν∥ (p − p_c ≤ 0.05) | ν∥ (all points) |
|---|---|---|
| density | 1.78 ± 0.02 | 1.78 ± 0.02 |
| CID | 1.76 ± 0.08 | 1.94 ± 0.04 |
| DP literature | 1.734 | |

Errors: bootstrap over seeds, resampling and averaging their
autocorrelation functions. This fixes the active side. With time rescaled by
(p − p_c)^1.734, the density autocorrelations collapse onto one curve, and the
CID autocorrelation times match the density's close to p_c. Far from p_c the
CID loses: its autocorrelation drops sharply at lag 1 because the LZ77
estimator's own noise is uncorrelated in time, and at τ ≈ 3–7 sweeps there are
too few lags above that noise. That's why the all-points CID fit is biased.

### 2. Does the excess order track ξ⊥? (`fig_excess_order.png`)

* **CID / CID(shuffled) is size-independent:** L = 4096, 8192, 16384 and 32768
  give the same curve, so it's a bulk property, not a finite-size artifact.
  Empirically 1 − CID/CID(shuffled) ~ (p − p_c)^(−0.9) over the range measured.
* **But its length scale doesn't follow ξ⊥.** Shuffling blocks of size b
  recovers half the gap at ℓ ≈ 4–5 sites for every p, and the fitted
  "ν⊥" ≈ 0.04 against DP's 1.097. Rescaling b by ξ⊥ makes the curves fan out,
  not collapse.
* **Interpretation:** LZ77 picks up information mainly through repeated *local*
  patterns. The critical correlations in DP are large-scale density
  fluctuations, which carry little information per site, so the CID gap is
  dominated by short-range structure whose *strength* grows near p_c. CID
  detects that the state is becoming more ordered, but naive block shuffling
  can't turn that into ξ⊥. A coarse-graining test (compress block-averaged
  densities at scale b) is the obvious next thing to try.

### 3. Along the critical line (`fig_critical_line.png`)

Started from Bernoulli(1/2), L = 32768, 3 seeds, up to t = 3 × 10^4.

| Point | density decay exponent (t > 1000) | CID decay exponent | CID/CID(shuf) at t = 3×10^4 | space-time / row CID (t₀ = 10^3) |
|---|---|---|---|---|
| DP, p2 = 0 (p1 = 0.80948) | 0.169 | 0.134 | 0.74 | 0.65 |
| site DP | 0.158 | 0.126 | 0.64 | 0.75 |
| bond DP | 0.155 | 0.125 | 0.59 | 0.71 |
| **compact DP** (0.5, 1) | **−0.01 (flat)** | **0.41** | **0.03** | **0.33** |
| DP literature δ | 0.159 | | | |

* **The three DP points look alike in both density and CID.** That's
  consistent with one universality class. The p2 = 0 density exponent (0.169)
  is slightly high, which probably means the p1_c value used (0.80948, from
  memory) is a little low.
* **Compact DP is where CID finds order the density misses.** The density, the
  usual order parameter, sits at 1/2 forever. The CID falls as ~t^(−0.4)
  (coarsening domains; walls thin out as ~t^(−1/2), and the log factor in the
  CID lowers the effective exponent), and CID/CID(shuffled) drops to 0.03. It's
  the paper's "hidden order" in a textbook case.
* **The time direction adds information in every case:** a Hilbert-scanned
  256 × 256 space-time window compresses to 65–80% of its rows' mean CID for
  DP, and 30–47% for compact DP. (The p2 = 0 window at t₀ = 10^4 is missing
  because that 256-site system had already died out.)

## Next steps

1. Coarse-grained CID (compress block densities at scale b) to look for ξ⊥.
2. Locate p_c along an unexplored part of the line (e.g. p2 = 0.5) using CID
   alone, then compare with a density-based estimate.
3. Move to 2D: 2+1D DP or a 2D probabilistic CA, using `hilbert_flatten`
   on the snapshots, as in the paper.
