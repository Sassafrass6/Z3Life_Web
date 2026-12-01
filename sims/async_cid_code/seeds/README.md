# Asynchronous Seeds (B2/S): critical point, exponents, and CID

Each step, every cell applies Seeds (birth on exactly 2 live neighbours, no
survival) with probability α. Synchronous Seeds is chaotic. With too little
updating every live cell eventually dies; the only frozen state is the empty
board. Time is counted in updates per cell (α × steps).

| File | What it does |
|---|---|
| `seeds.py` | Fast asynchronous Seeds step (checked identical, run for run, to the generic engine); bounding-box stepping for spreading runs |
| `run_seeds.py` | (A) decay from a random start, L = 512; (B) steady state above α_c, L = 512; (C) spreading from a 4 × 4 seed, 3000 runs per α; (D) steady-state fluctuations, L = 256 |
| `run_extra.py` | Same as A and C at α = 0.395–0.400, where α_c turned out to be |
| `analyze_seeds.py` | `fig_seeds.png`, `seeds_summary.json` |

```bash
python run_seeds.py    # ~25 min on 2 cores
python run_extra.py    # ~20 min
python analyze_seeds.py
```

## Critical point

**α_c = 0.3953 ± 0.0005**, from two independent methods:

* Decay from a random start: the local exponent −d ln ρ_a / d ln t stops
  drifting (t = 300–3000) at α = 0.3954.
* Spreading from a single seed: the growth exponent θ of the number of
  active cells stops drifting at α = 0.3951.

A first estimate from the coarser sweep (α_c ≈ 0.392) was **too low**. At
L = 256, boards at α = 0.394 were still alive at 10⁴ updates per cell, but
only because subcritical decay is very slow this close to α_c. At L = 512,
2 of 3 such boards died within 1.5 × 10⁴, and spreading runs at α ≤ 0.394
all show θ turning negative.

## Exponents

| Exponent | Measured | 2+1D directed percolation |
|---|---|---|
| β (steady active fraction, L = 512) | 0.53 / 0.56 / 0.58 (α_c − 0.0005 / α_c / + 0.0005) | 0.583 |
| δ (decay from random start) | 0.51 | 0.451 |
| δ′ (survival probability of a seed) | 0.52 | 0.451 |
| θ (active cells grown from a seed) | 0.17 | 0.230 |
| 2/z (spread R² ~ t^(2/z)) | 1.16 | 1.133 |
| ν∥ (steady-state fluctuations of the active fraction, L = 256) | 1.04–1.12 | 1.295 |
| ν∥ (fluctuations of CID, 128² window) | 1.11–1.20 | 1.295 |
| Scaling relation β = δ·ν∥ | 0.555 vs 0.512 × 1.082 = 0.554 | |

* **Consistent with directed percolation, the expected class.** β and 2/z
  agree directly. δ and δ′ agree with each other, as directed percolation's
  time-reversal ("rapidity reversal") symmetry requires. Their offset from
  0.451, and θ's from 0.230, is within the α_c uncertainty: the spreading
  exponents change fast with α (δ′ goes from 0.53 at α = 0.395 to 0.47 at
  0.396, θ from 0.16 to 0.26). At α = 0.396 they are 0.47, 0.26 and 1.13,
  all close to directed percolation.
* **ν∥ comes out low** (1.04–1.20 vs 1.295), as it did for Life (1.05–1.33).
  The fluctuation runs could only go as close as α − α_c ≈ 0.005 at L = 256,
  because a board at 0.396 died out, so they're not deep in the scaling
  regime.

## What CID shows

* **Critical decay at α ≈ α_c:** density decays as t^−0.47, close to δ.
  CID decays as t^−0.39, and CID/CID(shuffled) falls slowly (t^−0.06): order
  beyond density builds up gradually at criticality. As in the coarsening
  study, a CID exponent is not directly the order-parameter exponent.
* **Steady state:** CID/CID(shuffled) rises steadily from ≈ 0.64 near α_c to
  0.90 at α = 0.44, so the static CID marks α_c with a minimum. The chaotic
  phase looks almost random, and structure appears as the transition is
  approached.
* **Fluctuations:** CID autocorrelation times diverge toward α_c with
  ν∥ = 1.11–1.20, comparable to the active fraction's 1.04–1.12. The ratio
  τ(CID)/τ(active) scatters between 0.8 and 1.5 point by point, since a 128²
  window gives a noisy CID.

## Caveats

* Decay data use 3–5 boards per α. Local slopes beyond t ≈ 2000 are
  dominated by large-cluster fluctuations, so the decay fit window is
  t = 300–3000.
* 3000 spreading runs per α to t = 3000; more runs and longer times would
  narrow α_c further and settle δ′ and θ.
* Fluctuation runs: one 256² board per α. Larger boards would let ν∥ be
  measured closer to α_c.
