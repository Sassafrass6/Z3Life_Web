# Does CID distinguish coarsening universality classes?

Four kinds of domain coarsening from a random 50/50 start on an L × L torus.
Uses `cid.py` from the DK kit and `rules.py` from the Life folder.

| Model | Physics | Expected wall density |
|---|---|---|
| Glauber Ising, T = 1.2 (≈ 0.53 T_c), heat bath | non-conserved, curvature-driven | ~ t^−1/2 |
| Kawasaki Ising, T = 1.2, heat bath | conserved (spin exchange) | ~ t^−1/3 (asymptotically) |
| Voter model | no surface tension | ~ 1/ln t |
| Anneal CA (B4678/S35678) | deterministic, curvature-driven | ~ t^−1/2 |

| File | What it does |
|---|---|
| `models.py` | The four dynamics (vectorized: checkerboard / bond-sublattice updates) |
| `validate.py` | Parallel vs plain random-sequential versions at L = 64 |
| `run_coarsen.py` | L = 512 (2 runs) and 1024 (1 run) per model, Kawasaki also 256; thermal background |
| `analyze_coarsen.py` | `fig_coarsening.png`, `coarsen_summary.json` |

```bash
python validate.py           # ~3 min
python run_coarsen.py        # ~16 min on 2 cores
python analyze_coarsen.py
```

## Method notes

* **Heat bath, not Metropolis.** With sublattice-parallel updates, Metropolis
  flips zero-energy spins with probability 1, so interface spins flip in
  lockstep and walls slide systematically. That coarsened ~5× faster than
  random-sequential dynamics. Heat bath flips them with probability 1/2. The
  parallel versions then differ from sequential by a roughly constant factor
  at all times checked (wall density ratio ≈ 1.3 Glauber, 1.13 voter, 1.04
  Kawasaki). That's a change of time unit, so exponents are unaffected, but
  prefactors are not comparable with random-sequential literature values.
* **Equilibrium checks:** at T = 3 both Ising dynamics reproduce the exact 2D
  Ising energy per site (−0.817) within error at L = 64. Kawasaki conserves
  magnetization exactly.
* **Thermal background:** at T = 1.2 about 0.15% of spins are thermally
  flipped, adding wall density 0.0029 and CID 0.026 (L = 1024). These are
  measured on an equilibrated single domain and subtracted for the Ising
  models.
* **Size-safe window:** fits use L = 1024 while the domain size (≈ 1/wall
  density) is ≤ L/10. The 512 vs 1024 comparison justifies this: they agree
  to within 3.3% (Glauber), 3.4% (Anneal), 1% (Kawasaki) and 7% (voter, a
  noisy single run) while 1/w ≤ 51 at L = 512, and up to 40% beyond (Glauber).
  A plain agreement test between sizes doesn't work: single 512² runs scatter
  by up to 15% once they contain only ~100 domains.
* All cross-model CID comparisons are at the same L (same sequence length),
  because the LZ77 estimate depends on sequence length.

## Results

| Model | Fit window | Wall exponent (late half) | CID exponent (late half) | 1/w linear in ln t, R² |
|---|---|---|---|---|
| Glauber | 13–785 | 0.48 (0.48) | 0.41 (0.43) | 0.93 |
| Anneal | 13–2384 | 0.44 (0.47) | 0.37 (0.40) | 0.89 |
| Kawasaki | 50–20000 | 0.17 (0.20) | 0.12 (0.15) | 0.95 |
| Voter | 13–5000 | 0.10 (0.09) | 0.08 (0.08) | **0.99** |

1. **CID ranks the classes correctly:** curvature-driven (Glauber ≈ Anneal)
   decays fastest, then conserved (Kawasaki), then voter. Glauber and Anneal,
   one stochastic and one a deterministic CA, give nearly the same exponents,
   as a shared universality class should.
2. **Wall density gets close to theory where theory has been reached:**
   Glauber and Anneal approach 1/2, and the voter model is the only one for
   which 1/w is a straight line in ln t. Kawasaki's local exponent is still
   rising at t = 2·10⁴ (0.22 at the end) with domains only ~11 sites across.
   That's the well-known slow crossover to t^−1/3, not a CID problem.
3. **CID exponents run ~0.05–0.08 below the wall exponents for every model.**
   The CID of walls behaves like w·log(1/w), not w, so the information per
   unit wall grows as walls thin out. That makes the effective exponent
   smaller. A CID exponent is therefore not directly a growth exponent.
4. **All four models collapse onto a single CID-vs-wall-density curve** (to
   within ~2–5% at matched wall density: e.g. at w = 0.15, Glauber 3.72,
   Kawasaki 3.71, voter 3.57, Anneal 3.78 bits per unit wall). In these
   systems CID carries essentially no information beyond the wall density:
   the classes differ in *how fast* walls disappear, not in what the
   configurations look like to the compressor. (The voter model's rough walls
   come out ~4% lower; that's small but consistent.)

## Practical upshot

CID correctly distinguishes ordering dynamics by how fast it falls, but:

* convert CID back to the underlying length scale before quoting exponents,
  e.g. by inverting the measured CID-vs-wall-density curve, which here is the
  same for all four models;
* don't expect it to tell apart textures with the same interface density;
* compare models only at equal sequence length, and subtract the thermal
  background when T > 0.

---

# Growth exponents without CID: structure factor and pair correlation

`run_structure.py` reruns the same models and sizes, recording the radially
averaged structure factor S(k) and pair correlation C(r) at each time (thermal
S(k) background subtracted for the Ising models). `analyze_structure.py` makes
`fig_structure.png` and `structure_summary.json`; `growth_exponents.py` gives
the calibrated-CID values.

Domain size four ways: ℓ_w = 1/(wall density); ℓ_S = 1/⟨k⟩ (first moment of
S(k) for 0 < k ≤ π/2); ℓ_C = r where C(r) = 1/2; and CID converted to wall
density with a calibration built from the other three models. Fits use
L = 1024 in the same size-safe window; ± is the spread over the 1024 run and
two 512 runs; parentheses give the late half of the window.

| Model | Walls | S(k) first moment | C(r) = 1/2 | Calibrated CID | Theory |
|---|---|---|---|---|---|
| Glauber | 0.47 ± 0.01 (0.46) | 0.46 ± 0.01 (0.49) | 0.49 ± 0.02 (0.49) | 0.49 ± 0.03 (0.50) | 1/2 |
| Anneal | 0.45 ± 0.01 (0.47) | 0.44 ± 0.03 (0.48) | 0.48 ± 0.01 (0.50) | 0.43 ± 0.01 (0.45) | 1/2 |
| Kawasaki | 0.17 ± 0.01 (0.20) | 0.13 ± 0.01 (0.17) | 0.20 ± 0.01 (0.25) | 0.17 ± 0.01 (0.21) | 1/3 (late) |
| Voter | 0.10 ± 0.01 (0.08) | 0.34 ± 0.01 (0.33) | 0.26 ± 0.01 (0.23) | 0.12 ± 0.01 (0.11) | no single exponent |

Shape of the collapsed S(k) (L = 1024, late window):

| Model | Small-k slope (kℓ 0.15–0.6) | Large-k tail (kℓ 3–10) |
|---|---|---|
| Glauber | −0.6 (maximum at k = 0) | −2.96 (Porod: −3) |
| Anneal | −0.5 | −2.94 |
| Kawasaki | **+1.7** (peak at kℓ ≈ 1; heading toward k⁴) | n/a (domains still ~10 sites) |
| Voter | −0.6 | **−1.99** (no Porod tail) |

* **Curvature-driven models:** all four methods agree (0.43–0.50), late-window
  values reach 1/2, and S(k) and C(r) collapse cleanly. Single-length-scale
  dynamic scaling holds, and calibrated CID is as good as the standard methods.
* **Kawasaki:** the methods spread from 0.13 to 0.20 (0.17–0.25 late) and C(r)
  doesn't quite collapse. The system hasn't reached its scaling regime, and
  the spread between length definitions is itself the symptom. S(k) gives the
  conserved signature directly: it *rises* at small k toward a peak at kℓ ≈ 1,
  while every non-conserved model has its maximum at k = 0.
* **Voter:** wall density gives 0.10, S(k) 0.34 and C(r) 0.26. There is no
  single growth exponent. Correlations spread diffusively while interfaces
  thin out only logarithmically, so different definitions of "domain size"
  grow at different rates. C(r) fails to collapse, and the S(k) tail goes as
  k⁻² instead of Porod's k⁻³, the signature of rough, non-sharp walls. (The
  C(r) = 1/2 exponent near 1/4 fits the 2D voter form C ≈ 1 − ln r / ln √t,
  quoted from memory, which crosses 1/2 at r ~ t^1/4.) CID only sees the
  wall density, so it reports 0.1 and misses all of this.
