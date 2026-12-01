# lifecid — fast α-asynchronous Life-like CA, critical exponents and CID

A Rust rewrite of the simulation side of `../async_cid_code` (the "Hidden order at
asynchrony-induced transitions" study), with a GPU engine, plus a Python analysis layer
that implements the paper's exponent and CID methods on the new output.

```
cargo build --release                      # binary: target/release/lifecid(.exe)
lifecid info                               # GPU adapter
lifecid validate                           # CPU and GPU trajectories must be identical
lifecid bench                              # throughput
```

## What is where

| Path | Contents |
|---|---|
| `src/philox.rs` | Philox4x32-10 counter-based RNG; Bernoulli(α) masks for 32 cells per call |
| `src/rule.rs` | any B/S rule (no B0), named rules, bit-sliced rule evaluation |
| `src/cpu.rs` | bit-packed torus engine (64 cells per u64, rayon over rows) |
| `src/step.wgsl`, `src/gpu.rs` | GPU engine (wgpu: Vulkan/DX12/Metal), batches of replicas, on-GPU counts |
| `src/engine.rs` | backend-independent batch driver: steps, snapshots, absorption |
| `src/protocols.rs` | `sweep` and `fluct` protocols, estimator frames run on CPU threads while the GPU steps |
| `src/spread.rs` | spreading from a seed on an unbounded plane (CPU, runs in parallel) |
| `src/estimators.rs` | LZ77 CID (SA-IS + Kasai + Crochemore–Ilie), Hilbert scan, ctx4/8/12 KT, st9 |
| `analysis/lcanalysis.py` | fitting library: drift-based α_c, β, δ, δ′, θ, 2/z, τ_r, τ_c, ν∥, FSS collapses, R, st9 check |
| `analysis/analyze.py` | `sweep` / `fluct` / `spread` summaries (JSON) and figures (PNG) |
| `analysis/crosscheck_estimators.py` | Rust estimators against the original Python, on identical images |

## Model and conventions (same as the paper)

* L × L torus, Moore neighbourhood, rule B/S. Each step every cell applies the rule with
  probability α. Time τ = α t, in updates per cell.
* Activity χ = fraction of unstable cells (f(σ, s) ≠ σ); density ρ. A run is absorbed when χ = 0.
* Default initial density d₀ = 0.35, or 0.5 for Seeds and self-complementary rules (Day & Night, Anneal).
* CID = LZ77 code length per site along a Hilbert scan, divided by its mean on fair-coin images of
  the same size. ctx_k = KT code length with k causal neighbours. R = K / K(site-shuffled copy).
  st9 = KT code length of x^{t+1} given the 3×3 block of x^t; exact rate χ h₂(α).

### Differences from the Python code

* **Random numbers.** Philox replaces NumPy's generator, so runs are not trajectory-identical to the
  old data. They agree statistically (see Validation). α is quantised to 2⁻³² (`alpha_eff` in the output).
* **CID normalisation** uses 8 fair-coin samples with a fixed SplitMix seed (Python used 4 NumPy
  samples). Raw code lengths are identical; normalised values differ by the sampling noise of the
  reference (~10⁻³).
* zlib/bz2/lzma are not ported (they were weaker than ctx12 in every test in the paper). The
  object/constellation shuffles and S(k)/C(r) are not ported yet; use the Python code on saved frames.

## Commands

All simulation commands append one JSON line per replica (or per α for `spread`) and skip
replicas already present in the output file, so interrupted runs resume.

Lists accept ranges: `--alphas 0.90:0.92:0.001,0.95`. `--seeds 8` means seeds 0–7, `--seeds 8..16` a range.
`--backend auto|cpu|gpu` (auto uses the GPU when present). The GPU needs L to be a multiple of 128.
The CPU engine needs a multiple of 64. The Hilbert-scan CID needs L to be a power of two.

### `sweep` — quench / decay / survival / stationary values / estimators

```
lifecid sweep --rules Seeds --alphas 0.390:0.400:0.001 --sizes 512,1024 --seeds 32 \
              --tau-max 15000 --est lz77,ctx12 --st --out runs/seeds_decay.jsonl
```

Per replica: χ(τ) and ρ(τ) averaged in `--bins` log bins (absorbed runs are filled with χ = 0);
`absorbed_tau`; `--snaps` log-spaced frames with `K`, `K_shuf` (R), and with `--st` the space-time
code length `st9`, its KT regret bound and the exact rate `st_exact`; `final` = frozen configuration.

### `fluct` — stationary fluctuations

```
lifecid fluct --rules Seeds --alphas 0.40,0.41,0.42,0.44 --sizes 256 --seeds 4 \
              --burn-tau 5000 --run-tau 40000 --est lz77 --est-every 50 --window 128 --out runs/seeds_fluct.jsonl
```

χ and ρ every `--stride` steps after burn-in, and the estimator of the top-left `--window`² block every
`--est-every` updates per cell.

### `spread` — seed spreading (unbounded plane)

```
lifecid spread --rules Seeds --alphas 0.394:0.397:0.0005 --runs 20000 --tau-max 5000 --out runs/seeds_spread.jsonl
```

Survival counts, Σ N and Σ R² at each integer τ, from a 4 × 4 Bernoulli(½) seed. The update masks
are keyed by absolute plane coordinates, so results do not depend on how the box is moved.

### RPS2 — coordination-order rock-paper-scissors v2 (`src/rps.rs`, `src/rps.wgsl`)

The V2 rule of `../async_cid_code/explore/RULES_coordination_rps.txt`: species-blind Life body, newborn
species drawn from (w_A, w_B, w_C), cyclic attacks A→B (one update), B kills C (two updates), C→A (pincer
of fresh C). Select it with `--rules RPS2` and give birth-weight points with any of:

```
--path "M_BC>O>A" --npts 41          # waypoints: A B C M_AB M_BC M_CA O or "(wA,wB,wC)", equal arc-length spacing
--weights "0.1,0.45,0.45;0.3,0.35,0.35"
--triangle 20                        # full grid, (n+1)(n+2)/2 points (same order as explore/rps.py)
--init 0.4,0.2,0.2,0.2               # empty, A, B, C at t = 0 (default as in the spec)
```

Output adds `rho_A`, `rho_B`, `rho_C` (binned, and in `fluct` series) and `rho_ABC` in frames. CID is LZ77
on the 4-symbol Hilbert scan, normalised by uniform 4-symbol data (as `cid4` in `explore/rps3.py`); ctx_k
use 2 bits per template cell and a Dirichlet-½ (KT) estimator over 4 symbols. `--st` is binary-only.
Checks: bit-sliced engine = cell-by-cell spec implementation (5 triangle points, 40 steps, same random
bits); vertex A with only A present = Life B3/S23 exactly; GPU = CPU bit for bit (incl. FRESH_C); the
stored `rps2_line.jsonl` densities are reproduced within seed scatter. GPU: about 30 G cell-updates/s.

`analysis/rps2_triangle_summary.py` and `analysis/rps2_triangle_geometry.py` turn a `--triangle` scan into
per-point late means, equal-share curves, the dynamical centroid O*(α) and activity contours;
`viz/rps2_map.html` (+ `viz/rps2_map.json`) is the interactive map used to choose paths.

### Analysis

```
cd analysis
python analyze.py sweep  ../runs/seeds_decay.jsonl --tmin 300 --tmax 3000 --active above --alpha-c 0.3953
python analyze.py fluct  ../runs/seeds_fluct.jsonl --alpha-c 0.3953 --active above
python analyze.py spread ../runs/seeds_spread.jsonl --tmin 100 --tmax 1000
```

`lcanalysis.fss_decay({L: (tau, chi)})` fits δ and z from the data collapse χ τ^δ = f(τ / L^z) at α_c.
`lcanalysis.fss_survival({L: (alphas, P)}, alpha_c_grid)` fits α_c and ν⊥ from the survival fraction.

## Validation (all pass; rerun with `cargo test --release`, `lifecid validate`, `python analysis/crosscheck_estimators.py`)

* Philox matches the Random123 known-answer vectors. The Bernoulli masks have the right rate (5σ test).
* The CPU engine matches a naive implementation, every cell and every step, for 6 rules and L = 64–192.
  Asynchronous steps change only unstable cells, at rate α.
* **GPU = CPU bit for bit**: states and per-step counts are identical over 200 steps for Life, Seeds,
  2x2, Day & Night, Replicator and synchronous Life, at L = 128–384.
* SA-IS matches a naive suffix sort. The LZ77 factor count matches brute force, and the paper's
  example `abcbabababab` gives 6 factors.
* **Estimators match the original Python exactly** (LZ77 factor count, raw CID, ctx4/8/12; worst
  relative difference 2 × 10⁻¹³ on Bernoulli images, Life ash and stripes).
* Open-plane spreading matches the torus engine synchronously while the pattern stays inside.
* Physics against the stored NumPy data and the paper:
  * Life, L = 256, stationary χ: 0.1050 vs 0.1045 (α = 0.86), 0.0770 vs 0.0763 (0.88), 0.0353 vs 0.0355 (0.903).
  * Frozen-debris R: 0.684–0.698 (LZ77) and 0.405–0.410 (ctx12), against the paper's 0.68–0.695 and 0.404–0.411.
  * Seeds, L = 512: the δ_eff drift crosses zero at α = 0.3954 (paper: 0.3953(5)).
  * Seeds spreading at 0.3953: δ′ = 0.47–0.50, θ = 0.21.
  * st9 never falls below χ h₂(α): ratio 1.01–1.03 in Seeds, 1.13–1.22 in Life.

## Performance (RTX 3060, 16 CPU threads)

| Engine | Throughput | vs NumPy (≈ 0.04 G cell-updates/s) |
|---|---|---|
| GPU, any L ≥ 128 (replicas batched) | 72–80 G cell-updates/s | ~2000× |
| CPU, bit-packed, 16 threads | 8.6–9.3 G cell-updates/s | ~200× |
| Spreading, 3000 runs to τ = 3000 (Seeds near α_c) | 1–3 s per α | |

Examples:
* The Life check sweep (40 runs, L = 256, τ = 2 × 10⁴) took 1.1 s.
* The Seeds decay sweep (66 runs, L = 512, τ = 1.5 × 10⁴, with LZ77, ctx12 and st9 frames) took 7.5 s.
* A 2048² run of Seeds to τ = 1.5 × 10⁵ (the paper's "35 CPU-hours" estimate for α_c to 10⁻⁴) takes
  about 20 s on the GPU.

With the stepping this fast, estimator frames (LZ77 on large lattices) can dominate the run time.
Use fewer `--snaps`, smaller `--window`, or `--est lz77` alone when you need many frames.

## Research recipes (open questions from the manuscript, Sec. VI D / VII)

1. **Seeds α_c to 10⁻⁴ and ν∥.** Decay sweeps at L = 1024 and 2048, α = 0.3945–0.3960 in steps of
   2 × 10⁻⁴, 16–32 seeds, τ to 10⁵. Combine with spreading at 2 × 10⁴ runs per α, and with
   `fss_decay` across L.
2. **Life α_c and the Blok–Bergersen discrepancy.** The same at α = 0.905–0.915. Add the
   avalanche (perturbation) protocol to compare protocols on the same lattices (not implemented yet).
3. **2x2: does it freeze above α ≈ 0.245?** `sweep --tau-max 1e6` at L = 256–1024 with many seeds,
   watching `absorbed_tau`.
4. **Day & Night pinning class.** Survival / freezing threshold at L = 128–2048; `fss_survival` for ν.
5. **Rule-space survey.** `--rules` takes any list of B/S rules. One GPU batch can hold hundreds of
   rule × α replicas, so a scan of many rules over α = 0.1–1.0 takes minutes.
