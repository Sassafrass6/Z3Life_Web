# Code and data: hidden order at asynchrony-induced transitions in Life-like cellular automata

Simulation, analysis and plotting code, with every data file behind the manuscript
"Hidden order at asynchrony-induced transitions in Life-like cellular automata: computable
information density and its refinements".

## Setup

Python 3.11 or newer with numpy, scipy and matplotlib (`pip install -r requirements.txt`).
The data were produced with Python 3.13, numpy 2.5, scipy 1.18 and matplotlib 3.11.
No compiled extensions are needed.

**Run every script from its own directory** (for example, `cd compress && python make_paper_figs.py`).
Scripts read and write data files next to themselves, and import shared modules from sibling
directories through repo-relative paths. All random seeds are fixed, so every run regenerates the
same configurations.

## Layout

| Directory | Contents | Shared modules |
|---|---|---|
| `dk_cid/` | CID estimator (LZ77 via suffix arrays, Hilbert scan, null models); Domany–Kinzel automaton | `cid.py`, `dk.py` |
| `eca/` | Elementary rules 30, 90, 110, 184, 54 | |
| `life/` | Synchronous Life ash, object and constellation shuffles; eight Life-like rules across lattice sizes | `life.py`, `rules.py` |
| `coarsen/` | Glauber, Kawasaki, voter and Anneal coarsening; S(k) and C(r) | `models.py`, `run_structure.py` |
| `asynclife/` | α-asynchronous Life, and the survey and fine sweeps of the other seven rules | `asynclife.py`, `async_rules.py` |
| `seeds/` | Asynchronous Seeds: decay, spreading, stationary density and fluctuations | `seeds.py` |
| `compress/` | Estimator ladder (zlib, bz2, lzma, ctx4/8/12, space-time model) and the exact-rate check | `compressors.py` |
| `frames/` | Frames and animations of the 2x2 crossover and Day & Night wall pinning | |
| `manuscript/` | Markdown export of the article, the converter to LaTeX (`md2tex.py`), and `tex/` (main.tex, main.pdf, figures) | |
| `explore/` | Follow-up search for new transitions: Life vs Seeds competition, coordination-order rock-paper-scissors v1–v3, triangle path scans and the dense α sweep with time series (not in the manuscript yet) | `rps.py`, `rps3.py`, `competition.py` |

Each directory has its own README with details and results. `*.log` files are the console output
of the original runs.

## Figures and tables in the paper

| Paper item | Produced by | Data it reads | Data produced by |
|---|---|---|---|
| Fig. 1, Table I (survey columns) | `asynclife/analyze_rules_async.py` → `fig_async_rules.png` | `scan_rules.jsonl`, `refine_rules.jsonl` | `scan_rules.py`, `refine_rules.py`, `refine_extra.py` |
| Table I (estimator columns) | `compress/analyze_async_rules.py` | `async_rules_compare.jsonl` | `compress/run_async_rules.py` |
| Fig. 2, Table II | `asynclife/analyze_async.py` → `fig_async_overview.png` | `async_sweep.jsonl`, `async_fluct.jsonl`, `async_fluct256.jsonl` | `run_async.py`, `run_fluct.py` |
| Figs. 3, 4 and 7; Sec. IV B–C and E–H numbers | `compress/make_paper_figs.py` → `figA_life_compress.png`, `figB_rules_compress.png`, `figC_exact.png`; numbers from `compress/analyze_async_rules.py` | `async_rules_compare.jsonl` | `compress/run_async_rules.py` |
| Fig. 5, Table III | `seeds/analyze_seeds.py` → `fig_seeds.png` | `decay.jsonl`, `spread.jsonl`, `fluct.jsonl` | `seeds/run_seeds.py`, `run_extra.py` |
| Fig. 6, Table IV | `compress/analyze_compare.py` → `fig_compressors.png` | `compare.json` | `compress/gen_snapshots.py` (→ `snapshots_*.npz`), then `run_compare.py` |
| Sec. V A (Domany–Kinzel) | `dk_cid/analyze.py`, `analyze_followups.py` | `below.npz`, `above.npz`, `autocorr.npz`, `excess_order.npz`, `critical_line.npz` | `run_sweep.py`, `autocorr.py`, `excess_order.py`, `critical_line.py` |
| Sec. V B (elementary rules) | `eca/eca_cid.py` (LZ77, prints); `compress/run_compare.py` (other estimators, in `compare.json`) | | |
| Fig. 8 (Life ash) | `life/analyze_life.py` → `fig_life.png` | `life_scan.json`, `life_timeseries.npz`, `life_pairs.npz`, `constellations.json` | `run_life.py`, `constellations.py` |
| Table V; Appendix A, second table | `life/analyze_rules.py`; `life/subsample_check.py` | `rules_results.jsonl`; `subsample_check.json` | `run_rules.py` |
| Fig. 9, Table VI | `coarsen/analyze_coarsen.py` → `fig_coarsening.png`; `growth_exponents.py`; `analyze_structure.py` | `coarsen_results.jsonl`, `structure_results.npz` | `run_coarsen.py`, `run_structure.py` |
| Frame figures and animations (2x2 crossover, Day & Night pinning; not in the paper) | `frames/plot_frames.py`, `frames/make_movies.py` | `frames_2x2.npz`, `frames_daynight.npz` | `frames/simulate_frames.py` |
| Appendix A, first table; Sec. III B validation | `dk_cid/bernoulli_table.py` | | |
| Appendix B | `coarsen/validate.py` | | |

Summary numbers quoted in the text are also stored as JSON next to each analysis script
(`*_summary.json`, `growth_exponents.json`, `followups.json`).

## Regenerating

Analysis and plotting scripts take seconds to a minute from the stored data. The simulations took
the following times on 2 CPU cores with NumPy:

| Script | Time |
|---|---|
| `asynclife/run_async.py` (Life sweep and fluctuations) | about 23 min |
| `asynclife/scan_rules.py`, `refine_rules.py` | 6 min, 14 min |
| `seeds/run_seeds.py`, `run_extra.py` | 24 min, 20 min |
| `life/run_life.py`, `run_rules.py` | 4 min, 17 min |
| `coarsen/run_coarsen.py`, `run_structure.py` | 16 min, 10 min |
| `compress/run_async_rules.py` | 16 min |
| `compress/gen_snapshots.py` + `run_compare.py` | about 10 min |

Simulation scripts append to their output files and skip runs already present, so delete an
output file before rerunning its script from scratch.

## Notes

* `compress/async_rules_compare_v1.jsonl` is a superseded first pass, kept for the record. It used
  pre-freeze frames as "late" and had only seed 0 for Life. Everything in the paper uses
  `async_rules_compare.jsonl`.
* `dk_cid/bernoulli_table.py` was written when packaging. It reproduces the published Appendix A
  values to within sampling noise (for example 0.340 against 0.344 at p = 0.05), because the
  published table used different random sequences.
* In the original working tree, imports used absolute paths. This package makes them
  repo-relative; nothing else in the code was changed. Running `compress/make_paper_figs.py`
  from the package regenerates `figA_life_compress.png` byte for byte.
* `manuscript/md2tex.py` converts a Markdown export of the article into `main.tex`:
  `python md2tex.py article_final.md main.tex`.


## Follow-up work in `explore/` (after the manuscript)

See `explore/README.md` for rules, results and caveats. In brief:

* **Life vs Seeds** (`competition.py`, `characterize.py`, `fig_switch.py`): a first-order,
  synchrony-driven switch between two active phases at alpha* = 0.689 +- 0.002 (front velocity
  changes sign, hysteresis). Literature check notes are in the README.
* **Coordination-order rock-paper-scissors.** `RULES_coordination_rps.txt` is the plain-text spec
  of v2 for a browser version. `rps3.py` is v3 (inherited species, triangle weights the attacks).
  * Path scans over the triangle: `fig_rps3_paths.py`.
  * Dense alpha sweep with saved time series: `rps3_ts.py`, `analyze_rps3_ts.py`.
* **State of the dense sweep at packaging time:** seeds 0–2 are complete for alpha = 0.45–0.60,
  and seeds 0–1 for alpha = 0.65 (the dense-sweep figures say "2 seeds" or "3 seeds" per panel).
  To finish the planned 4 seeds on your machine, run from `explore/`:

      python rps3_ts.py 0.65 2
      for a in 0.45 0.5 0.55 0.6 0.65; do python rps3_ts.py $a 3; done
      python analyze_rps3_ts.py
      for q in cid dB chi_act tau_B; do python fig_rps3_paths.py $q per rps3_dense_fluct.jsonl; done

  `rps3_ts.py` appends to `rps3_dense.jsonl`. If a run is interrupted, delete that
  (alpha, seed)'s lines and npz files before rerunning, or it will be double-counted.
  Runtime is about 5–10 minutes per alpha on 2 cores (it uses `Pool(2)`; raise that if you have more).
