# CID of Game of Life ash

Conway's Life on a 512 × 512 torus, evolved from random soups until settled.
Uses `cid.py` from the Domany–Kinzel kit (put it on the path or alongside).

| File | What it does |
|---|---|
| `life.py` | Life step, settling detection (population periodic with period dividing 12 for 600 generations; gliders allowed), object finder on the torus, census, site-shuffle and object-shuffle nulls |
| `run_life.py` | Initial-density scan (11 densities × 3 soups) and time series (3 densities × 2 soups) |
| `constellations.py` | Object shuffle that keeps groups of nearby objects intact |
| `analyze_life.py` | `fig_life.png`, `fig_life_snapshots.png`, `life_summary.json` |

```bash
python run_life.py          # ~5 min on 2 cores
python constellations.py    # ~2 min
python analyze_life.py
```

## Null models

* **Site-shuffled:** same number of live cells at random positions.
* **Object-shuffled:** the ash's own objects (8-connected components, same
  phase and orientation) placed one by one at random positions. A placement is
  rejected if, over 6 generations, the object would interact with anything
  already placed, so the null is itself a stable ash. Placement is random
  sequential, not exactly uniform; at ~3% coverage the difference is small.
  About 0.1% of cells belong to objects that were only stable next to a
  neighbour and decay once moved.
* **Constellation-shuffled:** as above, but objects within 2m empty cells of
  each other move together (m = 1, 2, 3).

## Results

* **Ash density** is 0.028–0.029 for initial densities 0.12–0.7, close to the
  known soup-ash value. It's lower for sparse soups (0.03–0.08) and for very
  dense ones (0.8), where most cells die of overcrowding in the first
  generation.
* **CID(ash)/CID(site-shuffled) ≈ 0.71** for every initial density in that
  range. The time series converge to the same value whatever the start.
* **Order decomposes as composition ≫ arrangement.** Of the CID reduction
  relative to a random board (0.066), 96% comes from *which* objects form
  (32% blocks, 32% blinkers, 19% beehives, then loaves and boats).
  The remaining 0.0024 ± 0.0003 (pooled over 21 soups, ≈10 standard
  errors) comes from *where* they sit.
* **The arrangement order is constellations.** Object pair correlations
  show excesses of 3× at distance ≈ 4.2 and 1.7× at 6.0: the blinker
  spacings in a traffic light (four blinkers from one T-tetromino). About 35%
  of all blinkers are in traffic lights. Keeping objects within a few cells of
  each other together removes the gap entirely (0.0031 ± 0.0006 → 0.0000
  ± 0.0005). Beyond a few cells, the objects' positions look random to CID
  and in the pair correlations (ratio ≈ 1 beyond ~10 cells).

So Life's ash is ordered almost entirely through its building blocks: a small
alphabet of still lifes and blinkers, some of them born in fixed groups.
No larger-scale hidden order shows up at this resolution.

---

# Other Life-like rules, and grid-size effects

| File | What it does |
|---|---|
| `rules.py` | B/S rule engine (`make_step("B36/S23")`), tile shuffle |
| `run_rules.py` | 8 rules × L = 128, 256, 512, 1024 (6/4/2/1 soups); results appended to `rules_results.jsonl` |
| `subsample_check.py` | Ratios on sub-blocks of one 1024² board vs separate smaller boards |
| `analyze_rules.py` | `fig_rules_timeseries.png`, `fig_rules_size.png`, `fig_rules_snapshots.png`, `rules_summary.json` |

```bash
python run_rules.py          # ~17 min on 2 cores; resumable
python subsample_check.py    # ~3 min
python analyze_rules.py
```

Start density 0.35 (0.5 for the on/off-symmetric Day & Night and Anneal), up
to 30,000 generations. R = CID / CID(site-shuffled).

## Results by rule (largest L)

| Rule | Behaviour | Final density | R | Order split (which / where / beyond constellations) |
|---|---|---|---|---|
| Life B3/S23 | settles to sparse ash | 0.029 | 0.70 | 0.064 / 0.004 / 0.000 (L = 1024) |
| HighLife B36/S23 | sparse ash (L = 1024 not settled by 3·10⁴) | 0.020 | 0.66 | 0.058 / 0.001 / −0.002 (L = 512) |
| 2x2 B36/S125 | sparse debris, long-period oscillators | 0.022 | 0.85 | (settled only at L = 128) |
| Morley B368/S245 | very sparse ash | 0.005 | 0.63 | 0.022 / 0.001 / 0.000 (L = 1024) |
| Maze B3/S12345 | dense maze in ~600 generations | 0.554 | 0.93 | n/a (no separate objects) |
| Day & Night B3678/S34678 | coarsening domains | — | R ~ t^−0.43 | n/a |
| Anneal B4678/S35678 | coarsening domains | — | R ~ t^−0.39 | n/a |
| Seeds B2/S | chaotic forever | 0.211 | 0.99 | none |

* **Debris rules all behave like Life:** the order is in *which* objects
  form, with a small *where they sit* part that disappears once nearby
  constellations are kept together. No rule shows positional order beyond a
  few cells.
* **Maze** looks very ordered by eye but compresses only 7% below random at
  the same density. Its order is local corridor rules, which a string-matching
  compressor barely exploits. It's a good candidate for the predictive
  (context-based) estimator.
* **Coarsening rules** (Day & Night, Anneal): R decays as a power law,
  t^−0.43 and t^−0.39, fitted over generations 100–3000. That's close to the
  compact-DP value of 0.41. Domain walls thin out as ~t^−1/2, and the log
  factor in CID lowers the apparent exponent.
* **Seeds** is chaotic and essentially random (R = 0.99): a good negative
  control.

## Grid-size checks

1. **Physical quantities are size-independent** for every non-coarsening rule
   from L = 256 up: final density, census and which-objects order
   (`fig_rules_size.png`, first panel).
2. **CID ratios drift slowly downward with L**, by about 0.01–0.02 per
   doubling for Life. The cause is the **estimator, not the grid:** sub-blocks
   cut from one settled 1024² board reproduce the smaller boards' values
   (Life: 0.744 / 0.731 / 0.712 / 0.698 for 128² / 256² / 512² / 1024²
   sub-blocks, vs 0.759 / 0.733 / 0.709 / 0.696 for separate boards; Maze
   agrees to ±0.003). LZ77 needs many repeats to exploit a pattern, so longer
   sequences compress structure better. The where-they-sit gap grows with L
   for the same reason. **Compare CID values only at equal sequence length.**
   Absolute values carry a slowly converging bias: a rough extrapolation in
   log log N / log N puts Life's R near 0.45–0.5 as N → ∞.
3. **Coarsening rules have no size-independent end state.** Domains grow until
   they span the board, after which the "final" state depends on L and run
   length (one 512² Anneal board ended at density 0.09). At fixed times, all
   L ≥ 256 agree to within ~0.01 until t ≈ 1000, and 512 vs 1024 until
   t ≈ 3000. Exponents are fitted only inside that window. L = 128 departs
   from t ≈ 300.
4. **Settling detection** (population periodic with period dividing 12) misses
   long-period oscillators, so 2x2 and HighLife at large L count as "not
   settled". Their densities and R are nevertheless stable over the last
   decade of time.
5. Only one 1024² run per rule. The 1024² values are consistent with the
   smaller-L trends and with the sub-block check, but have no seed-to-seed
   error bar.
