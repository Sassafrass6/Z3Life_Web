# Frames: the 2x2 crossover, Day & Night wall pinning, the Life labyrinth and the HighLife transition

Re-runs ten of the asynchronous-rule runs from `asynclife/refine_rules.py` with their original
seeds (L = 256, 10⁴ updates per cell), six asynchronous Life runs with the seeding of
`asynclife/run_async.py`, and six HighLife runs (two from the coarse scan, four from the fine
sweep around α_c), and draws the configurations. All six HighLife runs reproduce the stored runs
exactly. `simulate_frames.py` checks each
trajectory against the stored runs: all ten 2x2 and Day & Night runs and the Life runs at
α = 0.80 and 0.94 reproduce them exactly. The Life runs at α = 0.10–0.70 are new (the stored
sweep covers only α ≥ 0.80) and use the same seeding formula.

| File | What it does | Time |
|---|---|---|
| `simulate_frames.py` | Runs 2x2 at α = 0.20, 0.235, 0.245, 0.255, 0.30; Day & Night at α = 0.28, 0.30, 0.32, 0.34, 0.40; Life at α = 0.10, 0.30, 0.50, 0.70, 0.80, 0.94; HighLife at α = 0.30, 0.90, 0.94, 0.96 (seeds 0 and 1), 0.98. Saves frames, unstable-cell masks, per-cell flip counts over the last 200 updates per cell, χ(τ) and ρ(τ), and movie frames → `frames_2x2.npz`, `frames_daynight.npz`, `frames_life.npz`, `frames_highlife.npz`. `python simulate_frames.py Life` runs one rule only | ~1.5 min (2x2 + Day & Night), ~45 s (Life), ~20 s (HighLife) on 2 cores |
| `plot_frames.py` | `fig_frames_2x2.png`, `fig_frames_daynight.png`, `fig_frames_life.png`, `fig_frames_highlife.png` | seconds |
| `make_movies.py` | `movie_2x2.gif` (α = 0.20, 0.245, 0.30), `movie_daynight.gif` (α = 0.30, 0.40), `movie_life.gif` (α = 0.10, 0.70, 0.94), `movie_highlife.gif` (α = 0.94, 0.96 seed 0, 0.96 seed 1) | seconds |

Colours: dead/live cells (2x2, Life) or the two states (Day & Night) in neutral greys, unstable
cells (those the rule would change if updated) in orange, flip rate on a single-hue log scale. In
the Life figure unstable cells are split into dead (light orange) and live (dark orange), so the
labyrinth's stripes stay visible; its time columns are 96 × 96 centre crops, because one-cell
stripes alias at whole-board scale.

What the figures show:

* **2x2.** At α = 0.20 the whole board is an active soup. At 0.235 the activity breaks into
  patches. At 0.245 a few active clusters survive among frozen debris. By 0.255 only isolated
  sites remain active (χ ≈ 3 × 10⁻⁴), and the board looks the same at 0.30. The flip-rate maps
  show where the activity is confined.
* **Day & Night.** At α ≤ 0.32 the walls straighten into staircase facets with no unstable
  cells, and the board freezes by τ ≈ 3000–3500 (zoom column). At α = 0.34 and 0.40 the walls
  stay ragged, are lined with unstable cells and keep moving; the flip-rate maps trace the walls
  as they sweep through the last 200 updates per cell.
* **Life.** At α = 0.10 and 0.30 the random soup turns, by τ ≈ 100, into a labyrinth of
  one-cell-wide live stripes (d ≈ 0.42–0.43) that keeps flickering everywhere (flip-rate map) but
  does not coarsen. At α = 0.50 labyrinth patches sit in an active soup (d = 0.387), at 0.70 and
  0.80 there is no labyrinth, only an active soup and then active patches among still lifes, and at
  0.94 (above α_c = 0.911) the board freezes into still lifes by τ ≈ 5000.
* **HighLife.** At α = 0.30 the board is a dense, very active soup (χ = 0.30) with no labyrinth,
  unlike Life. At 0.90 and 0.94 activity survives in patches among still lifes. At α = 0.96, right
  at α_c, the two seeds part ways late: seed 0 still has one active patch at τ = 10⁴, while seed 1
  freezes at τ ≈ 7900. At 0.98 the board freezes by τ ≈ 3100. The HighLife crops follow the
  activity: each is the 96 × 96 window with the most unstable cells in the last frame that has any.
