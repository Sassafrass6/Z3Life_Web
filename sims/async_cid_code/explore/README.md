# Searching for multiple asynchrony-induced transitions: Life vs Seeds

All rules are fixed (none depends on α); α only sets the probability that a cell is updated in
a step. Time τ is in updates per cell.

## Files

| File | What it does | Output |
|---|---|---|
| `screen.py` | First screen of five models (Life with a stripe order parameter, two Immigration variants, Life–Seeds competition, Brian's Brain); 128², α = 0.05–1, 2000 updates per cell | `screen.jsonl` |
| `followup.py` | Life–Seeds fine scan from Life-rich and Seeds-rich starts (L = 128, 256); three-species Life–Seeds–Brian's Brain ladder | `followup.jsonl` |
| `loop.py` | Seeds-rich starts down to α = 0.40 (closes the hysteresis loop) | `loop.jsonl` |
| `competition.py` | Life–Seeds rule with four interaction variants (`free`, `inhibS`, `inhibL`, `inhib2`); interface-velocity (`front`) and bulk (`bulk`) experiments | `front.jsonl`, `bulk.jsonl` |
| `characterize.py` | Fine interface velocity near α\* (strip heights 128 and 256, 4 seeds); both hysteresis branches at L = 256 with CID (LZ77) and ctx12 | `char_front.jsonl`, `char_branch.jsonl` |
| `fig_switch.py` | Summary figure | `fig_switch.png` |

`characterize.py` imports the compressors from `/home/claude/compress` (the `compress/` folder of
the code package).

## Rule

Three states: 0 empty, 1 Life species, 2 Seeds species. A Life cell follows B3/S23, counting only
Life neighbours. A Seeds cell follows B2/S, counting only Seeds neighbours (it always dies when
updated). An empty cell eligible for both births stays empty. The two species interact only by
competing for space.

## Results

* **First-order switch at α\* = 0.689 ± 0.002.** A Life|Seeds interface moves into Seeds below α\*
  and into Life above it. The velocity is linear through zero, v ≈ −0.9 (α − α\*), and α\* is the
  same for strip heights 128 and 256.
* **Hysteresis.**
  * Life, started in the majority, stays active up to α ≈ 0.70–0.72 (metastable just above α\*).
  * Seeds, started in the majority, stays active down to α ≈ 0.40–0.44, just above its own
    threshold of 0.3953.
  * Inside that range Life sometimes nucleates and takes over (α = 0.42, 0.50, 0.60 at L = 256;
    0.46, 0.48, 0.56 at L = 128).
* **Thresholds along α.** Seeds alone dies below 0.395, a directed-percolation-type transition.
  Seeds is metastable from there up to α\* and stable above it. Life is stable below α\*,
  metastable to about 0.72, and lost above that. Life's own transition at 0.911 is pre-empted.
* **CID.** The code length jumps at the switch (Life branch: 0.862 → 0.769 between α = 0.70 and
  0.72) and takes two values inside the hysteresis loop (0.86 on the Life branch vs 0.74 on the
  Seeds branch at α = 0.70). ctx12 shows the same. On the Life branch, ctx12's R also picks up the
  labyrinth order at low α (R = 0.86 at α = 0.40, rising to 0.945 at 0.64).
* **Interaction variants shift α\* but give no coexistence phase.** Blocking Seeds births next to
  Life moves α\* to ≈ 0.86, blocking Life births next to Seeds moves it to ≈ 0.55, and blocking
  both gives ≈ 0.73. Fronts never stall over a range of α. The inhibited variants make the
  bistability much wider.
* **Dead ends.**
  * Immigration colours stay segregated (≈ 0.95) at every α.
  * Brian's Brain survives alone only for α ≳ 0.92–0.95 and loses every competition with Seeds.
* **Still open.** Life's stripe (labyrinth) order ψ falls from 0.27 at α = 0.05 to zero at
  α ≈ 0.75, but these runs don't separate a transition from a crossover.

## Caveats

These are single runs per α for the branches (L = 256) and 2–4 seeds for the fronts. Nucleation
rates were not measured. Runs last 2000 updates per cell, so slow transients near thresholds can
show up as "both species active". The literature on multi-species Life variants has not yet been
checked for this specific competition.

## Prior work (literature check, 30 Nov 2026)

What exists:

* **α-asynchronous Life and ECAs.** Blok & Bergersen, PRE 59, 3876 (1999); Fatès,
  arXiv:nlin/0703044; Fatès & Morvan, arXiv:nlin/0405061 ("inactive-sparse" → "labyrinth"
  phase against α and topology). All of these transitions are continuous: DP or parity-conserving.
* **First-order transitions in probabilistic CAs with hysteresis.** Bagnoli, Boccara & Rechtman,
  PRE 63, 046116 (2001), arXiv:cond-mat/0002361: two absorbing states, a first-order line and a
  tricritical point. These are driven by transition probabilities, not by synchrony, and they
  separate absorbing states, not two active phases.
* **First-order transition across Life-like rule space with a metastable region.** Reia &
  Kinouchi, arXiv:1503.01350: robust to the update scheme, but the transition is across rules,
  not across α within one system.
* **Two-colour Life.**
  * Immigration (newborns take the majority colour).
  * p2life, Levene & Roussos, arXiv:cond-mat/0207679: both colours follow the same Life rule,
    with competitive birth and survival, synchronous updating.
* **Multi-rule Life.** Cotronei (UiT, ~2022): rules vary by step or by zone, synchronous, no
  phase-transition analysis.
* **"Competition of Cellular Automata Rules."** D. B. Brown, Complex Systems 1, 169–180 (1987).
  1D totalistic k = 2, r = 2 rules competing on a 300-site ring. Each site carries a value and a
  rule, and a "master rule" decides which neighbouring rule occupies a site. Updating is
  synchronous. The paper gives dominance tables, fixation and cycling, and class-2 "barriers"
  that contain class-3 rules. No phase transitions, no asynchrony, no 2D or Life-like rules.
  Adams, Zenil et al., arXiv:1512.07450, revisit two ECAs on one grid under "Global Rules", with
  no synchrony study.
* **Lattice ecology competition models.** Wendykier, Lipowski & Ferreira, arXiv:1010.2538:
  asynchronous updating, DP plus discontinuous transitions, not Life-like rules. Kalmykov et al.:
  coexistence of complete competitors.
* **Update scheme in spatial games.** Huberman & Glance; Grilo & Correia, IJCIS 2, 104 (2009):
  α-asynchronous updating changes cooperation levels.

* **Hobbyist multi-rule Life (ConwayLife forum "Rule request thread", 2016–2026).** Golly rule
  tables in which different states follow different rules: Life + HighLife ("HighLifeAndLife"),
  CoralLife, Life + B1c/S, HighPedestrianLife, a "zombie" rule. All are synchronous, studied only
  qualitatively (soups, patterns), and the conflict rules vary. One poster notes the species
  "don't really interact".

Checked and not found: two Life-like rules as competing species under α-asynchronous updating, or
any first-order, hysteretic switch between two active phases with the synchrony rate as the
control parameter. So the idea of two rules as species on one grid is not new: academic (Brown
1987, 1D) and hobbyist (2D, Golly). What appears new is tuning that competition with
synchrony and finding a first-order transition (α* = 0.689, hysteresis, nucleation, interface
velocity changing sign). Remaining gap: a broader physics search ("synchronous vs asynchronous" +
"interface" / "front propagation" in multi-species lattice models).

The labyrinth in asynchronous Life is known (Fatès & Morvan). Whether its stripe order vanishes
at a separate transition inside the active phase (ψ → 0 near α ≈ 0.75) is not settled by these
runs.

# Coordination-order rock-paper-scissors (rps.py, rps2.py)

Plain-text rules for a browser version: `RULES_coordination_rps.txt`.

* **rps.py (version 1, species-specific Life bodies, births gated by p_X = w_X / max w).** Almost
  everywhere only one species stays active, roughly the one with the largest birth weight. Two
  species coexist only along the lines where weights tie (A wins A–B ties, C wins A–C ties). The
  reason is that Life with gated births is subcritical, so a throttled species dies whatever the
  attacks do. The phase map barely depends on α.
* **rps2.py (version 2, colour-blind Life body, newborn type drawn from w).**
  * α = 0.5: the whole triangle is an active mixture.
  * α = 0.8: a frozen region (total density ≈ 0.02–0.03) along the B–C edge; some runs on that
    edge die completely. Activity recovers smoothly from w_A ≈ 0.1.
  * α = 1.0: the frozen region covers the bottom third and the C-rich side. Activity recovers
    from w_A ≈ 0.22 (sharper). Near vertex A the system is plain synchronous Life, which also
    freezes. So the active region is an island: frozen → active → frozen along a path from
    vertex A to the B–C edge.
  * A acts as a catalyst for activity, and the boundary moves with α, consistent with the
    coordination-order design (C's pincer strengthens with synchrony).
  * Caveats: L = 128, 1000 updates per cell, 1–2 runs per point. Whether the boundaries are
    sharp transitions or crossovers (newborn types are injected continuously, like a field) needs
    finite-size scaling.
* Files: `rps2_line.py` (scan along w_B = w_C), `fig_rps2.py` → `fig_rps2.png`.

# Coordination-order RPS, version 3 (rps3.py): inherited species, triangle weights the attacks

* **Rule.** Colour-blind Life body (B3/S23). A newborn takes the majority species of its three
  parents (a 1-1-1 tie is random), so a species that dies out stays out (absorbing). The cyclic
  attacks are the same as v2 (A converts B in one update; B kills C, two updates; C converts A by a
  pincer of fresh C cells), each succeeding with probability p_X = w_X / max(w), where
  (w_A, w_B, w_C) is the triangle point. L = 128, run to tau = 1000, initial empty 0.6, each species 0.133.
* **Path scan** (`rps3.py <alpha> <seed>` → `rps3_paths.jsonl`): the three edges and three medians
  (61 points), alpha = 0.2, 0.35, 0.5, 0.65, 0.8, 0.9, 1.0, 4 seeds. Figures:
  `python fig_rps3_paths.py cid shared` and `... cid per` → `fig_rps3_paths_cid_{shared,per}.png`.
  * The shared scale is dominated by alpha: CID 0.60 (active body) → 0.15 (nearly frozen), steepest
    between 0.8 and 0.9, which is the async-Life body's own transition (inherited).
  * At fixed alpha, structure above seed noise only for alpha = 0.5–0.8: B dies out in the A-rich
    half of the triangle. Along the A-median at alpha = 0.65, CID steps 0.56 → 0.51 where w_A
    passes ~0.2, together with rho_B → ~0.003 and B extinct in 50–75 % of runs. The boundary moves
    to w_A ~ 0.25 at 0.8; no B extinctions at alpha = 0.35 or 1.0 (2 % at 0.9). A and C never died out.
  * Open question: genuine extinction phase or finite-size extinction at L = 128. Needs L = 256
    and longer runs along the A-median.
* **Dense alpha sweep with time series** (`rps3_ts.py <alpha> <seed>` → `rps3_ts/*.npz` and
  `rps3_dense.jsonl`): alpha = 0.45, 0.50, 0.55, 0.60, 0.65, same 61 points, seeds 0–3.
  Each npz holds every step of the window tau 500–1000 (species densities, per-species and total
  activity) and CID / shuffled CID every 5 tau.
  `python analyze_rps3_ts.py` → `rps3_dense_fluct.jsonl` (per run: chi_X = N var(rho_X),
  N var(activity), N var(CID), integrated autocorrelation times) and `rps3_ts_summary.jsonl`
  (seed averages). Plot any key on the triangle with
  `python fig_rps3_paths.py <key> per rps3_dense_fluct.jsonl`.
  * Warning: the autocorrelation time of rho_B is ~55–60 tau against a 500-tau window, so chi_B
    from these runs is very noisy. Activity decorrelates in 1–2 tau. For a clean susceptibility
    peak, run much longer (tau ≳ 5000) along the A-median only.
