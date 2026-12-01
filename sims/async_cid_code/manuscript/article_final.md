# Hidden order at asynchrony-induced transitions in Life-like cellular automata: computable information density and its refinements

Nov 30, 2026 · @Crank Iloscari

## Abstract

We use the computable information density (CID), the Lempel–Ziv code length per site of a configuration, to study phase transitions that Life-like cellular automata undergo when their synchronous update is replaced by α-asynchronous updating, in which each cell applies the rule with probability α per step. Alongside CID we use a ladder of estimators: general-purpose coders, adaptive causal context models, and a space-time context model whose code length can be compared with an exact result. Because the update is a product of independent Bernoulli choices, the conditional entropy of the next configuration given the current one is exactly χ h₂(α) per cell, where χ is the fraction of unstable cells. In all eight rules studied, the space-time model never falls below this value, and its excess is accounted for by the cost of learning its 2⁹ contexts. For Life we recover α\_c = 0.911(2), with β, δ and ν∥ consistent with directed percolation (DP). A survey of seven further rules finds asynchrony-induced transitions in HighLife (α\_c ≈ 0.961) and Seeds (α\_c = 0.3953(5)), a sharp crossover in 2x2 (α ≈ 0.245), and wall pinning in Day & Night. Seeds and 2x2 are inverted: asynchrony destroys their active phase. Seeds has decay and spreading exponents (β = 0.53–0.58, δ ≈ δ′ ≈ 0.51, 2/z = 1.16) consistent with (2+1)-dimensional DP. CID relaxation times follow the activity in every absorbing-type transition. Context models sharpen the static signatures: the order beyond density, R, drops at α\_c three times further than with CID in Life, and the frozen debris of Life and HighLife has the same R = 0.40–0.41 for every α > α\_c. The R minimum CID shows in 2x2 is an estimator effect; with context models it becomes a kink. Near criticality, the context-model code length decays with the density exponent, not with δ. Synchronous benchmarks (the Domany–Kinzel automaton, Life ash, elementary rules and four coarsening classes) show that CID measures interface and motif density, not correlation length, and that context models expose order, such as the space-time structure of Rule 30, that CID misses.

## I. Introduction

Conway's Game of Life \[1, 2\] has been a statistical-mechanics problem almost since its publication. Dresden and Wong \[3\] and Schulman and Seiden \[4\] treated it as a many-body system. Schulman and Seiden added a stochastic "temperature" to the rule and found a phase transition in the density. Bak, Chen and Creutz \[5\] argued that Life self-organizes into a critical state, with power-law distributions of avalanche lifetimes after single-site perturbations. Bennett and Bourzutschky \[6\] questioned this. Subsequent finite-size studies \[7, 8\] concluded that Life is close to, but not at, a critical point. Mean-field analyses \[9\] predict an active fixed point at density d\* ≈ 0.37, whereas simulations on the square lattice settle into sparse "ash" with d ≈ 0.03. Reia and Kinouchi \[10\] interpret Life as a slightly subcritical nucleation process "at the border of extinction". Cornu and Hilhorst \[11\] measured a relaxation time growing as τ\_L ∝ L^z with z = 1.66 ± 0.05 before saturating.

Life is one point in a large rule space. Packard and Wolfram \[12\] studied two-dimensional cellular automata systematically, following Wolfram's four-class phenomenology for one-dimensional rules \[13, 14\]. Langton \[15\] proposed a parameter λ that places complex behaviour near an order–disorder transition in rule space. Here we restrict attention to *Life-like* (outer-totalistic, Moore-neighbourhood) rules, written Bxx/Syy in the notation popularized by Eppstein \[16\]: a dead cell is born if its number of live neighbours is in B, and a live cell survives if it is in S. Life is B3/S23. Excluding rules with birth on zero neighbours leaves 2¹⁷ rules. Well-studied relatives include HighLife (B36/S23), Seeds (B2/S), Day & Night (B3678/S34678) and Vichniac's annealing rule (B4678/S35678) \[17\]. Reia and Kinouchi \[18\] mapped this space with a mean-field control parameter and found a first-order transition between an absorbing vacuum and a high-density active phase.

The natural language for transitions into absorbing states is directed percolation (DP). Domany and Kinzel \[19, 20\] mapped one-dimensional probabilistic cellular automata onto Ising models in one dimension higher. Their two-parameter automaton (p₁, p₂) contains directed site and bond percolation, and is exactly solvable on the line p₂ = 1, where it reduces to annihilating random walkers ("compact DP"). Janssen \[21\] and Grassberger \[22\] conjectured that continuous transitions into a unique absorbing state with a one-component order parameter, short-range interactions and no extra symmetry belong generically to DP. The conjecture is extensively confirmed numerically \[23\] and was realized experimentally in turbulent liquid crystals in 2+1 dimensions \[24\]. Precise (2+1)-dimensional DP exponents are now available \[25, 26\]: β = 0.580(4), ν∥ = 1.287(2), ν⊥ = 0.729(1), δ = 0.4510(4), θ = 0.2307(2), z = 1.7665(2) \[26\].

Stochastic variants of Life connect it to this framework. Monetti and Albano \[27\] introduced stochastic rules and found discontinuous irreversible transitions between extinction and a chaotic living phase. A gentler perturbation changes only *when* cells update. Ingerson and Buvel \[28\] first showed that asynchronous updating can transform the patterns of simple rules. Bersini and Detours \[29\] found that fully asynchronous Life freezes into labyrinth-like fixed points on small grids. Schönfisch and de Roos \[30\] showed that synchronous and asynchronous updating share stationary states but differ in their basins of attraction, and that cycles occur only under synchronous updating.

Blok and Bergersen \[31\] introduced the α-asynchronous scheme used here, in which each cell is updated with probability s (our α) per step and time is rescaled by s. They found a continuous transition at s\_c(∞) = 0.9060 ± 0.0004 from finite-size scaling, with β = 0.595 ± 0.004, consistent with DP. Their dynamical exponents (δ = 0.25 ± 0.04, and 0.93 ± 0.02 for the temporal correlation exponent) deviated from DP, which they attributed to the many absorbing states, and they concluded that Life looks self-organized critical because synchronous updating happens to sit near s\_c. Fatès \[32\] later located the transition at α\_c = 0.911 ± 10⁻³ from the curvature of the activity decay, found a critical decay slope consistent with the DP value δ = 0.451, and reported asynchrony-induced transitions in several threshold variants of Life without critical values. In one-dimensional elementary automata, Fatès \[33, 34\] found nine rules with asynchrony-induced second-order transitions in the DP or parity-conserving classes. Reia and Kinouchi \[18\] compared synchronous, fully asynchronous and sequential updating across thousands of Life-like rules, measuring the final density. Asynchronous automata are reviewed in Ref. \[35\]. Other perturbations of Life include network rewiring \[36\], a conservative variant \[37\], an asynchronous multi-state rule that reproduces Life exactly \[38\], and asynchronous Life near criticality used as a probabilistic logic gate \[39\]. To our knowledge, critical values and exponents for asynchrony-induced transitions in Life-like rules other than Life have not been reported.

A parallel line of work quantifies order by information content. The entropy rate h of a stationary source bounds the code length per symbol of any lossless code (Shannon's source-coding theorem \[40\]), and the way finite-block entropies converge to h separates randomness from structure \[41\]. Lempel–Ziv parsing \[42, 43\] estimates h without a model of the source. Kaspar and Schuster \[44\] used it as a complexity measure for spatiotemporal patterns, and Zenil \[45\] used compressed lengths to cluster elementary automata into classes resembling Wolfram's. Martiniani, Chaikin and Levine \[46\] defined the *computable information density* (CID), the LZ77 code length per site of a configuration. They showed that it locates absorbing-state transitions and yields ν∥ without prior knowledge of the order parameter, and that dynamically reached absorbing states can be more ordered than typical ones ("hidden order"). Correlation lengths were later extracted from CID by decimation \[47\]. Compression has also been used to estimate entropies of biomolecular ensembles \[48\] and to follow the rise and fall of apparent complexity in mixing automata \[49\]. A second family of lossless coders predicts each symbol from a context of already-coded neighbours and charges −log₂ of the predicted probability. Context modelling with adaptive counts is the basis of bilevel image coding \[50\], and its cost for an unknown memoryless source is given by the Krichevsky–Trofimov (KT) estimator \[51\]; context-tree weighting \[52\] mixes contexts of all depths. For a Markov random field these coders converge to h much faster than LZ77, and for a cellular automaton a context drawn from the previous time step lets them learn the rule.

This paper is about the asynchrony-induced transitions. We use CID as the primary, model-free observable throughout, as in Ref. \[46\], and test each of its signatures against estimators that are tighter (context models) or exact (the space-time conditional entropy, which α-asynchronous updating fixes in closed form). We reproduce the Life transition and characterize it with all of these estimators. We then report asynchrony-induced transitions in HighLife, Seeds and 2x2 and a wall-pinning transition in Day & Night, and characterize the inverted Seeds transition with decay, spreading and stationary measurements. For each rule we report what CID shows, what the context models add, and where they disagree. A final results section summarizes synchronous benchmarks that calibrate what CID measures. Section II defines the models, Sec. III the estimators and observables, Sec. IV the asynchronous results, Sec. V the synchronous benchmarks, and Sec. VI discusses them.

## II. Models

### A. Life-like rules

We follow the notation of Fatès \[32\]. Cells c of the torus 𝓛 = (ℤ/Lℤ)² carry states σ\_c^t ∈ {0, 1}. N(c) is the Moore neighbourhood (the eight nearest and next-nearest cells), and the neighbour sum is

```latex
s_c^t \;=\; \sum_{c' \in N(c)} \sigma_{c'}^t \;\in\; \{0,1,\dots,8\}.
```

A Life-like rule B/S is specified by a birth set B and a survival set S, both subsets of {0, …, 8}. Its local transition function is

```latex
f(\sigma, s) \;=\; (1-\sigma)\,\mathbb{1}[s \in B] \;+\; \sigma\,\mathbb{1}[s \in S].
```

The rules studied are Life B3/S23, HighLife B36/S23, 2x2 B36/S125, Morley B368/S245, Maze B3/S12345, Day & Night B3678/S34678, Anneal B4678/S35678 and Seeds B2/S. Day & Night and Anneal are self-complementary: exchanging 0 and 1 maps the rule onto itself.

### B. α-asynchronous updating

At each time step t an update set Δ(t) ⊆ 𝓛 is drawn, each cell entering independently with probability α (the *synchrony rate*) \[31, 32\]. Then

```latex
\sigma_c^{t+1} \;=\; \begin{cases} f(\sigma_c^t, s_c^t), & c \in \Delta(t),\\[2pt] \sigma_c^t, & c \notin \Delta(t). \end{cases}
```

Equivalently, the configuration x^t = (σ\_c^t) is a Markov chain with product transition kernel

```latex
P(x^{t+1}\mid x^t) \;=\; \prod_{c\in\mathcal L}\Big[\alpha\,\delta_{\sigma_c^{t+1},\,f(\sigma_c^t,s_c^t)} + (1-\alpha)\,\delta_{\sigma_c^{t+1},\,\sigma_c^t}\Big].
```

For α = 1 this is the deterministic synchronous automaton. Every fixed point of the synchronous map (f(σ\_c, s\_c) = σ\_c for all c) is absorbing for all α. Periodic orbits of the synchronous map are not: for α < 1 they are broken up, consistent with Ref. \[30\]. Asynchronous updating destroys Life's blinkers, for example, but leaves blocks and beehives intact. Following Blok and Bergersen \[31\], we measure time in updates per cell,

```latex
\tau \;=\; \alpha\, t ,
```

so that runs at different α receive the same average number of rule applications per cell. Initial states are product (Bernoulli) measures with density d₀ = 0.35, or d₀ = 0.5 for Seeds and the self-complementary rules.

### C. Order parameters

The density and the activity \[32\] of a configuration x are

```latex
d(x) = \frac{1}{L^2}\sum_{c}\sigma_c, \qquad \chi(x) = \frac{1}{L^2}\sum_{c}\mathbb{1}\big[f(\sigma_c, s_c) \neq \sigma_c\big].
```

The activity χ is the fraction of *unstable* cells, those the rule would change if updated. It vanishes exactly on absorbing states and is the natural order parameter. For Seeds every live cell is unstable, and the empty lattice is the unique absorbing state. Near a continuous transition at α\_c we write Δ = |α − α\_c| and use the standard DP scaling forms \[23\]:

```latex
\chi_\infty \sim \Delta^{\beta}, \qquad \xi_\parallel \sim \Delta^{-\nu_\parallel}, \qquad \xi_\perp \sim \Delta^{-\nu_\perp}, \qquad \chi(\tau)\big|_{\alpha_c} \sim \tau^{-\delta}, \qquad \delta = \beta/\nu_\parallel .
```

For spreading from a localized seed, the survival probability P(τ), the mean number of live cells N(τ) and their mean squared distance from the origin R²(τ) obey

```latex
P(\tau)\sim\tau^{-\delta'},\qquad N(\tau)\sim\tau^{\theta},\qquad R^2(\tau)\sim\tau^{2/z},\qquad \theta = \frac{2}{z}-\delta-\delta' ,
```

in two spatial dimensions. In DP, rapidity-reversal symmetry gives δ′ = δ \[23\].

### D. An exact entropy rate

The product kernel above makes one information-theoretic quantity exact. Given x^t, the cells of x^{t+1} are independent. A stable cell keeps its state with certainty. An unstable cell changes with probability α. The conditional Shannon entropy of one step is therefore

```latex
\frac{1}{L^2}\,H\big(x^{t+1}\,\big|\,x^{t}\big) \;=\; \chi(x^t)\,h_2(\alpha), \qquad h_2(p) = -p\log_2 p-(1-p)\log_2(1-p).
```

It vanishes at α = 1 and on absorbing states, and for fixed α it is proportional to the order parameter. Because f depends only on the 3 × 3 block around c, a coder that predicts σ\_c^{t+1} from that block of x^t can reach this rate exactly in the limit of large lattices. Any excess measures what the coder fails to learn. We use this as a calibration that holds in every rule and at every α and τ, including during transients and in the active phase, where no other exact result is available.

## III. Estimators and observables

### A. Computable information density

A configuration x on an L × L torus (L = 2^m) is flattened to a sequence of length N = L² along a Hilbert curve, which preserves locality \[46, 53\]. The unrestricted LZ77 parsing \[43\] splits the sequence into C factors, each the longest substring that already occurred starting at an earlier position (overlaps allowed). We compute C exactly from a suffix array and the longest-previous-factor array. Following Ref. \[46\], the code length and CID are

```latex
\mathcal{L}(x) \simeq C\log_2 C + 2C\log_2\frac{N}{C}, \qquad \mathcal{K}(x) = \frac{\mathcal{L}(x)}{N}\Big/\Big\langle \frac{\mathcal{L}(b)}{N}\Big\rangle_{b\,\sim\,\mathrm{Bern}(1/2)^{N}} .
```

The normalization by the mean code length of fair-coin sequences of the same length fixes 𝒦 ≈ 1 for maximal disorder and removes the leading, slowly converging redundancy, which decays as ln ln N / ln N. For binary sequences 𝒦 bounds the entropy rate h from above as N → ∞. At low density LZ77 overestimates h: for Bernoulli(0.05) sequences of length 2¹⁵ it gives 0.344 against h = 0.286 (Appendix A). CID is our primary observable; where unqualified, 𝒦 means the LZ77 CID.

### B. A ladder of estimators

Every estimator below is a code length, hence an upper bound on the entropy, and each is normalized by its own mean on fair-coin data of the same shape, giving 𝒦\_E for estimator E.

*General-purpose coders.* We apply zlib (DEFLATE: LZ77 with a 32 kB window and Huffman coding \[54\]), bz2 (the Burrows–Wheeler block-sorting transform \[55\]) and lzma (LZ77 with a large window and adaptive range coding; preset 9, extreme) to the Hilbert-scanned sequence, packed one cell per byte.

*Causal context models (ctx\_k).* In raster order, cell c is predicted from a template T\_k of k already-coded neighbours: k = 4 (W, NW, N, NE), k = 8 (adding WW, NN, NWW, NNE) and k = 12 (adding four more cells at distance 2–3). Each of the 2^k contexts κ keeps adaptive counts n₀^κ, n₁^κ, and each symbol is charged with the KT estimator \[51\]. The total code length has the closed form

```latex
\mathcal{L}_{\rm KT}(x) \;=\; -\sum_{\kappa}\log_2 \frac{\Gamma\!\big(n_0^\kappa+\tfrac12\big)\,\Gamma\!\big(n_1^\kappa+\tfrac12\big)}{\pi\,\Gamma\!\big(n^\kappa+1\big)}, \qquad n^\kappa = n_0^\kappa+n_1^\kappa ,
```

which is the length an adaptive arithmetic coder achieves to within two bits, so no coder needs to be run. Its excess over the empirical conditional entropy is bounded by the KT regret,

```latex
\mathcal{L}_{\rm KT}(x) - \sum_\kappa n^\kappa\, h_2\!\Big(\frac{n_1^\kappa}{n^\kappa}\Big) \;\le\; \sum_{\kappa:\,n^\kappa>0}\Big(\tfrac12\log_2 n^\kappa + 1\Big).
```

This is the 2D analogue of the context models used for bilevel images \[50\]. Context models need no locality-preserving scan, and for a Markov random field whose range fits in the template they converge to h with a per-site excess of order 2^k log N / N, against ln ln N / ln N for LZ77.

*Space-time model (ĥ\_st).* To estimate the conditional entropy of Sec. II D, x^{t+1} is coded given the nine cells of the 3 × 3 block of x^t centred on each cell (512 contexts, periodic boundaries), with the same KT code length divided by N. A variant adds four causal neighbours from x^{t+1}; since those cells are conditionally independent given x^t, it can only add learning cost.

*Validation.* On Bernoulli(0.05) data ctx₄ gives 0.286 bits per site (h = 0.286), and on a first-order Markov chain 0.140 (h = 0.141). The general-purpose coders overshoot by 25–40% before normalization. For deterministic rules the space-time model gives 0.0017 bits per site, which is pure learning cost (Sec. V B).

### C. Null models

To separate order from composition we compare 𝒦\_E(x) with 𝒦\_E of randomized copies Πx.

- **Site shuffle.** A uniform permutation of cells, which preserves d. The ratio R\_E(x) = 𝒦\_E(x)/𝒦\_E(Π\_site x) is used throughout; R < 1 measures order beyond density.
- **Object shuffle.** The 8-connected components ("objects") of a frozen configuration are re-placed one by one at random positions. A placement is accepted only if the object and the configuration placed so far evolve independently over six generations of the rule, so the null is itself a stable configuration with the same object inventory.
- **Constellation shuffle.** As the object shuffle, but objects within 2m empty cells of each other move as one unit (m = 1, 2, 3).
- **Block (tile) shuffle.** Aligned b × b tiles (or length-b blocks in 1D) are permuted. Structure on scales below b survives.

The reduction relative to the site shuffle splits into a *composition* term and an *arrangement* term:

```latex
\underbrace{\mathcal K(\Pi_{\rm site}x)-\mathcal K(x)}_{\text{total}} = \underbrace{\mathcal K(\Pi_{\rm site}x)-\mathcal K(\Pi_{\rm obj}x)}_{\text{which objects}} + \underbrace{\mathcal K(\Pi_{\rm obj}x)-\mathcal K(x)}_{\text{where they sit}} .
```

### D. Structure and correlations

The radially averaged structure factor and pair correlation of spins S\_c = 2σ\_c − 1 are

```latex
S(k) = \Big\langle \frac{1}{L^2}\Big|\sum_c (S_c - \bar S)\,e^{i\mathbf{k}\cdot\mathbf{c}}\Big|^2 \Big\rangle_{|\mathbf k| \approx k}, \qquad C(r) = \frac{\langle (S_c-\bar S)(S_{c+\mathbf r}-\bar S)\rangle}{\langle (S_c-\bar S)^2\rangle}\Big|_{|\mathbf r|\approx r} .
```

They define two length scales: ℓ\_S = 1/⟨k⟩ from the first moment of S(k) over 0 < k ≤ π/2, and ℓ\_C, where C(r) first falls below ½. The interface density ρ\_w is the fraction of unlike nearest-neighbour bonds, and ℓ\_w = 1/ρ\_w. In the active phase we also compute S(k) of the activity field a\_c = 𝟙\[f(σ\_c, s\_c) ≠ σ\_c\] and fit an Ornstein–Zernike form S(k) = S₀/(1 + k²ξ⊥²) for k ≤ 0.6.

### E. Time scales and exponents

*Relaxation after a quench.* Following Ref. \[46\], time series of y = χ, d or 𝒦 from a random initial state are fitted to

```latex
y(\tau) = A\,e^{-\tau/\tau_r}\,\tau^{-\delta_{\rm eff}} + y_\infty ,
```

with A allowed to take either sign.

*Stationary fluctuations.* In the active phase we record χ every step, and 𝒦 of a fixed window at intervals. The autocorrelation time τ\_c is fitted from the normalized autocorrelation function at lags ≥ 1, which excludes the lag-0 spike from uncorrelated estimator noise. The divergence τ\_c \~ Δ^{−ν∥} gives ν∥.

*Local exponents.* For decay from a random state and for spreading from a seed we compute running slopes such as

```latex
\delta_{\rm eff}(\tau) = -\frac{d\ln \chi}{d\ln \tau}, \qquad \theta_{\rm eff}(\tau) = \frac{d\ln N}{d\ln \tau}.
```

At α\_c they tend to constants; away from it they drift, θ\_eff turning down on the absorbing side and up on the active side. α\_c is located where the late-time drift dθ\_eff/d ln τ changes sign. Spreading runs start from a 4 × 4 Bernoulli(½) seed on an unbounded plane, updating only the bounding box of live cells plus a margin. Decay exponents of 𝒦\_E are fitted over the same windows as those of χ and d.

### F. Finite-size, reproducibility and implementation checks

Every result was repeated at two or more lattice sizes (128² to 1024²), and fits are restricted to times in which the two largest sizes agree, typically while the relevant length is below L/10. Code lengths are compared only at equal N (Appendix A). The estimator comparisons regenerate configurations from the original random seeds; regenerated densities and CID values match the stored runs exactly (to five decimals). Sublattice-parallel Monte Carlo was checked against random-sequential updating (Appendix B), and the dedicated Seeds engine reproduces the generic rule engine trajectory for trajectory.

## IV. Asynchrony-induced transitions

### A. Survey

A coarse scan (α = 0.1–1.0, L = 256, 2 × 10⁴ steps) of the seven rules other than Life was followed by fine sweeps around each candidate transition, at L = 256 (3–9 runs per α) and L = 128 (3 runs), each lasting 10⁴ updates per cell. The estimators were then applied to regenerated configurations at L = 256: Life (19 values of α × 3 seeds, 4 × 10⁴ steps), the fine sweeps of HighLife, 2x2 and Day & Night, and the coarse scans of Morley, Maze and Anneal. Seeds was analysed at L = 512 (Sec. IV D). Table I summarizes the outcome. α\_c is the value at which half of the L = 256 runs survive; for 2x2, which never fully freezes, it is the peak of the relaxation time.

*Table I. Response of Life-like rules to α-asynchronous updating, and how each estimator marks it. R is the late-time ratio to the site shuffle (Sec. III C).*

| Rule | Active phase | Transition | α\_c (L = 256 / 128) | τ\_r(𝒦)/τ\_r(χ) | R, CID (LZ77) | R, context model (ctx₁₂) |
| --- | --- | --- | --- | --- | --- | --- |
| Life | α < α\_c | absorbing, DP-like | 0.911(2) | 1.00 | kink, 0.735 → 0.69 | step, 0.571 → 0.407 |
| HighLife | α < α\_c | absorbing, DP-like | 0.961 / 0.963 | 1.19 | kink, 0.70 → 0.68 | step, 0.52 → 0.40 |
| Seeds | α > α\_c | absorbing, DP | 0.3953(5) | 1.3 | minimum, 0.65 | minimum, 0.62 |
| 2x2 | α < α\_c | sharp crossover, no full absorption | 0.245 (τ\_r peak) | 1.14 | minimum, 0.88 | kink, then flat at 0.76 |
| Day & Night | α > α\_c (walls move) | wall pinning | 0.315 / 0.375 | 1.58 | no feature | no feature |
| Morley | none | freezes for all α < 1 | — | — | 0.57–0.64 | 0.45–0.50 |
| Maze | none | freezes for all α < 1 | — | — | 0.93–0.95, flat | 0.80 → 0.73 with α |
| Anneal | coarsens for all α | none | — | — | — | — |

&#91;image: Fig. 1\]

*Fig. 1. Asynchrony-induced transitions in HighLife, Seeds, 2x2 and Day & Night (rows). Columns: activity of surviving runs and survival fraction (L = 128, 256); static CID ratio R; relaxation times of χ and 𝒦 (L = 256); χ(τ) for each α with the DP slope τ^−0.451. Time in updates per cell. The Seeds row is from the survey; the refined α\_c = 0.3953 is in Sec. IV D.*

### B. Life

We ran 19 values of α between 0.80 and 0.98 at L = 128 (4 runs), 256 (3) and 512 (1), up to τ = 4 × 10⁴, and measured stationary fluctuations at L = 256 over 2 × 10⁵ steps per α. For α < α\_c the system reaches an active stationary state: patches of persistent activity drifting among still lifes. At smaller α (≈ 0.5) these grow into the labyrinth phase of Refs. \[29, 32\], with d ≈ 0.39. For α\_c < α < 1 activity dies and the lattice freezes into still lifes. Oscillators are destroyed, so unlike synchronous ash the frozen debris contains no blinkers.

**Critical point and exponents.** At L = 512 the board survives at α = 0.909 and is absorbed at 0.912. Fits of χ\_∞ = A(α\_c − α)^β with α\_c free give 0.9115 (L = 256) and 0.9135 (L = 512). We take α\_c = 0.911 ± 0.0015, in agreement with Fatès's 0.911 ± 0.001 \[32\] and slightly above Blok and Bergersen's extrapolated s\_c(∞) = 0.9060 ± 0.0004 \[31\]. Near α\_c, small lattices fall into the absorbing state by fluctuation: none of 4 at L = 128 survived at α = 0.906, and 1 of 3 at L = 256 survived at 0.909.

*Table II. Asynchronous Life, with exponents fitted at α\_c = 0.9100 / 0.9115 / 0.9130.*

| Quantity | Method | Measured | 2+1 DP \[26\] | Blok & Bergersen \[31\] |
| --- | --- | --- | --- | --- |
| β | stationary χ, L = 256 | 0.55 / 0.61 / 0.67 | 0.580 | 0.595 ± 0.004 |
| β | stationary χ, L = 512 | 0.51 / 0.65 / 0.75 | 0.580 |  |
| δ | χ(τ) at α = 0.909 / 0.912 | 0.40 / 0.60 | 0.451 | 0.25 ± 0.04 |
| ν∥ | autocorrelation of χ, L = 256 | 1.05 / 1.20 / 1.33 | 1.287 | 0.93 ± 0.02 |
| ν∥ | autocorrelation of 𝒦, 128² window | 0.93 / 1.05 / 1.16 | 1.287 |  |
| ν⊥ | activity-field ξ⊥ (6 → 18 sites) | 0.47 / 0.54 / 0.60 | 0.729 |  |

Within the α\_c uncertainty, β, δ and ν∥ (from χ) are consistent with DP. The two δ values bracket α\_c and straddle 0.451, in agreement with Fatès's slope \[32\]. ν⊥ is low, plausibly because ξ⊥ never exceeds about 18 sites. We do not reproduce Blok and Bergersen's non-DP dynamical exponents; their δ = 0.25 came from avalanche survival after perturbations, a protocol we did not use. The quench-relaxation route of Ref. \[46\] does not give ν∥ here: fits on the active side give effective exponents of only 0.5–0.8, and on the absorbing side τ\_r rises again toward α = 1, where the long transients of synchronous Life take over.

**What CID shows.** Relaxation times of 𝒦 and χ agree at every α, with τ\_r(𝒦)/τ\_r(χ) = 0.995 on average (range 0.87–1.08), and both peak at α\_c. Stationary 𝒦 autocorrelation times diverge with ν∥ = 0.93–1.16, comparable to χ (Table II). The stationary ratio R falls through the active phase (0.83 at α = 0.86, 0.71 at 0.909 for L = 512) and has a kink at α\_c: a local minimum for L = 128 and 256, a change of slope for L = 512. There is no sharp cusp of the kind found in the conserved lattice gas \[46\], where the number of absorbing states collapses to one at the critical density; here the active state and the frozen debris are built from the same still lifes. The occupation-field length ℓ\_C peaks at α\_c but changes only from 0.62 to 0.72 sites; the critical correlations live in the activity field.

&#91;image: Fig. 2\]

*Fig. 2. α-asynchronous Life, CID (dotted line: α\_c = 0.9115). Top: stationary activity χ with power-law fit; final density; R; occupation-field ℓ\_C. Bottom: quench relaxation times of χ, d and 𝒦; χ(τ) near α\_c with the DP slope; R(τ); composition and arrangement of the frozen debris.*

**What the context models add.** Figure 3(a) shows the late-time R of four estimators on the same configurations (L = 256, three seeds per α). Every estimator falls monotonically through the active phase and changes behaviour at α\_c, but the depth of the change differs. From α = 0.906 to the frozen phase, R falls from 0.735 ± 0.006 to 0.68–0.695 with CID, from 0.794 to 0.76–0.79 with lzma, from 0.649 to 0.548–0.555 with ctx₄, and from 0.571 ± 0.006 to 0.407 ± 0.002 with ctx₁₂. The step seen by ctx₁₂ is three times larger than that seen by CID: about 27 seed-to-seed standard deviations against 9. The one α at which seeds disagree (0.909, where 2 of 3 runs froze) has the largest spread (±0.07), as expected at α\_c on a finite lattice.

The context models also sharpen a statement about the frozen phase. With ctx₁₂, R of the frozen debris is 0.404–0.411 for every α from 0.912 to 0.98, flat to within the seed scatter; CID gives 0.68–0.695 with three times the scatter. The debris left by a run that crossed α\_c anywhere in this range is equally ordered, which is consistent with the object-level analysis below.

**Frozen debris.** For α ∈ \[0.909, 0.98\] the debris has d ≈ 0.025 and consists of 55–65% blocks and 14–21% beehives, then boats and loaves, with blocks becoming rarer as α → 1. The composition term is 0.067–0.072, comparable to synchronous ash (0.064). The arrangement and beyond-constellation terms vanish within ±0.004. With blinkers destroyed there are no traffic lights, and the only positional order of synchronous ash (Sec. V C) disappears with them.

**Decay at α\_c.** Near α\_c, 𝒦 decays much more slowly than χ because it mixes vanishing activity with slowly settling debris (Fig. 3(b)). The context models make this precise. Over 30 ≤ τ ≤ 3 × 10⁴, in six runs at α = 0.909 and 0.912, the decay exponent of 𝒦\_ctx12 equals that of the density to within ±0.006 (0.228 against 0.228, 0.298 against 0.293, 0.273 against 0.274, 0.317 against 0.311, 0.285 against 0.287 and 0.272 against 0.273), while CID gives 0.17–0.23, about 25% lower, and the activity decays with exponents 0.34–0.54 (Fig. 3(c)). The tightest coder therefore assigns a constant number of bits to each live cell as the system approaches its absorbing state. Static code lengths near α\_c behave as density-like observables, not as the order parameter, and their decay exponents should not be read as δ.

**Exact check.** On these configurations the space-time model (Sec. III B) never falls below the exact rate χ h₂(α) (1097 frames with at least 500 unstable cells). The ratio ĥ\_st/χh₂(α) has median 1.35 and approaches 1.10 at the largest χ. Its excess over the exact rate is a median 0.81 (range 0.60–1.00) of the KT regret bound, so the gap is learning cost and not missed structure (Sec. IV H). Adding four causal neighbours from x^{t+1} increases the code length by a factor of 1.9.

&#91;image: Fig. 3\]

*Fig. 3. α-asynchronous Life, estimator comparison (L = 256). (a) Late-time R = 𝒦\_E/𝒦\_E(Π\_site) for CID (LZ77), lzma, ctx₄ and ctx₁₂; mean and standard deviation of three seeds; for frozen runs R is measured on the frozen configuration. (b) Decay of χ, d, CID and 𝒦\_ctx12 at α = 0.909, each normalized to τ = 1. (c) Decay exponent of 𝒦 against that of d for runs at α = 0.906–0.912 (Life, filled) and 0.955–0.965 (HighLife, open); the line is equality.*

### C. HighLife

HighLife behaves as a shifted copy of Life. Its activity decays as τ^{−0.47} at α = 0.96, close to the DP δ, and τ\_r(χ) and τ\_r(𝒦) peak at 0.955 and 0.960. Survival near α\_c is close to a coin flip (6/9, 5/9, 3/9 and 4/9 runs at α = 0.955–0.970), so β is not determined. α\_c = 0.961 at L = 256 and 0.963 at L = 128.

All estimators repeat the Life picture (Fig. 4(a)). With CID, R in the active phase is 0.70–0.77 and that of the frozen debris 0.675–0.686, a kink rather than a step. With ctx₁₂, R falls through the active phase from 0.67 (α = 0.93) to 0.52 (0.96) and drops to 0.400–0.407 in every frozen run, including the run at α = 0.955 that froze below the median α\_c; the surviving run at α = 0.96 stays at 0.52. The frozen value is indistinguishable from Life's 0.404–0.411, although HighLife debris is sparser (d ≈ 0.020 against 0.025). In the two decay runs at α = 0.96 and 0.965, the ctx₁₂ decay exponents (0.359, 0.397) equal those of the density (0.363, 0.397), whereas CID gives 0.270 and 0.298 (Fig. 3(c), open symbols). The space-time model again never undershoots the exact rate (137 frames; median excess 0.82 of the KT bound).

&#91;image: Fig. 4\]

*Fig. 4. Late-time R by estimator for (a) HighLife, (b) 2x2, (c) Day & Night and (d) Maze, at L = 256. Dotted lines mark α\_c (2x2: the τ\_r peak; Day & Night: the pinning threshold at L = 256).*

### D. Seeds: an inverted transition

Seeds shows an inverted transition. The synchronous rule is chaotic, but with too little updating every live cell eventually dies. A live cell always dies when updated, and a dead cell is born only if exactly two neighbours are alive *at the moment it is updated*. We suggest, without having tested it, that synchronous propagation relies on coordinated births: with sparse updating a live cell is often removed before its partner's births occur, and propagation fails below α\_c. The empty lattice is the unique absorbing state, and χ (the live cells plus the dead cells with exactly two live neighbours) is a scalar order parameter with no extra symmetry, so the Janssen–Grassberger conjecture predicts DP.

We used four protocols:

1. **Decay** from a random state (d₀ = ½, L = 512, 3–5 runs per α, α = 0.389–0.400, up to τ = 1.5 × 10⁴). Late-time slopes beyond τ ≈ 2000 are dominated by a few large clusters, so δ\_eff is fitted for 300 ≤ τ ≤ 3000.
2. **Spreading** from a 4 × 4 seed: 3000 runs per α for α = 0.390–0.400, up to τ = 3000.
3. **Stationary density** above α\_c (L = 512, α = 0.396–0.44).
4. **Stationary fluctuations** (L = 256, α = 0.40–0.44, 4 × 10⁴ updates per cell, with 𝒦 recorded on a 128² window).

The drift of δ\_eff changes sign at α = 0.3954 (decay), and that of θ\_eff at α = 0.3951 (spreading) (Fig. 5). Hence

```latex
\alpha_c = 0.3953 \pm 0.0005 .
```

The coarse survey had placed the transition at 0.392. That estimate was biased low: at α = 0.394, L = 256 lattices were still active at τ = 10⁴ only because subcritical decay is very slow there. At L = 512, two of three such lattices were absorbed by τ = 1.5 × 10⁴, and all spreading runs at α ≤ 0.394 have θ\_eff turning negative.

*Table III. Asynchronous Seeds. Ranges correspond to α\_c − 0.0005 / α\_c / α\_c + 0.0005.*

| Exponent | Protocol | Measured | 2+1 DP \[26\] |
| --- | --- | --- | --- |
| β | stationary χ, L = 512 | 0.53 / 0.56 / 0.58 | 0.580(4) |
| δ | decay from random state | 0.51 | 0.4510(4) |
| δ′ | survival of a seed | 0.52 | 0.4510(4) |
| θ | live cells grown from a seed | 0.17 | 0.2307(2) |
| 2/z | R²(τ) of a seed | 1.16 | 1.1322(1) |
| ν∥ | autocorrelation of χ | 1.12 / 1.08 / 1.04 | 1.287(2) |
| ν∥ | autocorrelation of 𝒦 | 1.20 / 1.16 / 1.11 | 1.287(2) |

The results are consistent with (2+1)-dimensional DP. β and 2/z agree directly, and δ ≈ δ′, as rapidity reversal requires. The scaling relation β = δν∥ holds closely: 0.555 against 0.512 × 1.082 = 0.554. The spreading exponents vary rapidly with α: δ′ goes from 0.53 at α = 0.395 to 0.47 at 0.396, and θ from 0.16 to 0.26. At α = 0.396, 0.0007 above our central α\_c, (δ′, θ, 2/z) = (0.47, 0.26, 1.13), all within 0.03 of DP, so the offsets in Table III are within the α\_c uncertainty. As for Life, ν∥ from fluctuations is low (1.04–1.20). The closest point is Δ ≈ 0.005 (an L = 256 lattice at α = 0.396 was absorbed during the run), and the runs span only about 40 autocorrelation times, which biases τ\_c low closest to α\_c.

**What CID shows.** In the stationary state R rises monotonically from 0.64 at α = 0.396 to 0.90 at α = 0.44, so static CID marks α\_c with a minimum: the chaotic phase far above α\_c is almost random, and structure appears only as the transition is approached. This is the opposite of Life, where R falls toward the transition from the active side and the frozen phase is the more ordered one. CID autocorrelation times diverge with an exponent comparable to that of χ (1.11–1.20 against 1.04–1.12); the point-by-point ratio τ\_c(𝒦)/τ\_c(χ) scatters between 0.8 and 1.5, reflecting the noise of a 128² window.

&#91;image: Fig. 5\]

*Fig. 5. Asynchronous Seeds. Top: local exponent δ\_eff(τ) for decay from a random state (L = 512); θ\_eff (solid) and δ′\_eff (dashed) for spreading from a 4 × 4 seed (3000 runs per α); local exponent of R²(τ). Bottom: stationary χ vs α − α\_c with β fit; stationary autocorrelation times of χ and 𝒦 (L = 256); d, 𝒦 and R vs τ at α = 0.395. Black lines: (2+1)-dimensional DP values.*

**What the context models add.** Table IV and Fig. 6 give the stationary code lengths and ratios by estimator (L = 512, seed 0, mean of the last three frames). Every estimator places its R minimum at α\_c, so the static signature does not depend on the coder. Its depth does: 0.62 for ctx₁₂ against 0.65 for CID and 0.72 for lzma. ctx₁₂ is the tightest bound at every α, 30% below CID at α = 0.395 and 13% below at 0.44.

*Table IV. Stationary asynchronous Seeds at L = 512: code lengths 𝒦\_E and ratios R\_E by estimator.*

| α | χ | 𝒦 (LZ77) | 𝒦\_ctx12 | R, LZ77 | R, lzma | R, ctx₄ | R, ctx₁₂ |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 0.395 | 0.022 | 0.075 | 0.052 | 0.652 | 0.720 | 0.690 | 0.616 |
| 0.398 | 0.048 | 0.143 | 0.107 | 0.715 | 0.815 | 0.744 | 0.682 |
| 0.40 | 0.065 | 0.188 | 0.144 | 0.751 | 0.834 | 0.768 | 0.711 |
| 0.41 | 0.115 | 0.297 | 0.242 | 0.818 | 0.882 | 0.825 | 0.781 |
| 0.42 | 0.158 | 0.384 | 0.323 | 0.862 | 0.923 | 0.864 | 0.827 |
| 0.44 | 0.207 | 0.474 | 0.410 | 0.903 | 0.946 | 0.899 | 0.872 |

At α = 0.395, decay from a random state gives d \~ τ^{−0.495} and χ \~ τ^{−0.495}. The code length decays as τ^{−0.41} for CID, zlib and lzma, τ^{−0.45} for bz2, and τ^{−0.44}, τ^{−0.46} and τ^{−0.46} for ctx₄, ctx₈ and ctx₁₂. R decays slowly, as τ^{−0.07}, for both CID and ctx₁₂, so order beyond density accumulates gradually at criticality. In Seeds the density decays with the order parameter, and the context models come closest to its exponent, as they do to the density exponent in Life.

Seeds is the cleanest test of the exact rate, because every live cell is unstable and the active phase is homogeneous. Over all frames with a successor (α = 0.391–0.44), ĥ\_st/χh₂(α) is 1.04 on average (range 1.01–1.41) and never below 1; the larger ratios occur when few cells are unstable and the 512 contexts are poorly sampled. Adding causal neighbours from x^{t+1} raises the ratio to 1.15.

&#91;image: Fig. 6\]

*Fig. 6. Asynchronous Seeds, estimator comparison (L = 512). From left: stationary R by estimator; stationary code lengths 𝒦\_E; space-time code length against the exact rate χ h₂(α) for every frame; decay of 𝒦\_E and of the density at α = 0.395, with fitted exponents.*

### E. 2x2: a crossover with a misleading CID minimum

In 2x2 the activity falls about 1000-fold between α = 0.18 (χ = 0.28) and 0.30 (χ = 2 × 10⁻⁴), yet no run froze completely within 10⁴ updates per cell. Whether this is a sharp crossover or a transition into a phase with rare residual activity remains open. Both relaxation times peak sharply at α = 0.245.

With CID, R has a pronounced minimum at the crossover at both L (0.880 at α = 0.24 for L = 256, rising to 0.92 by α = 0.27); taken alone, this would be the clearest static CID signature of any transition in this study. The context models do not reproduce it (Fig. 4(b)). R\_ctx12 falls monotonically from 0.949 at α = 0.18 to 0.790 at 0.245 and 0.760 at 0.255, and is flat (0.761–0.762) from there to 0.30. ctx₄ has only a shallow minimum (0.835 at α = 0.25, 0.848 at 0.27), and lzma follows CID. The rise of the LZ-type ratios beyond the crossover therefore comes from the estimators, not from the configurations. We have not isolated the mechanism. The likely origin is the slow, density-dependent convergence of LZ coders (Appendix A): the density falls from 0.09 to 0.04 across this range, and the KT coder, which is unbiased at any density, shows no rise. The crossover remains visible to every estimator, but as the point where the order beyond density stops changing (χ < 0.013 for α ≥ 0.255) rather than as a minimum.

At α = 0.245 the decay exponents are 0.33 (χ), 0.23 (d), 0.13–0.15 (LZ-type) and 0.18 (ctx₁₂). The space-time model stays above the exact rate (193 frames, median excess 0.80 of the KT bound).

### F. Day & Night: wall pinning

Day & Night shows a different transition. For α ≤ 0.30 domain walls become smooth and freeze, leaving a mixed-density configuration with χ = 0. For α ≥ 0.35 the walls stay rough and keep coarsening. The threshold shifts from 0.315 (L = 256) to 0.375 (L = 128), so smaller lattices freeze more readily. Its "activity" is wall activity that decays as domains grow, with no stationary state. CID does not mark the transition: τ\_r(𝒦) does not peak there, and R shows no feature.

The context models do not change this verdict (Fig. 4(c)): R\_ctx12 is 0.06–0.09 at every α, noisy, with no feature at 0.315. They do improve the coarsening exponent. In the active runs at α = 0.32 and 0.34, the code length decays as τ^{−0.434} and τ^{−0.442} with ctx₁₂ (τ^{−0.385} and τ^{−0.394} with ctx₄), against τ^{−0.33} with CID and lzma; the density is constant, and χ decays as τ^{−0.74} and τ^{−0.69}. For curvature-driven coarsening the wall density decays as t^{−1/2} \[56\], and in the synchronous rule R decays as t^{−0.43} (Sec. V C). The context model comes closer to the expected interface exponent, consistent with code length being nearly proportional to wall density (Sec. V D).

### G. Morley, Maze and Anneal

Morley and Maze freeze for every α < 1: Morley within a few thousand updates per cell into very sparse debris (d = 0.001–0.006), and Maze within 20–150 updates per cell into a maze with d ≈ 0.555. Anneal coarsens at every α, only its speed depending on α; by 2 × 10⁴ steps most L = 256 runs with α ≥ 0.4 have reached a single domain, so their late-time ratios are not meaningful.

Maze shows the clearest difference between estimators among the non-transitional rules (Fig. 4(d)). CID gives R = 0.93–0.95 at every α, as in the synchronous rule: the maze compresses only 5–7% below its shuffle. The context models give R\_ctx12 = 0.800 at α = 0.1, falling steadily to 0.730 at α = 1, and R\_ctx4 from 0.830 to 0.762. The maze is locally constrained, so a context of a few neighbours predicts much of it, and it becomes steadily more regular as the update becomes more synchronous. String matching along a Hilbert curve sees neither the constraint nor the trend. For Morley debris R is 0.57–0.64 with CID and 0.45–0.50 with ctx₁₂, rising slightly with α in the latter.

### H. The exact rate across all rules

Figure 7 collects the space-time check over all seven rules at L = 256: 1809 frames with at least 500 unstable cells and α < 1. Not one falls below χ h₂(α). The median ratio ĥ\_st/χh₂(α) is 1.12–1.61 depending on the rule, approaching 1.08–1.10 at the largest χ and rising at small χ, where few contexts carry unstable cells. Subtracting the KT regret bound overcorrects slightly, to 0.85–0.97 of the exact rate (median per rule), so the exact rate is bracketed from both sides. The excess itself is 0.80–0.91 of the regret bound (median per rule), with a total range of 0.60–1.03. The space-time context model therefore extracts all of the dynamical entropy that the rule leaves, without being told the rule, and the remaining gap is the learning cost that a finite lattice imposes. Adding four causal neighbours from x^{t+1} always makes the estimate worse (by a factor of 1.2–2.3, median per rule), as conditional independence requires.

&#91;image: Fig. 7\]

*Fig. 7. (a) Space-time code length ĥ\_st divided by the exact conditional entropy χ h₂(α), against χ, for every frame with at least 500 unstable cells (L = 256, α < 1). (b) Excess over the exact rate divided by the KT regret bound Σ\_κ(½ log₂ n^κ + 1)/N.*

## V. Synchronous benchmarks

The asynchronous results rest on an interpretation of what CID and its refinements respond to. This section summarizes the synchronous tests that fix that interpretation.

### A. Domany–Kinzel automaton

The Domany–Kinzel automaton \[19\] is defined on a 1+1-dimensional tilted lattice by

```latex
P\big(\sigma_i^{t+1}=1\big) = p_{n}, \qquad n = \sigma_i^t + \sigma_{i+1}^t,\qquad p_0 = 0 .
```

The line p₁ = p₂ is directed site percolation (p\_c = 0.705489 \[57\]), the curve p₂ = p₁(2 − p₁) is bond percolation (p\_c = 0.644700), and (p₁, p₂) = (½, 1) is compact DP. On the site-DP line (L = 2¹⁵), relaxation times of the density and of 𝒦 coincide at every p on the absorbing side and give ν∥ = 1.61 ± 0.01 and 1.58 ± 0.01, against the (1+1)-dimensional value 1.734 \[57\]; the common shortfall reflects corrections to scaling at |p − p\_c| ≥ 0.006, not the estimator. On the active side, stationary autocorrelation times (L = 2048, 8 runs, about 270 τ\_c) give ν∥ = 1.78 ± 0.02 (density) and 1.76 ± 0.08 (𝒦) for p − p\_c ≤ 0.05.

In the active steady state R falls from 1.00 at p ≥ 0.8 to 0.84 at p − p\_c = 0.006, independently of L between 2¹² and 2¹⁵. The block-shuffle length at which half the gap is recovered is ≈ 4–5 sites at every p, however; a fit gives "ν⊥" = 0.04 ± 0.04 against 1.097. The CID excess is carried by short-range structure whose strength grows near p\_c; it does not track ξ⊥. Along the critical line, density decay exponents are 0.155–0.169, against δ = 0.159. At the compact-DP endpoint the density stays at ½ while 𝒦 decays as t^{−0.41} and R reaches 0.03 by t = 3 × 10⁴: order invisible to the density but visible to CID.

### B. Elementary automata

Rule 30 maps the uniform Bernoulli measure onto itself, so single rows remain incompressible for every estimator (𝒦 = 1.00 for CID and ctx₁₂ after 4000 steps). A 256 × 256 space-time window has true information content of about (L + 2T)/LT ≈ 0.01 bits per site, yet CID reaches only 0.86 (0.95 for the linear Rule 90), and lzma 0.76 (0.93). A context model whose template includes the previous time row learns the rule: ctx₈ gives 0.033 for Rule 30 and 0.042 for Rule 90. Coding a row given the previous row costs 0.0017 bits per site for every deterministic rule, which is the KT cost of learning eight contexts. Self-organizing rules compress under every estimator: row CID falls to 0.12 (Rule 110), 0.06 (Rule 184, with the density conserved at ½) and 0.49 (Rule 54), and ctx₁₂ to 0.10, 0.05 and 0.43.

### C. Life ash and Life-like rules

On 512² tori, soups with d₀ ∈ \[0.12, 0.70\] settle within 600–11 000 generations into ash with d = 0.028–0.029 and R ≈ 0.71. The census is 33% blocks, 33% blinkers, 19% beehives, and 6% each loaves and boats. Of the CID reduction relative to the site shuffle (0.066), 96% is composition. The arrangement term is 0.0024 ± 0.0003 over 21 soups, about 10 standard errors from zero. Object-centre pair counts are enhanced 3.0× at separation ≈ 4.2 and 1.7× at 6.0, the blinker spacings of the traffic light (four blinkers from one T-tetromino); 35% of all blinkers sit in traffic lights. Moving constellations within 2 (4) empty cells as units removes the arrangement term: 0.0031 ± 0.0006 falls to 0.0004 ± 0.0005 (0.0000 ± 0.0005).

*Table V. Synchronous Life-like rules, L = 1024 (one board; d and R at the end of the run or at t = 3 × 10⁴).*

| Rule | Behaviour | d | R (CID) |
| --- | --- | --- | --- |
| Life B3/S23 | sparse ash | 0.029 | 0.70 |
| HighLife B36/S23 | sparse ash | 0.020 | 0.66 |
| 2x2 B36/S125 | sparse debris, long-period oscillators | 0.022 | 0.85 |
| Morley B368/S245 | very sparse ash | 0.005 | 0.63 |
| Maze B3/S12345 | dense maze within \~600 generations | 0.554 | 0.93 |
| Seeds B2/S | chaotic | 0.211 | 0.99 |
| Day & Night B3678/S34678 | coarsening | — | R \~ t^{−0.43} |
| Anneal B4678/S35678 | coarsening | — | R \~ t^{−0.39} |

For every non-coarsening rule, d and the composition term are flat in L from 256² upward. R drifts downward slowly (Life: 0.759, 0.733, 0.709, 0.696 for L = 128–1024), and sub-blocks cut from one settled 1024² board reproduce the drift, so it is an estimator effect of sequence length (Appendix A). The coarsening rules have no L-independent end state; at fixed times all L ≥ 256 agree to within 0.01 until t ≈ 10³–3 × 10³.

&#91;image: Fig. 8\]

*Fig. 8. Synchronous Life ash, 512² tori. Top: ash density and generations to settle vs initial density d₀; 𝒦 of the ash and its site- and object-shuffled nulls; decomposition of the CID reduction into composition and arrangement; census. Bottom: 𝒦 and density during evolution; R vs time; object pair-count ratio (ash/object-shuffled) with traffic-light spacings marked; arrangement term vs constellation merge distance (d₀ = 0.35).*

### D. Coarsening classes

With spins S\_c = 2σ\_c − 1 and H = −J Σ⟨cc′⟩ S\_c S\_{c′}, we use non-conserved (Glauber) heat-bath dynamics with flip probability

```latex
W(\Delta E) = \frac{1}{1 + e^{\Delta E / k_B T}} ,
```

and conserved (Kawasaki) nearest-neighbour exchange with the same acceptance, both at T = 1.2 J/k\_B ≈ 0.53 T\_c, together with the voter model and Vichniac's Anneal CA \[17\]. Expected interface densities are ρ\_w ∼ t^{−1/2} for curvature-driven coarsening, t^{−1/3} for conserved dynamics \[56, 58\], and 1/ln t for the voter model \[59\]. For thermal runs the S(k), ρ\_w and 𝒦 of an equilibrated single domain are subtracted. Table VI compares growth exponents n (ℓ \~ t^n) from four definitions of ℓ, fitted at L = 1024 while ℓ\_w ≤ L/10. "Calibrated CID" converts 𝒦 to ρ\_w using a cubic fit of ln ρ\_w against ln 𝒦 from the other three models (leave one out).

*Table VI. Growth exponent n; ± is the spread over one 1024² and two 512² runs.*

| Model | ℓ\_w (walls) | ℓ\_S | ℓ\_C | raw 𝒦 | calibrated 𝒦 | Theory |
| --- | --- | --- | --- | --- | --- | --- |
| Glauber, T = 1.2 | 0.47 ± 0.01 | 0.46 ± 0.01 | 0.49 ± 0.02 | 0.41 ± 0.03 | 0.49 ± 0.03 | 1/2 |
| Anneal CA | 0.45 ± 0.01 | 0.44 ± 0.03 | 0.48 ± 0.01 | 0.37 ± 0.02 | 0.43 ± 0.01 | 1/2 |
| Kawasaki, T = 1.2 | 0.17 ± 0.01 | 0.13 ± 0.01 | 0.20 ± 0.01 | 0.12 ± 0.01 | 0.17 ± 0.01 | 1/3 (late) |
| Voter | 0.10 ± 0.01 | 0.34 ± 0.01 | 0.26 ± 0.01 | 0.08 ± 0.01 | 0.12 ± 0.01 | none (log) |

Raw CID exponents fall 0.05–0.08 below the wall exponents, because 𝒦 behaves as ρ\_w ln(1/ρ\_w) rather than ρ\_w. At matched ρ\_w the four models give the same 𝒦/ρ\_w to within 2–5%, so CID carries almost no information beyond the interface density. The structure factor does: its scaled tail follows Porod's law, S \~ k^{−2.96} (Glauber) and k^{−2.94} (Anneal), but k^{−1.99} for the rough-walled voter model. Kawasaki's S(k) rises at small k (slope +1.7, toward k⁴) to a peak at kℓ ≈ 1. The voter model has no single growth exponent, and 1/ρ\_w is linear in ln t (R² = 0.993). Kawasaki's local exponent is still rising at t = 2 × 10⁴, when domains span about 11 sites.

&#91;image: Fig. 9\]

*Fig. 9. Four coarsening classes (L = 1024 solid, 512 dotted). Top: background-subtracted interface density ρ\_w and 𝒦 vs time; local exponents with the end of the size-safe window marked. Bottom: 1/ρ\_w vs ln t; 𝒦 vs ρ\_w showing collapse of all four models; 𝒦 per unit interface density vs time.*

## VI. Discussion

### A. CID at asynchrony-induced transitions

In every absorbing-type transition studied (Life, HighLife, Seeds and the 2x2 crossover, as in the Domany–Kinzel benchmark), CID relaxation times follow those of the activity, with τ\_r(𝒦)/τ\_r(χ) between 1.0 and 1.3, and CID locates α\_c without reference to χ, as Ref. \[46\] found for conserved lattice gases. Stationary CID fluctuations give ν∥ comparable to that of χ in Life and Seeds. These are the most robust results of the CID programme here, and they hold for every estimator we tried.

The static signature depends on the type of transition, and here the estimator matters. For Life and HighLife, where active and frozen states are built from the same still lifes, CID shows only a kink, while the context model shows a step three times larger and a frozen-phase value that does not depend on α. For Seeds, whose active phase far above α\_c is close to random, every estimator has a minimum at α\_c. For 2x2, the CID minimum is not reproduced by the context models and is most likely an artifact of LZ coders at low density; the context models replace it with a kink where the order beyond density stops changing. For Day & Night, where walls pin rather than activity dying, no estimator shows the transition. A CID minimum should therefore be confirmed with a coder that is unbiased at the relevant density before it is read as structure.

### B. What the estimators measure

LZ77 detects order by repeated substrings. Across the synchronous benchmarks CID responds to the density of local structure: which small motifs occur and how many interfaces separate domains. Its code length collapses onto a single function of ρ\_w for four coarsening classes; the CID excess of the DK active phase is recovered by 4–5-site block shuffles at every p; and the order in Life ash is 96% composition. Order spread over long wavelengths produces few exact repeats and contributes little. The decimation method of Ref. \[47\] may recover ξ⊥ where our block shuffles did not; we have not tested it.

The context models measure something closer to the entropy rate, and two results show where this matters. First, near criticality the ctx₁₂ code length is proportional to the density, run by run, in Life and HighLife, and tracks it closely in Seeds: a fixed cost in bits per live cell. Static code lengths are thus density-like observables. Their decay exponents approach δ only when the density decays with the order parameter (Seeds, where every live cell is unstable); in Life and HighLife they measure the settling of debris. CID's exponents fall about 25% below either, because LZ77 converges slowly. Second, order that is a local constraint (Maze) or a deterministic rule (Rule 30) is nearly invisible to string matching but is captured by a context of a few cells, in space for Maze and in time for Rule 30.

The space-time model goes one step further. For α-asynchronous updating it reaches the exact conditional entropy χ h₂(α) up to a learning cost that the KT bound accounts for, in every rule and at every α. Two consequences follow. A rule-blind coder can identify, from data alone, the stable and unstable cells of a configuration (the contexts with zero and non-zero conditional entropy), and hence the order parameter. And the residual gap between ĥ\_st and χh₂(α) is a calibrated measure of finite-size learning cost, which could be used to correct static estimators in the same way.

### C. Asynchrony in Life-like rules

Our α\_c = 0.911(2) for Life agrees with Fatès \[32\]. It differs by 0.005 from the finite-size extrapolation of Blok and Bergersen \[31\], whose individual 128² fit (0.9083) is closer. Both our β and theirs are consistent with DP. Their non-DP dynamical exponents came from a perturbation (avalanche) protocol; with decay and stationary-fluctuation protocols we find δ and ν∥ consistent with DP within the α\_c uncertainty. A direct comparison of protocols on the same lattices would settle whether the difference is one of protocol or of corrections to scaling.

Asynchrony acts in both directions in Life-like rules. Near α = 1 it breaks oscillators and injects disorder, creating an active phase below α\_c (Life, HighLife). At smaller α it breaks coordinated birth fronts and removes an active phase (Seeds, 2x2). Seeds is the cleanest case: it has a unique absorbing state and a scalar order parameter, and its exponents are consistent with (2+1)-dimensional DP, as the Janssen–Grassberger conjecture predicts. Life and HighLife leave frozen debris with the same order beyond density (R\_ctx12 ≈ 0.40–0.41), and in Life that order is entirely compositional. Day & Night falls outside this picture: its transition separates rough, moving walls from smooth, pinned ones, and the strong size dependence of its threshold suggests a depinning-type transition rather than DP.

### D. Limitations

The uncertainty in α\_c (±0.0005 for Seeds, ±0.0015 for Life) dominates the exponent errors. Measuring ν∥ to ±0.05 would require α\_c to ±10⁻⁴, which means decay runs to τ ≈ 1.5 × 10⁵ on 2048² lattices: about 35 CPU-hours with vectorized NumPy, and well under one hour with bit-packed compiled code. Survival near α\_c in HighLife and Seeds was sampled with 3–9 runs per point. The estimator comparisons for HighLife, 2x2, Day & Night and the non-transitional rules use one run per α at L = 256, and those for Seeds one run per α at L = 512; only Life has three seeds. Whether 2x2 eventually freezes at α > 0.245 is open. All code lengths carry a length-dependent bias, slowly converging for LZ-type coders (Appendix A) and of order 2^k log N / N for context models, so only comparisons at equal N are meaningful. We have not tried context-tree weighting \[52\] or larger space-time templates, which would trade learning cost against reach.

## VII. Conclusions

The computable information density is a reliable, model-free detector of asynchrony-induced transitions in Life-like cellular automata. Its relaxation times track the order parameter, its fluctuations give ν∥ comparable to that of the activity, and its static value marks the transition. Using it, we confirm the Life transition at α\_c = 0.911(2) and identify transitions in HighLife (α\_c ≈ 0.961), Seeds (α\_c = 0.3953(5)), 2x2 (a crossover at α ≈ 0.245) and Day & Night (wall pinning). The Seeds transition is inverted, with the active phase above α\_c, and its exponents are consistent with (2+1)-dimensional directed percolation.

Tighter estimators refine each of these signatures. Context models turn CID's kink in Life and HighLife into a sharp step, reveal that the frozen debris has the same order beyond density at every α > α\_c, remove a spurious CID minimum in 2x2, and show that static code lengths at criticality scale with the density rather than with the activity. A space-time context model reproduces the exact conditional entropy χ h₂(α) of α-asynchronous updating in every rule, to within a learning cost it can bound. Natural next steps are a high-precision determination of α\_c and ν∥ for Seeds, the long-time fate of 2x2, the universality class of the Day & Night pinning transition, and the use of the exact rate to calibrate static estimators.

## Appendix A: Length dependence of the CID estimator

LZ77 approaches the entropy rate only as ln ln N / ln N \[46\]. The normalization in Sec. III A pins 𝒦 = 1 for fair-coin sequences but not elsewhere. At low density the estimator overestimates h, whereas the KT context model does not (ctx₄ gives 0.286 at p = 0.05; Sec. III B):

| Bernoulli p | 𝒦, LZ77 (N = 2¹⁵) | h(p) |
| --- | --- | --- |
| 0.05 | 0.344 | 0.286 |
| 0.10 | 0.526 | 0.469 |
| 0.20 | 0.761 | 0.722 |
| 0.30 | 0.899 | 0.881 |
| 0.50 | 0.999 | 1.000 |

Ratios such as R inherit a residual dependence on N. For synchronous Life ash, R measured on separate L × L boards and on L × L sub-blocks cut from one settled 1024² board agree:

| L | Separate boards | Sub-blocks of one 1024² board |
| --- | --- | --- |
| 128 | 0.759 ± 0.007 | 0.744 ± 0.014 |
| 256 | 0.733 ± 0.003 | 0.731 ± 0.007 |
| 512 | 0.709 | 0.712 ± 0.005 |
| 1024 | 0.696 | 0.698 |

The drift is therefore a property of the estimator at sequence length N = L², not of the lattice; Maze shows the same agreement to ±0.003. A rough extrapolation in ln ln N / ln N puts the N → ∞ value of R for Life ash near 0.45–0.5, close to the R\_ctx12 ≈ 0.41 that the context model gives already at N = 2¹⁶ for asynchronous debris. The arrangement term grows with N for the same reason: LZ77 needs many copies of a traffic light before it can exploit their geometry.

## Appendix B: Validation of the parallel Monte Carlo dynamics

The Glauber, Kawasaki and voter dynamics are vectorized with sublattice-parallel updates. For Kawasaki, bonds starting at x ≡ a (mod 4), y ≡ b (mod 2) share no sites or neighbours and are updated together. With Metropolis acceptance, zero-energy flips occur with probability one, so interface spins flip in lockstep and walls slide systematically; at L = 64 this coarsened about five times faster than random-sequential Metropolis dynamics (ρ\_w = 0.0097 against 0.0465 at t = 60). With heat-bath acceptance the parallel and sequential versions differ by a time-independent factor in ρ\_w (≈ 1.3 Glauber, 1.13 voter, 1.04 Kawasaki), a change of time unit that leaves exponents unchanged. At T = 3, both Ising dynamics reproduce the exact energy per site u = −0.8173 at L = 64: Glauber gives −0.8179 ± 0.0032 and Kawasaki −0.8108 ± 0.0032.

## References

1. M. Gardner, Mathematical Games: The fantastic combinations of John Conway's new solitaire game "life", Sci. Am. **223**(4), 120 (1970).
2. E. R. Berlekamp, J. H. Conway, and R. K. Guy, *Winning Ways for Your Mathematical Plays*, Vol. 2 (Academic, 1982).
3. M. Dresden and D. Wong, Life games and statistical models, Proc. Natl. Acad. Sci. USA **72**, 956 (1975).
4. L. S. Schulman and P. E. Seiden, [Statistical mechanics of a dynamical system based on Conway's game of Life](https://doi.org/10.1007/BF01011727), J. Stat. Phys. **19**, 293 (1978).
5. P. Bak, K. Chen, and M. Creutz, [Self-organized criticality in the "Game of Life"](https://doi.org/10.1038/342780a0), Nature **342**, 780 (1989).
6. C. Bennett and M. S. Bourzutschky, ["Life" not critical?](https://doi.org/10.1038/350468a0), Nature **350**, 468 (1991).
7. P. Alstrøm and J. Leão, Self-organized criticality in the "game of Life", Phys. Rev. E **49**, R2507 (1994).
8. H. J. Blok and B. Bergersen, [Effect of boundary conditions on scaling in the "game of Life"](https://cs.ubc.ca/~rikblok/research/published/blok97.pdf), Phys. Rev. E **55**, 6249 (1997).
9. F. Bagnoli, R. Rechtman, and S. Ruffo, Some facts of life, Physica A **171**, 249 (1991).
10. S. M. Reia and O. Kinouchi, [Conway's game of life is a near-critical metastable state in the multiverse of cellular automata](https://arxiv.org/abs/1407.1006), arXiv:1407.1006.
11. F. Cornu and H. J. Hilhorst, [Density decay and growth of correlations in the Game of Life](https://arxiv.org/abs/1809.03266), arXiv:1809.03266.
12. N. H. Packard and S. Wolfram, Two-dimensional cellular automata, J. Stat. Phys. **38**, 901 (1985).
13. S. Wolfram, Statistical mechanics of cellular automata, Rev. Mod. Phys. **55**, 601 (1983).
14. S. Wolfram, Universality and complexity in cellular automata, Physica D **10**, 1 (1984).
15. C. G. Langton, Computation at the edge of chaos, Physica D **42**, 12 (1990).
16. D. Eppstein, [Growth and decay in Life-like cellular automata](https://arxiv.org/abs/0911.2890), in *Game of Life Cellular Automata*, edited by A. Adamatzky (Springer, 2010), p. 71.
17. G. Y. Vichniac, Simulating physics with cellular automata, Physica D **10**, 96 (1984).
18. S. M. Reia and O. Kinouchi, [Nonsynchronous updating in the multiverse of cellular automata](https://arxiv.org/abs/1503.01350), arXiv:1503.01350.
19. E. Domany and W. Kinzel, [Equivalence of cellular automata to Ising models and directed percolation](https://doi.org/10.1103/PhysRevLett.53.311), Phys. Rev. Lett. **53**, 311 (1984).
20. W. Kinzel, Phase transitions of cellular automata, Z. Phys. B **58**, 229 (1985).
21. H. K. Janssen, On the nonequilibrium phase transition in reaction-diffusion systems with an absorbing stationary state, Z. Phys. B **42**, 151 (1981).
22. P. Grassberger, On phase transitions in Schlögl's second model, Z. Phys. B **47**, 365 (1982).
23. H. Hinrichsen, [Non-equilibrium critical phenomena and phase transitions into absorbing states](https://arxiv.org/abs/cond-mat/0001070), Adv. Phys. **49**, 815 (2000).
24. K. A. Takeuchi, M. Kuroda, H. Chaté, and M. Sano, [Directed percolation criticality in turbulent liquid crystals](https://link.aps.org/doi/10.1103/PhysRevLett.99.234503), Phys. Rev. Lett. **99**, 234503 (2007); [Phys. Rev. E **80**, 051116 (2009)](https://link.aps.org/doi/10.1103/PhysRevE.80.051116).
25. M. A. Muñoz, R. Dickman, A. Vespignani, and S. Zapperi, [Avalanche and spreading exponents in systems with absorbing states](https://arxiv.org/abs/cond-mat/9811287), Phys. Rev. E **59**, 6175 (1999).
26. J. Wang, Z. Zhou, Q. Liu, T. M. Garoni, and Y. Deng, [High-precision Monte Carlo study of directed percolation in (d+1) dimensions](https://arxiv.org/abs/1201.3006), arXiv:1201.3006.
27. R. A. Monetti and E. V. Albano, [Critical edge between frozen extinction and chaotic life](https://doi.org/10.1103/physreve.52.5825), Phys. Rev. E **52**, 5825 (1995).
28. T. E. Ingerson and R. L. Buvel, Structure in asynchronous cellular automata, Physica D **10**, 59 (1984).
29. H. Bersini and V. Detours, Asynchrony induces stability in cellular automata based models, in *Artificial Life IV* (MIT Press, 1994), p. 382.
30. B. Schönfisch and A. de Roos, [Synchronous and asynchronous updating in cellular automata](<https://doi.org/10.1016/s0303-2647(99)00025-8>), BioSystems **51**, 123 (1999).
31. H. J. Blok and B. Bergersen, [Synchronous versus asynchronous updating in the "game of Life"](https://cs.ubc.ca/~rikblok/research/published/blok99/index.html), Phys. Rev. E **59**, 3876 (1999).
32. N. Fatès, [Does Life resist asynchrony?](https://hal.inria.fr/inria-00433313), in *Game of Life Cellular Automata*, edited by A. Adamatzky (Springer, 2010), p. 257.
33. N. Fatès and M. Morvan, [An experimental study of robustness to asynchronism for elementary cellular automata](https://doi.org/10.25088/ComplexSystems.16.1.1), Complex Systems **16**, 1 (2005).
34. N. Fatès, [Asynchronism induces second order phase transitions in elementary cellular automata](https://arxiv.org/abs/nlin/0703044), arXiv:nlin/0703044.
35. N. Fatès, [A guided tour of asynchronous cellular automata](https://arxiv.org/abs/1406.0792), arXiv:1406.0792.
36. S.-Y. Huang, X.-W. Zou, Z.-J. Tan, and Z.-Z. Jin, Network-induced nonequilibrium phase transition in the "game of Life", Phys. Rev. E **67**, 026107 (2003).
37. A. P. Vieira, E. Goles, and H. J. Herrmann, [Phase transitions in a conservative Game of Life](https://arxiv.org/abs/2101.07225), arXiv:2101.07225.
38. J. Lee, S. Adachi, F. Peper, and K. Morita, [Asynchronous game of life](https://www2.nict.go.jp/nano/results/abstract/16_2.html).
39. Y.-P. Gunji, Y. Ohzawa, and T. Tanaka, [Probabilistic logic gate in asynchronous Game of Life with critical property](https://www.arxiv.org/pdf/2112.07846), arXiv:2112.07846.
40. C. E. Shannon, A mathematical theory of communication, Bell Syst. Tech. J. **27**, 379 (1948).
41. J. P. Crutchfield and D. P. Feldman, [Regularities unseen, randomness observed: levels of entropy convergence](https://arxiv.org/abs/cond-mat/0102181), Chaos **13**, 25 (2003).
42. A. Lempel and J. Ziv, On the complexity of finite sequences, IEEE Trans. Inf. Theory **22**, 75 (1976).
43. J. Ziv and A. Lempel, A universal algorithm for sequential data compression, IEEE Trans. Inf. Theory **23**, 337 (1977).
44. F. Kaspar and H. G. Schuster, Easily calculable measure for the complexity of spatiotemporal patterns, Phys. Rev. A **36**, 842 (1987).
45. H. Zenil, [Compression-based investigation of the dynamical properties of cellular automata and other systems](https://www.complex-systems.com/abstracts/v19_i01_a01/), Complex Systems **19**, 1 (2010).
46. S. Martiniani, P. M. Chaikin, and D. Levine, Quantifying hidden order out of equilibrium, Phys. Rev. X **9**, 011031 (2019).
47. S. Martiniani, Y. Lemberg, P. M. Chaikin, and D. Levine, [Correlation lengths in the language of computable information](https://arxiv.org/abs/2004.03502), Phys. Rev. Lett. **125**, 170601 (2020).
48. R. Avinery, M. Kornreich, and R. Beck, Universal and accessible entropy estimation using a compression algorithm, Phys. Rev. Lett. **123**, 178102 (2019).
49. S. Aaronson, S. M. Carroll, and L. Ouellette, Quantifying the rise and fall of complexity in closed systems: the coffee automaton, arXiv:1405.6903.
50. G. G. Langdon and J. Rissanen, [Compression of black-white images with arithmetic coding](https://doi.org/10.1109/TCOM.1981.1095052), IEEE Trans. Commun. **29**, 858 (1981).
51. R. E. Krichevsky and V. K. Trofimov, [The performance of universal encoding](https://doi.org/10.1109/TIT.1981.1056331), IEEE Trans. Inf. Theory **27**, 199 (1981).
52. F. M. J. Willems, Y. M. Shtarkov, and T. J. Tjalkens, The context-tree weighting method: basic properties, IEEE Trans. Inf. Theory **41**, 653 (1995).
53. A. Lempel and J. Ziv, Compression of two-dimensional data, IEEE Trans. Inf. Theory **32**, 2 (1986).
54. P. Deutsch, DEFLATE compressed data format specification version 1.3, RFC 1951 (1996).
55. M. Burrows and D. J. Wheeler, A block-sorting lossless data compression algorithm, Digital SRC Research Report 124 (1994).
56. A. J. Bray, Theory of phase-ordering kinetics, Adv. Phys. **43**, 357 (1994).
57. I. Jensen, Low-density series expansions for directed percolation, J. Phys. A **32**, 5233 (1999).
58. I. M. Lifshitz and V. V. Slyozov, The kinetics of precipitation from supersaturated solid solutions, J. Phys. Chem. Solids **19**, 35 (1961).
59. I. Dornic, H. Chaté, J. Chave, and H. Hinrichsen, [Critical coarsening without surface tension: the universality class of the voter model](https://arxiv.org/abs/cond-mat/0101202), Phys. Rev. Lett. **87**, 045701 (2001).

References without links are given from standard bibliographic data and were not reopened for this draft; journal details for arXiv entries should be checked before submission.
