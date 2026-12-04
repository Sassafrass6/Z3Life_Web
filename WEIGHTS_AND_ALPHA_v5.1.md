# TriLife v5.1: how the weights and α work

This explains exactly how the triangle weights and the synchrony α work in v5.1, as the code implements them. For the full rules, see [RULES_v5.md](RULES_v5.md) and [RULES_v5.1.md](RULES_v5.1.md).

## The weights

### 1. From the triangle to three numbers

- Clicking or dragging in the triangle gives the point's position relative to the three corners: (w_A, w_B, w_C), each between 0 and 1, adding up to 1.
- **Snapping:** any weight below 0.01 is set to exactly 0, and the other two are rescaled to add up to 1 again. That's what makes the edges and corners reachable, and it means "0" on screen is a true zero.
- The panel shows the three weights to three decimals.

### 2. Job 1: attack success

From the weights, the code computes p_S = w_S / max(w_A, w_B, w_C). The panel shows these as p_A, p_B, p_C.

| When this happens | Random test | If it passes |
|---|---|---|
| A B cell has 3+ A neighbours | one draw u: succeeds if u < p_A | the B becomes **G** |
| A C cell has 3+ B neighbours | succeeds if u < p_B | the C becomes **P** |
| An A cell is in a pincer (one fresh C opposite any C) | succeeds if u < p_C | the A becomes **O** |

- The draw happens only when the condition is met. A p of exactly 1 always succeeds, and a p of 0 never does.
- **Scaling:** only the ratios between weights matter here. (0.5, 0.25, 0.25) and (0.4, 0.2, 0.2) would give the same p values. The largest weight's attack always succeeds, so the triangle sets relative strength, not overall aggression.
- **If an attack fails,** it simply isn't added to the list of conversions for that cell. If there's no other conversion, the cell follows the ordinary Life rule.

### 3. Job 2: birth scores (new in v5.1)

When an empty cell has exactly 3 live neighbours:

1. **Products count as parents:** with products not born (the default), each product neighbour counts as its parent species: G → A, P → B, O → C.
2. **Scoring:** each type T among the 3 parents scores (number of parents of type T) × w_T. A product, when products can be born, uses its parent's weight.
3. **The highest score wins.** Ties at the top are broken at random, with equal chances.
4. **Fallback:** if every score is 0 (all parent types have weight 0), the birth uses v5's plain majority rule instead.

Unlike the attacks, these scores use the raw weights rather than p, but only comparisons between scores matter, so the effect is the same.

### 4. What the weights never touch

Product survival and death, product conversions (G → C and so on), reversions, Life survival of the originals, and whether a birth happens at all. α is also separate.

## α (synchrony)

### 1. The basic rule

Each step, each cell independently gets a random number v. The cell updates only if v < α. Otherwise it keeps its current state for that step. On average, a fraction α of the grid updates each step.

### 2. Precise details

- **All decisions use the grid as it was at the start of the step.** Neighbour counts, product survival status and the pincer test all read the old grid, never cells that have just changed. So the order in which cells are processed doesn't matter.
- **Product status** (surviving or dying) is computed for every product cell at the start of the step, whether or not it updates. A product that isn't selected still converts and reverts its neighbours that step, if it's surviving and those neighbours are selected.
- **Skipped cells lose their fresh-C mark.** After the step, a cell's FRESH_C is true only if it became C during this step, so a cell that didn't update is never fresh.
- **Implementation shortcut:** the code draws v first and skips the rule calculation for cells that won't update. That's statistically the same as computing every proposal and then discarding the unselected ones, just faster.
- **α = 1** is the ordinary synchronous cellular automaton: every cell updates every step.

### 3. Time

The status bar shows τ, the sum of α over all steps, which is the average number of updates each cell has received. Use τ rather than the step count to compare runs at different α. 1000 steps at α = 0.5 gives τ = 500.

### 4. Why α changes the outcome, not just the speed

Each rule needs a different amount of coordination between neighbouring cells, and α sets how often that coordination happens:

- **A's attack (→ G)** needs only the B cell itself to update while it has 3+ A neighbours. It's the least sensitive to α.
- **B's attack (→ P)** is similar: only the C cell has to update.
- **C's pincer (→ O)** is the most sensitive. A C cell stays "fresh" for exactly one step after it appears. The A cell must be selected in that same step, which happens with probability α. So the pincer works only about α × p_C as often as the other attacks, and C's attack weakens most when α is low.
- **Life itself** behaves differently at different α. It's an active soup at moderate α, and freezes into sparse static "ash" near α = 1. That's why α = 1 runs freeze and most types die out.

So α acts like an extra weight that mostly falls on C and on the overall activity level, which is why moving α can shift the balance as much as moving the triangle.

## Where it is in the code

All in `main.js`:

- `barycentric()` and `setWeights()`: the triangle.
- `attackProbs()` and `proposeV5()`: attacks.
- `weightedVote()` and `inheritSpecies()`: births.
- The start of the cell loop in `step()`: α.
