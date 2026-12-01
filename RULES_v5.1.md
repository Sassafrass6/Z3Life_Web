# TriLife v5.1: rules

v5.1 is v5 with one change: the triangle weights now steer **births** as well as attacks. Everything else is identical to v5, so this document lists only what differs. For the full rules, see [RULES_v5.md](RULES_v5.md).

## 1. The change: weighted births

In v5, a newborn takes the majority type of its three parents. In v5.1, each parent type gets a **score**, and the highest score wins:

> score(T) = (number of parents of type T) × w_T

- **Products** use their parent's weight. This only matters when products can be born: G scores with w_A, P with w_B, O with w_C.
- **When products can't be born** (the default), a product parent first counts as its parent species, as in v5: G counts as A, P as B, O as C.
- **Ties** between the highest scores are broken at random.
- **If every parent type has weight 0**, the score is 0 for all of them, and the birth falls back to v5's majority rule.

A cell is still born only when it has exactly 3 live neighbours. The weights change which type it becomes, not whether it is born.

## 2. Examples

| Parents | Weights (w_A, w_B, w_C) | Scores | Newborn |
|---|---|---|---|
| A, A, B | centre (1/3, 1/3, 1/3) | A 2/3, B 1/3 | A (same as v5) |
| A, B, C | centre | all 1/3 | random (same as v5) |
| A, B, B | corner A (1, 0, 0) | A 1, B 0 | **A** (v5 gives B) |
| B, B, C | corner A | B 0, C 0 | B (falls back to majority) |
| A, B, B | (0.6, 0.2, 0.2) | A 0.6, B 0.4 | **A** |
| A, B, B | (0.4, 0.3, 0.3) | A 0.4, B 0.6 | B |
| A, B, B | (0.5, 0.25, 0.25) | A 0.5, B 0.5 | A or B at random |
| G, B, B | corner A, products not born | A 1, B 0 | A (G counts as A) |

## 3. What the weights do in v5.1

Each weight w_S now does two jobs for its species S:

1. **Attack strength,** as in v5. S's attack succeeds with probability p_S = w_S / max(w) and creates S's product: w_A makes G, w_B makes P, w_C makes O.
2. **Birth advantage.** S wins births it would lose under a simple majority, in proportion to its weight.

Births, attacks and the triangle picker work the same way at every point. Survival, product rules, conversions and reversions do not use the weights.

## 4. Checks

- **At the centre of the triangle,** v5.1 behaves exactly like v5: equal weights make the score rule the same as the majority rule.
- **A grid of only A cells** still runs as Conway's Life.
- **At an exact corner,** only that species' attack is on, and it wins every birth it takes part in.

## 5. Behaviour: the cyclic backfire

Leaning the weights toward a species does **not** make that species win. It hands the grid to a different family, one step along the cycle. Results at α = 0.65, N = 128, 600 updates per cell, average of 2 runs, default product settings:

| Triangle point | Winning family | Densities |
|---|---|---|
| Centre | mixed | all six types present, each about 0.05–0.11 |
| Exact corner A, B or C | that species alone | about 0.33 |
| A-leaning (0.6, 0.2, 0.2) or (0.8, 0.1, 0.1) | **B + P** | P about 0.38, B about 0.10, all others under 0.01 |
| B-leaning (0.2, 0.6, 0.2) | **C + O** | O about 0.39, C about 0.09 |
| C-leaning (0.2, 0.2, 0.6) | **A + G** | G about 0.39, A about 0.09 |
| Midpoint of the A–B edge (0.45, 0.45, 0.1) | **B** | B about 0.33 |
| Midpoint of the B–C edge (0, 0.5, 0.5) | **C** | C about 0.31 |

Why favouring A makes B's family win:

1. Favouring A means many A births and many successful A attacks, so lots of G.
2. G converts C, so C is wiped out.
3. C and O are P's only killers. With C gone, and no C to make O, P can no longer be killed.
4. P converts A, and B is never attacked by C. B's family takes over.

The same chain runs one step around the cycle from every corner: favouring B makes C's family win, and favouring C makes A's family win. Only at the exact corners, where the other two attacks are switched off, does the favoured species win outright.

These results are preliminary: one grid size, 2 runs per point.

## 6. Implementation

In the browser app, v5.1 is the first option in the Rule drop-down. It shares all of v5's code; the only addition is `weightedVote()` in `main.js`, called from `inheritSpecies()` when the rule is v5.1.
