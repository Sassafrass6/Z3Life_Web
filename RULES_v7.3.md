# TriLife v7.3: rules

A two-dimensional cellular automaton with three original species (A, B, C) and three products (G, P, O). The originals follow Conway's Life and attack each other in a cycle, and each successful attack creates the attacker's product. On top of that, each family (a parent plus its product) has a role that changes across the triangle: the A family decays, the B family can turn into a liquid through cannibalism, and every family can crystallise because parents and products support each other.

This document is self-contained. v7.3 is v7.1 with one difference: only A decays, not G.

## 1. Grid

- An N × N square grid that wraps around: the right edge joins the left and the top joins the bottom.
- A cell's neighbours are the 8 cells around it, including diagonals. A cell is not its own neighbour.

## 2. Cell types

| Value | Type  | Colour      | Kind         |
|-------|-------|-------------|--------------|
| 0     | empty | light grey  |              |
| 1     | A     | neon yellow | original     |
| 2     | B     | blue        | original     |
| 3     | C     | red         | original     |
| 4     | O     | orange      | product of C |
| 5     | P     | purple      | product of B |
| 6     | G     | green       | product of A |

All six non-empty types count as live neighbours for everyone.

## 3. Families and the cycle

The originals attack in a cycle, A → B → C → A. Each successful attack turns its victim into the attacker's product.

| Family | Parent | Product | Product created when | Product killed by | Surviving product converts | Surviving product reverts |
|---|---|---|---|---|---|---|
| A + G | A | **G** | A attacks B | B or P | neighbouring C into G | neighbouring P back into B |
| B + P | B | **P** | B attacks C | C or O | neighbouring A into P, and (cannibalism) neighbouring B into P | neighbouring O back into C |
| C + O | C | **O** | C's pincer hits A | A or G | neighbouring B into O | neighbouring G back into A |

## 4. Parameters

### The triangle

The triangle sets three weights (w_A, w_B, w_C), each between 0 and 1, adding up to 1. Any weight below 0.01 snaps to exactly 0. The weights are used in four ways:

1. **Attack success:** p_S = w_S / max(w_A, w_B, w_C). The strongest attack always succeeds, and a weight of 0 switches that attack off.
2. **Birth scores** (section 6).
3. **A's decay rate,** through ramp(w_A) (section 7).
4. **B's cannibalism and P's survival range,** through ramp(w_B) (sections 5 and 7).

The **ramp** is 0 at or below the centre value of 1/3, and rises linearly to 1 at the species' own corner:

> ramp(w) = clamp((w − 1/3) / (2/3), 0, 1)

### Other settings

| Setting | Default | Meaning |
|---|---|---|
| Synchrony α | 0.65 | chance each cell updates in a step |
| Decay δ | 0.05 | A's base decay rate per update |
| Products can be born | off | whether product parents can produce product newborns |
| Product survival range lo–hi | 1–4 | neighbours of parent or own type a product needs (P overrides this where w_B > 1/3) |
| Kill threshold k | 2 | a product dies with k or more killer neighbours |

## 5. Product status

At the start of each step, every product cell X with parent S is checked, using the grid as it was at the start of the step:

- **own** = number of neighbours that are S or X
- **killers** = number of neighbours of X's two killer types

X is **surviving** if own is within its survival range **and** killers < k. Otherwise it is **dying**.

| Product | Survival range |
|---|---|
| G, O | lo–hi (default 1–4) |
| P where w_B ≤ 1/3 | lo–hi (default 1–4): P can crystallise |
| P where w_B > 1/3 | 2–3, like Life: P stays liquid |

Only surviving products convert or revert their neighbours.

## 6. Births (X is empty)

- If X has exactly 3 live neighbours, it is born; otherwise it stays empty.
- **Products count as parents:** with products not born (the default), each product neighbour counts as its parent species: G as A, P as B, O as C. So newborns are always A, B or C.
- **Weighted vote:** each type T among the 3 parents scores (number of parents of type T) × w_T. A product, when products can be born, uses its parent's weight. The highest score wins, and ties are broken at random.
- **Fallback:** if every score is 0, the birth uses a plain majority: a type shared by 2 or more parents wins. If all three parents differ, one of them is copied at random.

## 7. Local rule for occupied cells

All counts come from the grid at the start of the step.

### X is a product (O, P or G)

Products ignore the Life rules, the attacks and decay. In v7.3, **G does not decay**.

1. **Reversion:** if any neighbour is a surviving product of the type that X kills, X reverts to its parent. A surviving G turns P into B, a surviving P turns O into C, and a surviving O turns G into A.
2. Otherwise, X stays if it is surviving (section 5) and becomes empty if it is dying.

### X is an original (A, B or C)

1. **Life proposal, with parent-product support:**
   - If X has at least one neighbour of its own product (A next to G, B next to P, C next to O), X survives with 2, 3 or 4 live neighbours.
   - Otherwise X survives with 2 or 3 live neighbours, as in Life.
   - If X doesn't survive, the proposal is empty.
2. **Decay (A only):** if X is A, it dies with probability
   > δ_A = δ × (1 − ramp(w_A))

   This is the full δ at and below the centre, falling to zero at corner A. If X decays, that overrides everything else for this step. B and C never decay.
3. **Possible conversions.** List every one that applies. Each probability is tested with its own random draw.

   | X is | Condition | Probability | Becomes |
   |---|---|---|---|
   | B | 3 or more A neighbours (A's attack) | p_A | G |
   | B | next to a surviving O | 1 | O |
   | B | next to a surviving P (**cannibalism**) | ramp(w_B), so 0 wherever w_B ≤ 1/3 | P |
   | C | 3 or more B neighbours (B's attack) | p_B | P |
   | C | next to a surviving G | 1 | G |
   | A | **pincer:** along any of the four lines through X (vertical, horizontal or either diagonal), both opposite neighbours are C | p_C | O |
   | A | next to a surviving P | 1 | P |

4. **Result:**
   - No conversions: the Life proposal stands.
   - One or more: X takes one of them, chosen at random with equal chances.

## 8. One time step

1. Work out every product's status (section 5) and every cell's proposed state (sections 6 and 7) from the current grid.
2. Each cell takes its proposal with probability α, and otherwise keeps its current state.
3. The new grid replaces the old one.

There is no fresh-C bookkeeping: every decision depends only on the grid at the start of the step.

**Time:** τ = α × number of steps, which is the average number of updates each cell has received.

## 9. Starting grid

Each cell starts empty with probability 0.6, and as A, B or C with probability 0.4/3 each. There are no products at the start.

## 10. Family roles across the triangle

| Family | Role | Controlled by |
|---|---|---|
| A + G | **Decay:** A decays at δ × (1 − ramp(w_A)). G is spared, so G left behind by decaying A persists. | strongest decay at and below the centre; none at corner A |
| B + P | **Liquid or solid:** where w_B > 1/3, P eats B and P survives only on 2–3, so the family churns. Where w_B ≤ 1/3, there's no cannibalism and P keeps the 1–4 range, so B and P can crystallise. | ramp(w_B) |
| All three | **Solids:** an original next to its own product survives on 2–4 live neighbours, which lets parent-product lattices fill space. | always on |

## 11. Phase map

Results at δ = 0.05, α = 0.65, N = 96, 500 updates per cell, 1 run per point. Top is corner A, bottom-left is corner B, bottom-right is corner C. `S` = solid (60–100% of live cells frozen), `M` = mixed (about 55% frozen), `L` = liquid. Numbers are live densities.

```
                                   L ag .33
                              S bp     L ag .31
                         S bp     S bp      L ag .26
                    L ag+bp  S bp+co   S bp      L ag .15
               L bp    S ag+co  S all    S bp      L ag .24
          L bp     S co    M ag+co   L bp+co   M ag .43  S ag .45
     L bp     S co     S co     L co     L co     L co     L co
```

- **Solids:** B + P (toward the A–B edge), C + O (a band toward corner B), mixed B + P + C + O, A + G + C + O, all three families together, and A + G toward corner C.
- **Liquids:** B + P at corner B (the cannibal churn), A + G along the right side, C + O along the bottom, and mixtures.
- **No extinction:** because G never decays, the A family doesn't die out anywhere. Along the right side its density dips (0.33 → 0.15) and then recovers and freezes toward corner C (0.43–0.45).

### Compared with v7.1 and v7.2

| | v7.1 | v7.2 | v7.3 |
|---|---|---|---|
| G decays | yes | yes | **no** |
| Green crystal | none | at corner A | toward corner C |
| A family extinction on the C side | yes | yes (smooth fade; second-order candidate) | none |

These results are preliminary: one grid size, 1 run per point.

## 12. Checks

- With w_B ≤ 1/3, a B next to a surviving P is never cannibalised, and a P with 4 B neighbours survives.
- With w_B > 1/3, a P with 4 B neighbours dies.
- At w_A = 2/3, A decays at half of δ. At corner A it never decays.
- G never decays, at any δ.
- An A with 4 live neighbours, one of them G, survives. Without the G, it dies of overcrowding.

## 13. Implementation

In the browser app, v7.3 is in the Rule drop-down. Its code is shared with v5.x and v7.x in `main.js`. The v7.3-specific parts are the `V73` constant and `greenDecays()`, which leaves G out of the decay. Everything else comes from v7.1 through `scaledRoles()`, `ramp()`, `decayRate()` and `pLiquid()`.
