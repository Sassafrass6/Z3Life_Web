# TriLife v5.2: rules

v5.2 is v5.1 with one change: C's pincer no longer needs a **fresh** C. Everything else is identical to v5.1, so this document lists only what differs. For the full rules, see [RULES_v5.md](RULES_v5.md) and [RULES_v5.1.md](RULES_v5.1.md).

## 1. The change: a plain pincer

**v5.1 (loose pincer):** an A cell is pincered if, along one of the four lines through it, one neighbour **just became C** (FRESH_C) and the opposite neighbour is any C.

**v5.2 (plain pincer):** an A cell is pincered if, along one of the four lines through it, **both opposite neighbours are C**. When or how those C cells appeared doesn't matter.

The four lines through a cell, as (row, column) offsets:

| Line | Neighbours |
|---|---|
| vertical | (−1, 0) and (+1, 0) |
| horizontal | (0, −1) and (0, +1) |
| diagonal | (−1, −1) and (+1, +1) |
| anti-diagonal | (−1, +1) and (+1, −1) |

As before, a pincered A cell becomes **O** with probability p_C = w_C / max(w_A, w_B, w_C). Like every v5 conversion, it is one candidate among the cell's possible conversions, and one is picked at random if there are several.

## 2. FRESH_C is gone

v5.2 keeps no record of which cells just became C:

- The pincer never reads FRESH_C.
- No cell is ever marked fresh.
- Switching to v5.2 clears any marks left from another rule, so the "Highlight fresh C" option shows nothing in this mode.

Every decision in a step now depends only on the grid at the start of that step, not on the step before.

## 3. Examples

All with the triangle at the centre (p_C = 1). "C" means any C cell, fresh or not.

| Around an A cell | v5.1 | v5.2 |
|---|---|---|
| C above and C below, neither fresh | no pincer | **becomes O** |
| C above-left and C below-right, neither fresh | no pincer | **becomes O** |
| C above (fresh) and C below (not fresh) | becomes O | becomes O |
| C above and C to the right (not opposite) | no pincer | no pincer |
| A single C above, nothing below | no pincer | no pincer |

With w_C = 0 the pincer is switched off entirely, as in v5.1.

## 4. What this changes about α

In v5.1 the pincer was the one attack that needed two updates in a row. A C had to appear in one step, and the A next to it had to update in the very next step, before the C stopped counting as fresh. That made C's attack much weaker than the others at low α.

In v5.2 the pincer needs only the A cell itself to update while the two C cells are in place, just like the other two attacks:

| Attack | Updates needed (v5.1) | Updates needed (v5.2) |
|---|---|---|
| A attacks B (→ G) | 1: the B cell | 1: the B cell |
| B attacks C (→ P) | 1: the C cell | 1: the C cell |
| C's pincer on A (→ O) | 2 in a row: a C appearing, then the A | 1: the A cell |

So α no longer weakens C's attack in particular. The three attacks now differ only in how many attackers they need around the victim (3 A, 3 B, or 2 opposite C), not in timing.

## 5. Checks

- **A grid of only A cells** still runs as Conway's Life.
- **At the centre of the triangle,** births and attacks follow v5.1. Only the pincer condition differs.
- **Two C cells next to an A but not opposite each other** never pincer it.
- **A pincer with p_C = 0.5** succeeds about half the time.
- **C cells keep appearing,** from births and from P reverting O, but no cell is ever marked fresh.

## 6. Behaviour

Results at N = 128, 600 updates per cell, average of 2 runs, default product settings. The family totals are a parent plus its product: A + G, B + P, C + O.

| Triangle point | v5.1, α 0.65 | v5.2, α 0.65 |
|---|---|---|
| Centre | mixed; families 0.17 / 0.13 / 0.16 | mixed; families 0.17 / 0.16 / 0.14 |
| A-leaning (0.6, 0.2, 0.2) | **B + P** 0.48 | **B + P** 0.48 (P 0.39, B 0.10) |
| B-leaning (0.2, 0.6, 0.2) | **C + O** 0.48 | **C + O** 0.48 (O 0.39, C 0.10) |
| C-leaning (0.2, 0.2, 0.6) | **A + G** 0.48 | **A + G** 0.48 (G 0.39, A 0.10) |
| B–C edge (0, 0.5, 0.5) | C 0.31 | C 0.31 |

At α = 1 both versions freeze the same way: all products die out, and only sparse originals remain (about 0.05 total).

Removing freshness barely changes these densities. The cyclic backfire described in RULES_v5.1.md is unchanged: leaning toward a species hands the grid to the family one step along the cycle.

### Frozen patches

v5.2 shares the product rules that create frozen "crystal" patches (measured in v5.1). Surviving products convert their target species in a chain reaction, newborns next to products take the product's parent type, and the patch packs densely enough that its empty cells never have exactly 3 neighbours. With the default product survival range of 1–4, about 90% of live cells end up frozen. With any narrower range (2–4, 2–3 or 1–3) nothing freezes, but the products die out.

These results are preliminary: one grid size, 2 runs per point.

## 7. Implementation

In the browser app, v5.2 is in the Rule drop-down, just above v5.1. It shares all of v5.1's code. The additions in `main.js` are `plainPincer()`, used by `proposeV5()` when the rule is v5.2, and a flag in `step()` that stops FRESH_C being set.
