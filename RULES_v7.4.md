# TriLife v7.4: rules

v7.4 is v7.3 with one change: **green no longer spawns yellow.** In a birth, a G neighbour still counts as a live neighbour, but it no longer counts as an A parent. Everything else is identical to v7.3, so this document lists only what differs. For the full rules, see [RULES_v7.3.md](RULES_v7.3.md).

## 1. The change: G is not a parent

**v7.3:** with products not born (the default), every product neighbour of an empty cell counts as its parent species in the birth vote: G as A, P as B, O as C. G never decays in v7.3, so a green patch keeps producing new A around its edges. That A then decays and is reborn, over and over.

**v7.4:** births work like this:

1. **Count:** an empty cell is born only if it has exactly 3 live neighbours. G counts toward these 3, as before.
2. **Parents:** the parents are the live neighbours that are **not G**. P still counts as B, and O still counts as C.
3. **No parents:** if all 3 live neighbours are G, nothing is born and the cell stays empty.
4. **Vote:** otherwise, the newborn is chosen from the non-G parents with the usual rules:
   - **Weighted vote:** each type T scores (number of parents of type T) × w_T. The highest score wins, and ties are broken at random.
   - **Fallback:** if every score is 0, a type shared by 2 parents wins. Otherwise one of the non-G parents is copied at random.

So G takes up space in the neighbour count but never decides what is born. P and O are unchanged.

## 2. Examples

All with products not born and the triangle at the centre (equal weights), for an empty cell with exactly 3 live neighbours.

| Live neighbours | v7.3 | v7.4 |
|---|---|---|
| G, G, G | A | **stays empty** |
| G, G, B | A (2 votes vs 1) | **B** |
| G, G, O | A | **C** |
| G, A, B | A (2 votes vs 1) | **A or B, 50/50** |
| G, A, B, with w_A > w_B | A | A |
| P, P, G | B | B |
| A, A, B (no G) | A | A |

A cell with 4 or more live neighbours is never born, whether or not some of them are G.

## 3. Unchanged from v7.3

- **Product status:** G and O survive on 1–4. P survives on 1–4 where w_B ≤ 1/3 and on 2–3 where w_B > 1/3. Killer thresholds are unchanged.
- **Decay:** only A decays, at δ × (1 − ramp(w_A)). G does not decay.
- **Cannibalism:** B next to a surviving P becomes P with probability ramp(w_B).
- **Parent-product support:** an original next to its own product survives on 2–4 live neighbours.
- **Attacks, pincer and conversions:** the plain pincer, attack success p_S = w_S / max(w), and every product conversion and reversion are as in v7.3.
- **The rest:** the update scheme, the time step and the starting grid.

**Defaults:** v7.4 has its own defaults, α = 0.7 and δ = 0 (no decay). Selecting v7.4 in the app sets the two sliders to these; switching to another rule puts them back to 0.65 and 0.05. The phase map below was made with the old defaults (α = 0.65, δ = 0.05).

## 4. Phase map

Results at δ = 0.05, α = 0.65, N = 96, 500 updates per cell, 1 run per point. Top is corner A, bottom-left is corner B, bottom-right is corner C. `S` = solid (60–100% of live cells frozen), `M` = mixed (25–60% frozen), `L` = liquid (under 25% frozen). Numbers are live densities.

```
                                   L ag .31
                              S bp     L ag .30
                         S bp     S bp      L ag .27
                    L bp     S bp+co   S bp      M ag .36
               L bp    S co     M ag .39  S ag .42  S ag .44
          L bp     S co     S ag .45  S ag+co   L bp .35  S ag .45
     L bp     S co     S co     L bp+co  L co     L co     L co
```

### Compared with v7.3

| | v7.3 | v7.4 |
|---|---|---|
| G counts as an A parent in births | yes | **no** |
| A + G density on the right side | dips to 0.15 at w_A = 0.5, then recovers | no dip: never below 0.27 |
| A + G crystal | toward corner C | covers most of the lower-right interior |
| Mixed-family solids in the interior | several (all three families; A + G + C + O; B + P + C + O) | mostly replaced by A + G solid |
| Top half, left side, bottom edge | B + P solids, A + G liquid at corner A, B + P liquid, C + O band and liquid | unchanged |

Removing G's vote makes the A family **stronger** on the right side, not weaker. One possible reason is that G-as-A births packed the area around green patches with A that later decayed, and that churn kept the patches from freezing. This has not been tested.

These results are preliminary: one grid size, 1 run per point.

## 5. Checks

- Three G neighbours and nothing else: the empty cell stays empty. In v7.3 it would become A.
- G, G, B gives B. G, G, O gives C.
- G, A, B at the centre gives A and B about equally often.
- P, P, G gives B: P still counts as B.
- An empty cell with 4 live neighbours (3 G and 1 A) is not born.
- Everything else matches v7.3. All the v5.x–v7.3 test suites pass unchanged.

## 6. Implementation

In the browser app, v7.4 is in the Rule drop-down, just above v7.3. In `main.js` it is the `V74` constant. The only new logic is `greenNoVote()`, used in `inheritSpecies()`. This drops G from the parent count and from the random-copy fallback, and returns empty when G is the only parent. All other behaviour comes from v7.3 through `scaledRoles()`, `v7Rules()` and `greenDecays()`, which leaves v7.4 out, so G does not decay.
