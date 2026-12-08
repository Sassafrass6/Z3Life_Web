# TriLife v12: rules

v12 is v7.4 ([RULES_v7.4.md](RULES_v7.4.md)) with every random choice removed except two: **α** (whether a cell is updated this step) and **decay** (δ, off by default as in v7.4). Every other choice is decided by comparing weights, and **a tie means the action does not happen**.

## What changed from v7.4

| Choice | v7.4 | v12 |
|---|---|---|
| Cell selected this step | probability α | probability α (unchanged) |
| Y decay | probability δ·(1 − ramp(w_Y)) | unchanged (δ = 0 by default) |
| Attack: B with 3+ Y → G | probability p_Y = w_Y / max(w) | lands if w_Y > w_B |
| Attack: R with 3+ B → P | probability p_B = w_B / max(w) | lands if w_B > w_R |
| Pincer: Y between two R → O | probability p_R = w_R / max(w) | lands if w_R > w_Y |
| Cannibalism: B next to a surviving P → P | probability ramp(w_B) | always, wherever w_B > 1/3 |
| 2–3 conversions qualify at once | one picked uniformly | the product whose family weighs most (G: w_Y, P: w_B, O: w_R); a tie means no conversion, and the cell follows the Life body |
| Birth vote: equal top scores | winner picked at random | no birth |
| All voter weights 0, three different parents | random voting parent | no birth |

## Roll switches

The **Rolls** panel, shown only for v12, has one checkbox for each roll in the table above other than α and decay. All five are off by default. Turning one on restores that roll exactly as in v7.4, with its probability set by the weights:

| Checkbox | Off (default) | On (as v7.4) |
|---|---|---|
| Attack success | lands if the attacker outweighs its victim | lands with p = w_attacker / max(w) |
| Cannibalism | always, wherever w_B > 1/3 | probability ramp(w_B) |
| Conversion pick | the heaviest family wins; a tie means no conversion | uniform pick |
| Birth-vote tie | no birth | random winner among the tied |
| Random parent (zero weights) | no birth | random voting parent |

With all five on, v12 is v7.4, bit for bit. The last switch only matters where all three parents have weight 0, which needs two weights of 0, so in practice only at a corner.

The rest of v7.4 is unchanged: the Life body, survival on 2–4 next to the cell's own product, product survival, contact, reversion, P liquid where w_B > 1/3, and G live but not a parent.

## Consequences

- The attack conditions form a cycle (Y > B, B > R, R > Y), so they can never all hold. Off the three equal-weight lines exactly two of the three attacks are active. On a line w_i = w_j, only one is active. At the centre none is, so no product is ever made, and v12 there is three-species Life in which a birth with one parent of each family never happens.
- With α = 1 and δ = 0 the dynamics is fully deterministic: the same start gives the same run for any seed.

## Checks

- v7.4 gives the same result as before the change, bit for bit (4 weight points × α ∈ {1, 0.7, 0.3} × δ ∈ {0, 0.05}).
- v12 with all five switches on reproduces v7.4 bit for bit (6 weight points × α ∈ {1, 0.7, 0.3} × δ ∈ {0, 0.05}).
- v12 with all switches off, α = 1, δ = 0, at 6 weight points: the only random numbers used are the Y decay draws, and two seeds give identical boards after 200 steps.
- v12 with α = 0.6, δ = 0.05: the number of random draws equals one selection draw per cell, plus one decay draw per selected Y.
- An empty cell with one Y, one B and one R at the centre, or at w = (0.4, 0.4, 0.2): v7.4 gives a random newborn, v12 gives no birth.

The Rust engine (sims/lifecid) does not have v12.
