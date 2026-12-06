# TriLife v10: rules

v10 is v9 (the v8 symmetry-lab rules plus the colour palettes, [RULES_v9.md](RULES_v9.md)) with one change: **attacks and cannibalism never roll a second random number.**

In every earlier version a cell is first selected with probability α, and then each attack it qualifies for succeeds only with probability p_S = w_S / max(w), and cannibalism only with probability ramp(w_B). In v10, a selected cell that qualifies always takes the move:

| Move | v9 | v10 |
|---|---|---|
| A's attack (B with 3 or more A neighbours becomes G) | p_A = w_A / max(w) | 1 |
| B's attack (C with 3 or more B neighbours becomes P) | p_B = w_B / max(w) | 1 |
| C's pincer (A between two C cells becomes O) | p_C = w_C / max(w) | 1 |
| Cannibalism (B next to a surviving P becomes P) | ramp(w_B) | 1 where w_B > 1/3, 0 elsewhere |

In the symmetry lab, cannibalism applies to whichever families have the switch on, each with its own weight: certain where w_S > 1/3, off elsewhere. The activation threshold at 1/3 stays; only the random success draw is removed.

So in v10 the only chance left in an attack is whether the cell is selected (α), and the weights affect attacks only through the cannibalism threshold. They still steer births (the weighted vote) and decay. The panel under the triangle shows p_A = p_B = p_C = 1.00.

Unchanged: the birth vote and its random tie-breaks, the random pick among several qualifying conversions, decay (δ × (1 − ramp(w))), product survival, conversions, reversions and the palettes.

**Checks:**
- At the centre (all p_S = 1, cannibalism off) v10 reproduces v9 bit for bit for every lab preset.
- Off centre, every B cell under A's attack turns G in one synchronous step (v9: about p_A).
- Every B next to a surviving P turns P where w_B > 1/3, and none where w_B ≤ 1/3.
