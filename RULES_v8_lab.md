# TriLife v8 (symmetry lab): rules

v8 is v7.4 with its five family-specific rules turned into **switches, one per family**. With every switch set the same way for all three families, the rules treat A + G, B + P and C + O identically. Turning switches on or off one at a time brings back v7.4's differences, so you can watch each phase appear as the symmetry is broken. The v7.4 preset reproduces v7.4 exactly.

This document lists only what v8 adds. For the full rules, see [RULES_v7.3.md](RULES_v7.3.md) and [RULES_v7.4.md](RULES_v7.4.md).

## 1. Symmetry

Rename the families cyclically, A → B → C → A, with the products following their parents (G → P → O → G), and move the weights round to match: the new weights are (w_C, w_A, w_B). Most v7.4 rules turn into themselves under this renaming. For example, "B with 3+ A neighbours becomes G" becomes "C with 3+ B neighbours becomes P", which is also a rule.

A rule set is **symmetric** if every rule does this. Its phase map then repeats when the weight triangle is turned by 120°.

Five v7.4 rules are not symmetric, because each picks out particular families. In v8 they are the five rows of the switch table:

| Row | Switch on for family X (original X, product X′) | v7.4 has it on for |
|---|---|---|
| **Product is a parent** | X′ counts as an X parent in births. Off: X′ still counts toward the 3 live neighbours a birth needs, but never votes. | B + P, C + O |
| **Attack** | `count`: X attacks the next species when 3 or more X surround the victim. `pincer`: X attacks when two X sit on opposite sides of the victim (on any of the four lines through it). | pincer: C + O; count: A + G, B + P |
| **Liquid product** | X′ survives only on 2–3 parent-or-own neighbours where w_X > 1/3. Elsewhere it uses the product survival range (default 1–4). | B + P |
| **Cannibalism** | An X next to a surviving X′ becomes X′, with probability ramp(w_X). | B + P |
| **Decay** | X dies at δ × (1 − ramp(w_X)) each time it updates, before any other rule. | A + G |

"Next species": A attacks B, B attacks C and C attacks A. Every attack still succeeds with p_X = w_X / max(w) and turns the victim into X′. Only the original species counts toward an attack, not its product. The ramp is the same as before: ramp(w) = clamp((w − 1/3) / (2/3), 0, 1).

**A row is symmetric** when its three switches are equal. **The rule set is symmetric** when every row is.

## 2. Unchanged from v7.4

These were already symmetric, and v8 keeps them as they are in v7.4:

- **Births:** an empty cell with exactly 3 live neighbours is born. The newborn is picked by the weighted vote, with products folded into their parents (products are not born).
- **Life survival:** 2–3 live neighbours, or 2–4 if the cell touches its own product.
- **Products:** product contact (P converts A, O converts B, G converts C), reversions, killers, and the product survival range and kill threshold from the Products panel.
- **Pincer:** the plain pincer, with no fresh-C bookkeeping.
- **Products never decay:** a decay switch acts on the original only. G, P and O never decay.

## 3. Order within one update

For an original X that updates (all counts from the grid at the start of the step):

1. **Decay,** if X's decay switch is on. If it fires, X becomes empty and nothing else is checked.
2. **Life proposal,** as in v7.4.
3. **Conversion candidates,** in this order:
   1. Attack by the species that preys on X (count or pincer, per the attacker's switch), succeeding with the attacker's p.
   2. Contact with a surviving product that converts X.
   3. Cannibalism, if X's switch is on.
4. **Result:** no candidates, and the Life proposal stands. One or more, and X takes one of them at random.

This is the same order, with the same random draws, as v7.3 and v7.4. That is why their presets match them cell for cell.

## 4. Controls

When v8 is selected, the panel shows the **switch table**: rows are the five rules, and columns are A + G, B + P and C + O in the family colours. The attack row has a `count` / `pincer` toggle per family. All the other rows are checkboxes.

- **Status line:** says "Symmetric", or lists the broken rows. Broken rows are shown in bold.
- **Presets:**

  | Preset | Product is a parent | Attack | Liquid product | Cannibalism | Decay |
  |---|---|---|---|---|---|
  | **Symmetric core** (default) | all on | all count | all off | all off | all off |
  | **v7.3** | all on | pincer for C | B only | B only | A only |
  | **v7.4** | B, C | pincer for C | B only | B only | A only |

- **One break:** the symmetric core plus one break, chosen from a menu: "G not a parent", "C pincer", "B liquid", "B cannibal" or "A decay". This is the main tool for watching a single transition appear.
- **Rotate everything:** shifts every switch one column right, moves the weights from (w_A, w_B, w_C) to (w_C, w_A, w_B), renames every cell (A → B, B → C, C → A, G → P, P → O, O → G), and relabels the density history to match. The game carries on with the colours renamed. Because the rules turn into themselves under this renaming, nothing else about the game changes.
- **Switches apply from the next step.** Changing them never clears the grid.
- **Decay slider:** δ only matters when a decay switch is on, so the slider is shown only then.

## 5. Tests

These run headless under Node with a seeded random number generator, N = 64.

| Test | Result |
|---|---|
| **v7.4 preset vs v7.4:** 500 steps at 5 triangle points (the centre, 3 off-centre points and one near corner C), same start, same random sequence | identical, cell for cell |
| **v7.3 preset vs v7.3:** same as the row above | identical, cell for cell |
| **Exact rotation:** 300 steps from g, relabelled, compared with 300 steps from the relabelled g, with rotated weights and switches. Run for the symmetric core, v7.3, v7.4 and each of the 5 one-break presets, at w = (0.47, 0.31, 0.22) and (0.18, 0.50, 0.32) | identical in all 16 cases |
| **Symmetric core at the centre:** 50 runs, α = 0.65, 500 updates per cell | A + G 0.158 ± 0.006, B + P 0.167 ± 0.007, C + O 0.162 ± 0.007 (agree within 1σ) |
| **RULES_v7.4.md §5 birth checks under the v7.4 preset** | all pass |

Note on the rotation test: tied birth votes are broken by a random draw taken in type order, so ties don't rotate exactly. The test weights therefore avoid the centre and the tie lines w_i = w_j and w_i = 2w_j.

## 6. Phase map of the symmetric core

Results at α = 0.65, N = 96, 500 updates per cell, 1 run per point (δ is unused, since no decay switch is on). Top is corner A, bottom-left is corner B, bottom-right is corner C. `S` = solid (60–100% of live cells frozen), `M` = mixed (25–60% frozen), `L` = liquid (under 25% frozen). Numbers are live densities.

```
                                   L ag .32
                              S bp     L ag .32
                         S bp     S bp      L ag .32
                    L bp     S bp+co   S bp      L ag+co .35
               L bp    S co     S all    M ag .43  S ag .50
          L bp     S co     S ag+co   S ag     S ag     S ag .50
     L bp     S co     S co     L co     L co     L co     L co
```

The three edges map onto each other under the 120° turn, point for point:

- **Each corner:** its own family's liquid.
- **Near each corner:** next to corner A the next family round (B + P) is solid. So is C + O next to corner B, and A + G next to corner C.
- **Along each edge:** two solid points, then liquid.

The interior agrees with this to within one-run noise. Each family is solid in the part of the triangle where its **predator** has the most weight: B + P toward corner A, C + O toward corner B, A + G toward corner C. This is the cyclic backfire from v5.1: leaning toward a species hands the grid to the family it attacks.

The v7.4 preset gives the same map as v7.4 (RULES_v7.4.md §4) up to noise. So all of v7.4's departures from three-fold symmetry come from the five switches.

These results are preliminary: one grid size, 1 run per point.

## 7. Implementation

In the browser app, v8 is at the top of the Rule drop-down.

- **`main.js`:** the switch table is `state.lab`. The presets are `LAB_PRESETS`.
  - `proposeLab()` handles decay, attacks (`pincerBy()` generalises the pincer to any attacker species), contact and cannibalism.
  - `computeProductFlags()` reads the liquid switches.
  - `inheritSpecies()` drops non-parent products using a per-step `noVote` table. That table also implements v7.4's G rule.
  - Every earlier rule keeps its own code path.
- **`lab.js`:** the switch table, status line, presets and Rotate button.
