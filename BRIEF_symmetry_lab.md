# Brief: a "symmetry lab" rule for TriLife

**For:** the agent that maintains the TriLife browser app (`main.js`, `index.html`, `style.css`).
**Goal:** one new rule in the Rule drop-down. It starts from a version of v7.4 where all three families follow the same rules, and has switches that bring back v7.4's differences one family at a time. The player should be able to watch phases appear as the symmetry is broken step by step.

Read `RULES_v7.3.md` and `RULES_v7.4.md` first. This brief only describes what is new. Leave every existing variant (V5 … V74) behaving exactly as it does now.

---

## 1. Why: the rules are almost symmetric

Rename the families cyclically, A → B → C → A, with the products following their parents (G → P → O → G). At the same time, move the weights round to match, so the new w = (w_C, w_A, w_B). Most v7.4 rules turn into themselves under this renaming. For example, "B with 3+ A neighbours becomes G" turns into "C with 3+ B neighbours becomes P", which is also a rule.

If every rule did this, the phase map would repeat under a 120° rotation of the weight triangle. In v7.4, four rules do not, and each one singles out one family:

| Rule, for family X (product X′) | A + G | B + P | C + O |
|---|---|---|---|
| X′ counts as an X parent in births | **no** (v7.4) | yes | yes |
| How X attacks the next species | 3+ count | 3+ count | **pincer** |
| X′ survives on 2–3 where w_X > 1/3 ("liquid") | no | **yes** | no |
| X touching a surviving X′ becomes X′ with prob ramp(w_X) ("cannibalism") | no | **yes** | no |
| X decays at δ × (1 − ramp(w_X)) | **yes** | no | no |

"Next species": A attacks B, B attacks C, C attacks A.

Every other rule is already symmetric and stays exactly as it is in v7.4. That covers:
- the birth count and the weighted vote;
- survival on 2–3, or on 4 next to the cell's own product;
- attack success p_S = w_S / max w;
- product contact (P converts A, O converts B, G converts C);
- reverts, killers, and the product survival range 1–4.

**The idea:** make each of the five rows a switch **per family**, so the settings panel *is* this table. A row is symmetric when its three switches match. The rule as a whole is symmetric when every row is.

## 2. The new variant

- Constant: `const V8 = 22;` (or whatever name the user picks; call it "symmetry lab" in the drop-down). Put it at the top of the Rule list.
- It is v7.4 in every respect except the five rows above, which come from a settings object:

```js
state.lab = {
  parent:    [true,  true,  true ],   // X′ counts as an X parent (index 0 = A+G, 1 = B+P, 2 = C+O)
  pincer:    [false, false, false],   // false: attack by 3+ count; true: attack by pincer
  liquid:    [false, false, false],   // X′ survives on 2-3 where w_X > 1/3
  cannibal:  [false, false, false],   // X touching a surviving X′ becomes X′, prob ramp(w_X)
  decay:     [false, false, false],   // X decays at state.decay × (1 − ramp(w_X))
};
```

The default above is the **symmetric core**: every row has all three switches equal.

- V8 must use: weighted births, the plain pincer (no FRESH_C), `prodBirth` off (products fold into their parent), the v7 parent-product support (survive on 4), and G does **not** decay.

## 3. What each switch does

Use these helpers: `SP = [0, A, B, C]` (the family's original), `PROD = [0, G, P, O]` (its product, the same as `OWN_PRODUCT`), `NEXT = [0, B, C, A]` (the species it attacks), and family index `f = s − 1` for s = A, B, C.

### 3.1 `parent[f]`: does the product vote in births?

This generalises `greenNoVote()` in `inheritSpecies()`. For each family whose `parent[f]` is false:
- drop `cnt[PROD]` from the parent counts, the same way v7.4 drops G;
- skip that product in the random-copy fallback.

The birth still needs exactly 3 *live* neighbours, and non-parent products still count toward the 3. If no parents are left, the cell stays empty.

Check: `parent = [false, true, true]` must give exactly v7.4's births.

### 3.2 `pincer[f]`: how family f attacks

Family f's attack on a cell of species `NEXT[f]`:
- **count** (`pincer[f]` false): the cell has `cnt[SP[f]] >= 3`. Only the original species counts, not its product. This is the current rule for A and B.
- **pincer** (`pincer[f]` true): on one of the four axes, both opposite neighbours are `SP[f]`. This is `plainPincer`, generalised from C to any attacker species.

If the test passes, the attack succeeds with probability p_f and the cell becomes `PROD[f]`, as now.

In `proposeV5`, the attacker of s is the family f with `NEXT[f] = s`: B is attacked by A, C by B, A by C.

Check: `pincer = [false, false, true]` is v7.4.

### 3.3 `liquid[f]`: product survival range

This generalises `pLiquid()`. In `computeProductFlags`, product `PROD[f]` uses the range `V7_P_LO..V7_P_HI` (2–3) when `liquid[f]` is on **and** `w[SP[f]] > 1/3`. Otherwise it uses `prodLo..prodHi`.

Check: `liquid = [false, true, false]` is v7.4.

### 3.4 `cannibal[f]`: cannibalism

This generalises the v7 cannibal block in `proposeV5`. If `cannibal[f]` is on, an original `SP[f]` touching a surviving `PROD[f]` adds the candidate `PROD[f]`, with probability `ramp(w[SP[f]])`.

There are still at most 3 candidates (attack, contact, cannibalism), so `cand` stays length 3. Keep the candidates in this order: attack, contact, cannibalism.

Check: `cannibal = [false, true, false]` is v7.4.

### 3.5 `decay[f]`: decay

An original `SP[f]` with `decay[f]` on dies with probability `state.decay × (1 − ramp(w[SP[f]]))`. This check comes before everything else, as in `decays()` now.

Check: `decay = [true, false, false]` is v7.4.

## 4. Controls

When V8 is selected, show a **switch table** in the panel laid out like the table in section 1: rows = the five rules, columns = A+G, B+P, C+O, using the family colours.
- Use checkboxes, except the attack row, which is a two-way toggle: "3+ count" / "pincer".
- **Symmetry indicator:** next to the table, show "symmetric" when every row has three equal switches. Otherwise list the rows that aren't symmetric.
- **Presets** (buttons):
  - **Symmetric core:** the defaults in section 2.
  - **v7.3:** `parent` all true; `pincer` C only; `liquid` B only; `cannibal` B only; `decay` A only.
  - **v7.4:** the same as v7.3, but `parent = [false, true, true]`.
  - **One break:** the symmetric core plus a single break chosen from a small menu: "G not a parent", "C pincer", "B liquid", "B cannibal", "A decay". This is the main tool for watching a transition appear.
- **Rotate everything** (button): shift every row of the switch table one column to the right, move the weights from (w_A, w_B, w_C) to (w_C, w_A, w_B), and relabel every cell on the grid (A→B, B→C, C→A, G→P, P→O, O→G). The player should see the same game going on with the colours renamed. This is both a nice demonstration and a live check of the code (section 5).
- Changing switches mid-run is fine. Clear nothing; the new rules apply from the next step.

## 5. Tests

Run these headless under node with `Math.random` replaced by a seeded generator. `sims/lifecid/analysis/v5_jscheck.mjs` shows how to load `main.js` with DOM stubs.

1. **Regression.** With the v7.4 preset, V8 must give a grid identical, cell for cell, to V74 after 500 steps from the same start and the same random sequence. Likewise the v7.3 preset against V73. This needs V8 to call `Math.random` in the same places and order as the existing code, so keep the order of the checks.
2. **Exact rotation test.** Pick weights with no ties, e.g. w = (0.47, 0.31, 0.22), and any switch pattern. Run 300 steps from grid g. Separately, run 300 steps from the relabelled grid σ(g), with weights (w_C, w_A, w_B) and the switch table shifted one column right. Relabel the first result with σ; the two final grids must be identical. Do this for:
   - the symmetric core;
   - the v7.4 pattern;
   - each "one break" preset.

   One caveat: tied votes are broken by scanning types in order, so they don't rotate exactly. That's why the test weights must avoid ties. Don't use the centre or any of the vote lines w_i = w_j and w_i = 2w_j.
3. **Symmetric core at the centre.** At w = (1/3, 1/3, 1/3) and α = 0.65, over 50 random starts, the mean A+G, B+P and C+O densities after 500 updates per cell agree within their errors.
4. **Each switch alone.** The cases in `RULES_v7.4.md` §5 still hold under the v7.4 preset.

## 6. Documentation

Write a `RULES_` file for the new rule in the same style as the others. Cover the switch table, the presets and the meaning of "symmetric". Note that the decay slider only matters when a `decay` switch is on.

## 7. Out of scope

- Continuous strength sliders per break, e.g. "G votes with weight s". These would let a transition be followed smoothly from the symmetric core to v7.4. Worth doing later, once the switches work.
- The Rust simulator (`sims/lifecid`). It will get the same switches separately, so its sweeps can map each break across the triangle.
