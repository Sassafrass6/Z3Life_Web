# TriLife v9: rules

v9 has **exactly the same rules as v8** (the symmetry lab, [RULES_v8_lab.md](RULES_v8_lab.md)): same switches, presets, defaults and random draws, so a v9 run reproduces the v8 run with the same seed bit for bit. It is the app's default rule.

The only addition is a **Colour palette** menu, shown when v9 is selected:

| Cell | Primary | Soft (default) |
|---|---|---|
| A (yellow) | #eeff00 | #f0e442 |
| G (green) | #2e9e4f | #009e73 |
| B (blue) | #2f6fdb | #0072b2 |
| P (purple) | #8a4fc7 | #cc79a7 |
| C (red) | #f22828 | #d55e00 |
| O (orange) | #f28c28 | #e69f00 |

The palette recolours the grid, the population plot and the labels. Both yellows are too light to read as text on white, so text and the A plot line use a darker stand-in (#8c9600 for Primary, #9a8c00 for Soft). Every other rule keeps the Primary palette.

The headless runner (tools/traj_run.js) loads main.js, so new runs can use v9 (variant 23); old run folders keep their own copy of main.js. The Rust engine doesn't know v9; use v8 there, which gives the same dynamics.
