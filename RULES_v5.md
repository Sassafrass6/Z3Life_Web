# TriLife v5: rules

A two-dimensional cellular automaton with three original species (A, B, C) and three products (G, P, O). The originals follow Conway's Life and attack each other in a cycle. Each successful attack creates the attacker's product: a tougher type that lasts only while its parents keep making it.

## 1. Grid

- An N × N square grid that wraps around: the right edge joins the left and the top joins the bottom.
- A cell's neighbours are the 8 cells around it, including diagonals. A cell is not its own neighbour.

## 2. Cell types

| Value | Type  | Colour     | Kind         |
|-------|-------|------------|--------------|
| 0     | empty | light grey |              |
| 1     | A     | neon yellow | original     |
| 2     | B     | blue       | original     |
| 3     | C     | red        | original     |
| 4     | O     | orange     | product of C |
| 5     | P     | purple     | product of B |
| 6     | G     | green      | product of A |

All six non-empty types count as live neighbours for everyone.

Each cell also carries one hidden flag, **FRESH_C**. It is true only if the cell became C during the previous step.

## 3. The cycle

The originals attack in a cycle, A → B → C → A. Each successful attack turns its victim into the attacker's product:

| Product | Parent | Created when      | Killed by | When surviving, converts | When surviving, reverts     |
|---------|--------|-------------------|-----------|--------------------------|-----------------------------|
| **G**   | A      | A attacks B       | B or P    | neighbouring C into G    | neighbouring P back into B  |
| **P**   | B      | B attacks C       | C or O    | neighbouring A into P    | neighbouring O back into C  |
| **O**   | C      | C's pincer hits A | A or G    | neighbouring B into O    | neighbouring G back into A  |

Among the products, P kills G, O kills P, and G kills O. Each product reverts the product that kills it.

## 4. Parameters

- **Attack weights** (w_A, w_B, w_C) are a point in the triangle, adding up to 1. Each becomes a success probability:

  p_S = w_S / max(w_A, w_B, w_C)

  The strongest attack always succeeds, and a weight of 0 switches that attack off.
- **Synchrony α** (0 < α ≤ 1) is the chance that each cell updates in a given step.
- **Product settings:**

  | Setting                | Default |
  |------------------------|---------|
  | Products can be born   | off     |
  | Survival range lo–hi   | 1–4     |
  | Kill threshold k       | 2       |

## 5. Product status

At the start of each step, every product cell X with parent S is checked. All counts use the grid as it was at the start of the step:

- **own** = number of neighbours that are S or X
- **killers** = number of neighbours of X's two killer types

X is **surviving** if lo ≤ own ≤ hi **and** killers < k. Otherwise it is **dying**.

Only surviving products convert or revert their neighbours.

## 6. Local rule (proposed next state of cell X)

All counts come from the grid at the start of the step.

### X is empty

- If X has exactly 3 live neighbours, it is born; otherwise it stays empty.
- When products can't be born (the default), any product neighbour counts as its parent for this choice: G counts as A, P as B, O as C.
- If 2 or more of the 3 neighbours share a type, the newborn takes that type.
- If all 3 differ, the newborn copies one of them, chosen at random.
- So with the default setting, newborns are always A, B or C.

### X is a product (O, P or G)

Products ignore the Life rules and the attacks.

1. If any neighbour is a surviving product of the type that X kills, X reverts to its parent. A surviving G turns P into B, a surviving P turns O into C, and a surviving O turns G into A.
2. Otherwise, X stays if it is surviving (section 5) and becomes empty if it is dying.

### X is an original (A, B or C)

1. **Life proposal:** X survives if it has 2 or 3 live neighbours. Otherwise it would become empty.
2. **Possible conversions.** List every one that applies:
   - **Attack.** Each is tested with its own random draw, and succeeds with probability p.
     - X is B with 3+ A neighbours: succeeds with p_A, X → G.
     - X is C with 3+ B neighbours: succeeds with p_B, X → P.
     - X is A and the **pincer** applies: succeeds with p_C, X → O. The pincer applies if, along any of the four lines through X (vertical, horizontal and the two diagonals), one neighbour has FRESH_C and the opposite neighbour is C.
   - **Product conversion.**
     - X is A next to a surviving P: X → P.
     - X is B next to a surviving O: X → O.
     - X is C next to a surviving G: X → G.
3. **Result:**
   - No conversions: the Life proposal stands.
   - One conversion: X takes it.
   - Two conversions: X picks one at random, with equal chances.

## 7. One time step

1. Work out every cell's proposed state from the current grid (sections 5 and 6).
2. Each cell takes its proposal with probability α, and otherwise keeps its current state.
3. Set FRESH_C on every cell: true if it is now C and wasn't before, false otherwise. This includes cells that didn't update.
4. The new grid replaces the old one.

**Time:** τ = α × number of steps, which is the average number of updates per cell.

## 8. Starting grid

Each cell starts empty with probability 0.6, and as A, B or C with probability 0.4/3 each. There are no products and no FRESH_C at the start.

## 9. What the weights do

- The weights set how fast each product is created: w_A makes G, w_B makes P, w_C makes O.
- When products can't be born, the attacks are the only source of products, so the triangle sets how many of each exist.
- Births, survival, conversions and reversions never use the weights.

## 10. Checks

- A grid of only A cells runs as Conway's Life (born on 3, survives on 2–3). If α < 1, it runs as Life with random partial updating.
- With w_A = 0, G is never created. With the default setting, G also can't be born, so on the B–C edge any existing G only lasts as long as it survives.
- FRESH_C cells arise in two ways: from C births, and from a surviving P reverting O back into C.

## 11. Early observations

These use the default settings: N = 128, 1000 updates per cell, 2 runs per point. They are preliminary.

- **α = 0.65, centre of the triangle:** all six types coexist. Each original is at about 0.06–0.08 density and each product at about 0.08–0.10.
- **The triangle changes the balance.** The A-heavy point leans toward B, with fewer products. On the B–C edge, G is never made, the other products fade out, and C takes over.
- **α = 1:** the grid nearly freezes. C and all the products die out, leaving sparse A and B.

## 12. Implementation

In the browser app, v5 is the first option in the Rule drop-down. The rules are in `main.js`, in `step()`, `proposeV5()`, `computeProductFlags()` and `inheritSpecies()`.
