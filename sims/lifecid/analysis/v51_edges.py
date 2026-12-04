"""Edges of the long-run regions on the dense v5.1 map (runs/v51/dense059.jsonl).

For each lattice point: max over seeds of the stop step (settled / frozen, 6000 = never settled).
The v5.1 birth vote is piecewise constant on the triangle: it switches on the lines w_i = w_j and
w_i = 2 w_j (all through a vertex). Points are grouped into vote cells by their vote table; a pair of
lattice neighbours whose stop class differs is a boundary pair, "rule" if the two points lie in different
vote cells (a vote line passes between them), "emergent" if they share a vote cell.
Stop classes: fast (< 350 steps), slow (350-5999), never (6000).
  python analysis/v51_edges.py  -> runs/v51/edges.json, runs/v51/figs/edges.png
"""
import json
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def vote_table(w):
    tab = 0
    start = [0, 4, 7, 9]
    for ca in range(4):
        for cb in range(4 - ca):
            c = [ca, cb, 3 - ca - cb]
            best, st = 0.0, 0
            for t in range(3):
                if c[t] == 0:
                    continue
                sc = c[t] * w[t]
                if sc > best + 1e-12:
                    best, st = sc, 1 << t
                elif sc > 0 and abs(sc - best) <= 1e-12:
                    st |= 1 << t
            tab |= st << (3 * (start[ca] + cb))
    return tab


def cls(s):
    return 0 if s < 350 else (2 if s >= 6000 else 1)


S = defaultdict(list)
n = None
for line in open("runs/v51/dense059.jsonl"):
    r = json.loads(line)
    st = r["settled_step"] if r["settled_step"] is not None else (r["absorbed_step"] if r["absorbed_step"] is not None else 6000)
    S[tuple(r["w"])].append(st)
pts = list(S)
n = round(1 / min(x for p in pts for x in p if x > 0))
idx = {(round(p[0] * n), round(p[1] * n)): p for p in pts}
mx = {p: max(S[p]) for p in pts}
vt = {p: vote_table(p) for p in pts}
pairs = {"rule": [], "emergent": []}
for (i, j), p in idx.items():
    for di, dj in ((1, 0), (0, 1), (1, -1)):
        q = idx.get((i + di, j + dj))
        if q is None or cls(mx[p]) == cls(mx[q]):
            continue
        kind = "rule" if vt[p] != vt[q] else "emergent"
        pairs[kind].append((p, q, mx[p], mx[q]))
print({k: len(v) for k, v in pairs.items()}, "vote cells:", len(set(vt.values())))
# emergent boundary points grouped by vote cell
by = defaultdict(list)
for p, q, a, b in pairs["emergent"]:
    by[vt[p]].append(((np.array(p) + np.array(q)) / 2, a, b))
for c, v in sorted(by.items(), key=lambda kv: -len(kv[1])):
    m = np.array([x[0] for x in v])
    print(f"vote cell {c:#010x}: {len(v)} emergent pairs, centre w = {m.mean(0).round(3)}, span wA {m[:,0].min():.2f}-{m[:,0].max():.2f} wB {m[:,1].min():.2f}-{m[:,1].max():.2f}")
xy = lambda w: (0.5 * w[..., 0] + w[..., 2], 0.866 * w[..., 0])
W = np.array(pts)
X, Y = xy(W)
fig, a = plt.subplots(figsize=(11, 10))
a.scatter(X, Y, c=[np.log10(mx[p]) for p in pts], s=14, marker="h", cmap="viridis", alpha=0.5)
for kind, col in (("rule", "white"), ("emergent", "red")):
    if pairs[kind]:
        M = np.array([(np.array(p) + np.array(q)) / 2 for p, q, _, _ in pairs[kind]])
        mx_, my_ = xy(M)
        a.scatter(mx_, my_, s=6, c=col, edgecolors="k" if col == "white" else None, linewidths=0.2, label=kind)
a.legend(); a.set_aspect("equal")
a.text(0.5, 0.88, "A"); a.text(-0.03, -0.03, "B"); a.text(1.0, -0.03, "C")
plt.savefig("runs/v51/figs/edges.png", dpi=80, bbox_inches="tight")
json.dump({k: [[list(p), list(q), a, b] for p, q, a, b in v] for k, v in pairs.items()}, open("runs/v51/edges.json", "w"))
