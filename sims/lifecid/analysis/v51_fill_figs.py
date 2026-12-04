"""Figures for the v5.1 alpha = 0.59 boundary fill-in: coarse dense map (n = 100) + fill (n = 400).
  python analysis/v51_fill_figs.py -> viz/v51edges/*.png"""
import json
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def load(f):
    S = defaultdict(list)
    for line in open(f):
        r = json.loads(line)
        st = r["settled_step"] if r["settled_step"] is not None else (r["absorbed_step"] if r["absorbed_step"] is not None else 6000)
        S[tuple(r["w"])].append(st)
    return S

D = load("runs/v51/dense059.jsonl"); F = load("runs/v51/fill059.jsonl")
xy = lambda w: (0.5 * w[..., 0] + w[..., 2], 0.866 * w[..., 0])
VMIN, VMAX = np.log10(200), np.log10(6000)

def layer(a, S, size):
    W = np.array(list(S)); X, Y = xy(W)
    v = np.log10([max(S[p]) for p in S])
    return a.scatter(X, Y, c=v, s=size, marker="h", cmap="viridis", vmin=VMIN, vmax=VMAX, linewidths=0)

def vote_lines(a, lw=0.8):
    for i in range(3):
        for j in range(i + 1, 3):
            m = 3 - i - j
            for k in (1, 2, 0.5):
                t = np.linspace(0, 1, 2); w = np.zeros((2, 3))
                wj = (1 - t) / (1 + k); w[:, i] = k * wj; w[:, j] = wj; w[:, m] = t
                X, Y = xy(w); a.plot(X, Y, color="#d93a3a", lw=lw, ls="-" if k == 1 else "--", alpha=0.8)

def frame(a):
    T = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 0, 0]], float); X, Y = xy(T)
    a.plot(X, Y, color="k", lw=1); a.set_aspect("equal"); a.axis("off")

fig, a = plt.subplots(figsize=(10, 9))
sc = layer(a, D, 16); layer(a, F, 2.2); vote_lines(a); frame(a)
for lab, (x, y, ha) in {"A": (0.5, 0.885, "center"), "B": (-0.02, -0.035, "right"), "C": (1.02, -0.035, "left")}.items():
    a.text(x, y, lab, ha=ha, fontsize=15, fontweight="bold")
zooms = {"pocket": (0.346, 0.177, 0.477), "finger": (0.406, 0.473, 0.122), "ac_edge": (0.80, 0.06, 0.14), "bc_edge": (0.09, 0.40, 0.51)}
for k, w in zooms.items():
    X, Y = xy(np.array(w)); a.text(X, Y, k.replace("_", "–").replace("ac", "A–C").replace("bc", "B–C") if False else {"pocket": "1", "finger": "2", "ac_edge": "3", "bc_edge": "4"}[k],
                                   fontsize=13, fontweight="bold", color="white", ha="center", va="center",
                                   bbox=dict(boxstyle="circle,pad=0.25", fc="#111416", ec="white"))
cb = plt.colorbar(sc, ax=a, shrink=0.6, label="steps to settle (max of 2 seeds; 6000 = never)")
cb.set_ticks(np.log10([200, 500, 1000, 2000, 6000])); cb.set_ticklabels(["200", "500", "1000", "2000", "6000"])
plt.savefig("viz/v51edges/overview.png", dpi=110, bbox_inches="tight"); plt.close()

for k, w in zooms.items():
    X, Y = xy(np.array(w)); r = 0.075 if k in ("pocket", "finger") else 0.11
    fig, a = plt.subplots(figsize=(6, 6))
    layer(a, D, 160 * (0.075 / r) ** 2); layer(a, F, 12 * (0.075 / r) ** 2); vote_lines(a, 1.2); frame(a)
    a.set_xlim(X - r, X + r); a.set_ylim(Y - r, Y + r)
    plt.savefig(f"viz/v51edges/zoom_{k}.png", dpi=100, bbox_inches="tight"); plt.close()
print("ok")
