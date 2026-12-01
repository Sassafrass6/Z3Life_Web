"""Triangle 'heatmaps' of CID along the high-symmetry paths, one panel per alpha (rps3).

Triangle: vertex A on top, B bottom-left, C bottom-right; a point is (w_A, w_B, w_C).
Paths drawn: the three edges and the three medians; each median is split at the centre into
the vertex->centre line and the centre->edge-midpoint line. Colour = CID (shared scale).
Point markers: filled circle = all three species alive, square = two, triangle = one, x = none.
Usage: python fig_rps3_paths.py [quantity] [scale] [file]
  quantity: cid (default), R, act
  file:     input jsonl (default rps3_paths.jsonl; rps3_dense_fluct.jsonl for the dense alpha sweep)
  scale:    shared (one colour scale for all alpha, default) or per (each panel its own range,
            to show the structure along the paths at fixed alpha)
Multiple seeds at the same point are averaged; survival marker uses the majority of seeds.
"""
import json
import sys
from pathlib import Path
from collections import defaultdict

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import LineCollection

from rps3 import paths

Q = sys.argv[1] if len(sys.argv) > 1 else "cid"
SCALE = sys.argv[2] if len(sys.argv) > 2 else "shared"
SRC = sys.argv[3] if len(sys.argv) > 3 else "rps3_paths.jsonl"
LABEL = {"cid": "CID (4-state, 1 = random)", "R": "R = CID / CID(shuffled)", "act": "activity (flips per site per step)",
         "dB": "density of B", "chi_B": "chi_B = N var(rho_B)", "tau_B": "autocorrelation time of rho_B (tau units)",
         "chi_act": "N var(activity)", "chi_cid": "N var(CID)"}.get(Q, Q)
VA, VB, VC = np.array([0.5, np.sqrt(3) / 2]), np.array([0.0, 0.0]), np.array([1.0, 0.0])


def xy(w):
    return w[0] * VA + w[1] * VB + w[2] * VC


rows = [json.loads(line) for line in open(SRC)]
rows = [r for r in rows if r.get(Q) is not None and np.isfinite(r[Q])]
by = defaultdict(lambda: defaultdict(list))
for r in rows:
    by[r["alpha"]][tuple(r["w"])].append(r)
alphas = sorted(by)
allv = [r[Q] for r in rows]
vmin, vmax = np.percentile(allv, 1), np.percentile(allv, 99)
cmap = plt.get_cmap("viridis")

pts = paths()
lines = defaultdict(list)            # path name -> ordered list of points
for w, tags in pts.items():
    for tag in tags:
        lines[tag].append(w)
segments = {}
c = (1 / 3, 1 / 3, 1 / 3)
for name, ws in lines.items():
    if name.startswith("med"):
        k = "ABC".index(name[3])
        ws = sorted(ws, key=lambda w: -w[k])          # vertex first
        i = ws.index(tuple(round(x, 4) for x in c))
        segments[f"{name[3]}->centre"] = ws[: i + 1]
        segments[f"centre->mid{name[3]}"] = ws[i:]
    else:
        a = "ABC".index(name[4])
        segments[name] = sorted(ws, key=lambda w: -w[a])

MARK = {3: "o", 2: "s", 1: "^", 0: "X"}
n = len(alphas)
ncol = min(4, n)
nrow = int(np.ceil(n / ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(4.1 * ncol, 3.9 * nrow), squeeze=False)
fig.subplots_adjust(wspace=0.4)
for ax in axes.flat:
    ax.set_axis_off()
for ax, a in zip(axes.flat, alphas):
    d = by[a]
    if SCALE == "per":
        vals = [np.mean([r[Q] for r in rs]) for rs in d.values()]
        vmin, vmax = min(vals), max(vals)
    ax.plot(*np.array([VA, VB, VC, VA]).T, color="0.8", lw=0.8, zorder=0)
    for seg in segments.values():
        have = [w for w in seg if w in d]
        if len(have) < 2:
            continue
        P = np.array([xy(w) for w in have])
        V = np.array([np.mean([r[Q] for r in d[w]]) for w in have])
        # fine interpolation so colour varies smoothly along the path
        sub, col = [], []
        for j in range(len(P) - 1):
            for f in np.linspace(0, 1, 12, endpoint=False):
                p0, p1 = P[j] + f * (P[j + 1] - P[j]), P[j] + (f + 1 / 12) * (P[j + 1] - P[j])
                sub.append([p0, p1])
                col.append(V[j] + (f + 1 / 24) * (V[j + 1] - V[j]))
        lc = LineCollection(sub, cmap=cmap, norm=plt.Normalize(vmin, vmax), linewidths=6, capstyle="round")
        lc.set_array(np.array(col))
        ax.add_collection(lc)
    for w, rs in d.items():
        alive = int(np.median([sum(r["alive"]) for r in rs]))
        v = np.mean([r[Q] for r in rs])
        ax.scatter(*xy(w), s=34, marker=MARK[alive], c=[cmap((v - vmin) / (vmax - vmin))],
                   edgecolors="white", linewidths=0.8, zorder=3)
    for lab, v, off in (("A", VA, (0, 0.06)), ("B", VB, (-0.05, -0.04)), ("C", VC, (0.05, -0.04))):
        ax.text(*(v + off), lab, ha="center", va="center", fontsize=11, weight="bold")
    ns = max(len(rs) for rs in d.values())
    ax.set_title(f"α = {a}   ({ns} seed{'s' if ns > 1 else ''})", fontsize=11)
    if SCALE == "per":
        smp = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin, vmax))
        cax = ax.inset_axes([0.93, 0.42, 0.035, 0.5])
        cbp = fig.colorbar(smp, cax=cax)
        cbp.ax.tick_params(labelsize=7)
    ax.set_xlim(-0.12, 1.12)
    ax.set_ylim(-0.12, 0.98)
    ax.set_aspect("equal")

if SCALE == "shared":
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin, vmax))
    cb = fig.colorbar(sm, ax=axes.ravel().tolist(), shrink=0.6, pad=0.02)
    cb.set_label(LABEL)
# spare panel: path-averaged value vs alpha (range over all path points shaded)
spare = list(axes.flat)[len(alphas):]
if spare:
    ax = spare[0]
    ax.set_axis_on()
    mean = [np.mean([np.mean([r[Q] for r in rs]) for rs in by[a_].values()]) for a_ in alphas]
    lo = [min(np.mean([r[Q] for r in rs]) for rs in by[a_].values()) for a_ in alphas]
    hi = [max(np.mean([r[Q] for r in rs]) for rs in by[a_].values()) for a_ in alphas]
    ax.fill_between(alphas, lo, hi, color="0.85", label="range over path points")
    ax.plot(alphas, mean, "o-", color="#257de0", lw=2, ms=5, label="mean over paths")
    ax.set_xlabel("α")
    ax.set_title(f"path-averaged {Q.upper() if Q != 'act' else Q} vs α", fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
handles = [plt.Line2D([], [], ls="", marker=MARK[k], color="0.4", label=f"{k} species alive") for k in (3, 2, 1, 0)]
fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False, fontsize=9)
fig.suptitle("Coordination-order RPS v3 (inherited species): " + LABEL + " along the high-symmetry paths",
             fontsize=12)
TAG = "" if SRC == "rps3_paths.jsonl" else "_" + Path(SRC).stem
fig.savefig(f"fig_rps3_paths{TAG}_{Q}_{SCALE}.png", dpi=150, bbox_inches="tight")
print("saved", f"fig_rps3_paths{TAG}_{Q}_{SCALE}.png", "alphas", alphas)
