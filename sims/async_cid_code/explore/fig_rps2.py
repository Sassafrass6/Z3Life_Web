"""Ternary maps for rps2 (colour-blind Life body, triangle sets newborn types).

Row 1: total live density at alpha = 0.5, 0.8, 1.0 (fine triangle grid, n = 20).
Row 2: A's share of live cells.
Bottom: total density and A density along w_B = w_C (2 seeds), with Life-alone reference levels.
Inputs: rps2_a{alpha}.jsonl, rps2_line.jsonl. Output: fig_rps2.png
"""
import json
from collections import defaultdict

import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
INK, INK2 = "#191919", "#666666"
ALPHAS = [0.5, 0.8, 1.0]
S3 = np.sqrt(3) / 2


def xy(w):
    wa, wb, wc = w
    return wc + 0.5 * wa, S3 * wa


def ternary_axes(ax):
    ax.plot([0, 1, 0.5, 0], [0, 0, S3, 0], color="0.3", lw=0.8)
    ax.text(0.5, S3 + 0.04, "A only", ha="center", fontsize=8.5, color=INK)
    ax.text(-0.03, -0.06, "B only", ha="center", fontsize=8.5, color=INK)
    ax.text(1.03, -0.06, "C only", ha="center", fontsize=8.5, color=INK)
    ax.plot(*xy((1 / 3, 1 / 3, 1 / 3)), "+", color="0.2", ms=7)
    ax.set_aspect("equal"); ax.axis("off")
    ax.set_xlim(-0.08, 1.08); ax.set_ylim(-0.1, S3 + 0.1)


fig = plt.figure(figsize=(13, 11))
gs = fig.add_gridspec(3, 3, height_ratios=[1, 1, 0.9], hspace=0.3, wspace=0.08,
                      left=0.05, right=0.92, top=0.88, bottom=0.07)
for j, a in enumerate(ALPHAS):
    R = [json.loads(l) for l in open(f"rps2_a{a}.jsonl")]
    P = np.array([xy(r["w"]) for r in R])
    tot = np.array([r["dA"] + r["dB"] + r["dC"] for r in R])
    shareA = np.array([r["dA"] / t if t > 1e-3 else np.nan for r, t in zip(R, tot)])
    tri = mtri.Triangulation(P[:, 0], P[:, 1])
    ax = fig.add_subplot(gs[0, j]); ternary_axes(ax)
    im1 = ax.tripcolor(tri, tot, cmap="Blues", vmin=0, vmax=0.45, shading="gouraud")
    ax.tricontour(tri, tot, levels=[0.06], colors="#f47230", linewidths=1.6)
    ax.set_title(f"α = {a}: total live density", color=INK, loc="left")
    ax = fig.add_subplot(gs[1, j]); ternary_axes(ax)
    m = np.isfinite(shareA)
    tri2 = mtri.Triangulation(P[m, 0], P[m, 1])
    im2 = ax.tripcolor(tri2, shareA[m], cmap="Purples", vmin=0, vmax=1, shading="gouraud")
    ax.set_title(f"α = {a}: A's share of live cells", color=INK, loc="left")
cax = fig.add_axes([0.93, 0.62, 0.01, 0.2]); cb = fig.colorbar(im1, cax=cax)
cb.set_label("total live density", color=INK2); cb.outline.set_visible(False)
cax = fig.add_axes([0.93, 0.36, 0.01, 0.2]); cb = fig.colorbar(im2, cax=cax)
cb.set_label("A share", color=INK2); cb.outline.set_visible(False)

# line scan
g = defaultdict(list)
for l in open("rps2_line.jsonl"):
    r = json.loads(l)
    g[(r["alpha"], round(r["w"][0], 3))].append(r)
cols = {0.5: "#8fb3df", 0.8: "#3b6fb6", 1.0: "#0b2f5e"}
ax = fig.add_subplot(gs[2, 0:2])
for a in ALPHAS:
    wa = np.array(sorted(k[1] for k in g if k[0] == a))
    tot = np.array([np.mean([r["dA"] + r["dB"] + r["dC"] for r in g[(a, x)]]) for x in wa])
    da = np.array([np.mean([r["dA"] for r in g[(a, x)]]) for x in wa])
    ax.plot(wa, tot, "-o", ms=3.5, color=cols[a], lw=1.8)
    ax.plot(wa, da, "--", color=cols[a], lw=1.2)
    ax.annotate(f"α = {a}", (wa[-1], tot[-1]), xytext=(6, 0), textcoords="offset points", va="center",
                fontsize=8.5, color=INK)
ax.axhline(0.03, color="0.6", ls=":", lw=1)
ax.text(0.005, 0.038, "frozen Life ash level (≈ 0.03)", fontsize=7.5, color=INK2)
ax.set_xlabel("w_A along the line w_B = w_C (0 = B/C edge, 1/3 = centre)", color=INK2)
ax.set_ylabel("density", color=INK2)
ax.set_title("Along w_B = w_C: total live density (solid) and A density (dashed), 2 seeds", loc="left", color=INK)
ax.set_xlim(0, 0.44)

fig.suptitle("Coordination-order rock-paper-scissors on a Life body: newborn types set by the triangle",
             x=0.05, ha="left", fontsize=13, color=INK, y=0.975)
fig.text(0.05, 0.925, "A converts B in one update, B kills C (two updates), C converts A only by a pincer of two "
         "simultaneous C births. L = 128, 1000 updates per cell.\nOrange line: total density 0.06, separating "
         "an active mixture from a near-frozen one. + marks the centre (equal birth types).",
         fontsize=9, color=INK2)
fig.savefig("fig_rps2.png", dpi=130)
print("saved fig_rps2.png")
