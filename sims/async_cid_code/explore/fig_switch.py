"""Figure of the synchrony-driven first-order Life-Seeds switch (variant 'free').

(a) activity of each species on the Life-rich and Seeds-rich branches (L = 256);
(b) interface velocity v(alpha), coarse scan and fine scan at Ly = 128 / 256;
(c) CID (LZ77) and ctx12 code length of the occupancy field on both branches;
(d) strip snapshots (512 x 128) of the Life|Seeds interface at alpha = 0.66 and 0.72.
Inputs: char_branch.jsonl, char_front.jsonl, front.jsonl. Output: fig_switch.png
"""
import json
from collections import defaultdict

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import ListedColormap
from matplotlib.gridspec import GridSpec

import competition as C

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
INK, INK2 = "#191919", "#666666"
LIFE, SEEDS = "#257de0", "#f47230"
ALPHA_STAR = 0.689

br = [json.loads(l) for l in open("char_branch.jsonl")]
fine = [json.loads(l) for l in open("char_front.jsonl")]
coarse = [json.loads(l) for l in open("front.jsonl") if json.loads(l)["variant"] == "free"]


def branch(init, key):
    rows = sorted([r for r in br if r["init"] == init], key=lambda r: r["alpha"])
    return np.array([r["alpha"] for r in rows]), np.array([r[key] for r in rows], float)


fig = plt.figure(figsize=(13, 9.6))
gs = GridSpec(3, 3, figure=fig, height_ratios=[1, 1, 0.9], hspace=0.55, wspace=0.28,
              left=0.07, right=0.97, top=0.89, bottom=0.05)

# (a) activities on both branches
ax = fig.add_subplot(gs[0:2, 0])
# Life-rich branch: lines (continuous); Seeds-rich branch: open markers only (it jumps where Life nucleates)
a, cl = branch("life_rich", "chiL"); _, cs = branch("life_rich", "chiS")
ax.plot(a, cl, "-o", ms=4, color=LIFE, lw=1.8)
ax.plot(a, cs, "-o", ms=4, color=SEEDS, lw=1.8)
a, cl = branch("seeds_rich", "chiL"); _, cs = branch("seeds_rich", "chiS")
ax.plot(a, cl, "s", ms=6, color=LIFE, mfc="white", mew=1.4)
ax.plot(a, cs, "s", ms=6, color=SEEDS, mfc="white", mew=1.4)
ax.axvline(ALPHA_STAR, color="0.4", ls=":", lw=1)
ax.text(ALPHA_STAR + 0.006, 0.505, "α* = 0.689", color=INK, fontsize=8.5)
ax.axvline(0.3953, color="0.75", ls=":", lw=1)
ax.text(0.40, 0.505, "Seeds alone: α_c = 0.395", color=INK2, fontsize=7.5)
ax.set_xlabel("α", color=INK2); ax.set_ylabel("activity of species (unstable fraction)", color=INK2)
ax.set_title("(a) Two active phases with hysteresis (L = 256)", loc="left", color=INK)
ax.plot([], [], "-o", ms=4, color="0.3", label="from Life-rich start")
ax.plot([], [], "s", ms=6, color="0.3", mfc="white", label="from Seeds-rich start")
ax.plot([], [], "-", lw=6, color=LIFE, label="Life species"); ax.plot([], [], "-", lw=6, color=SEEDS, label="Seeds species")
ax.legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(0.0, 0.94))
ax.annotate("Life nucleates in the\nmetastable Seeds phase\n(α = 0.42, 0.50, 0.60)", xy=(0.60, 0.18), xytext=(0.74, 0.17),
            fontsize=7.5, color=INK2, arrowprops=dict(arrowstyle="-", color="0.6", lw=0.8))
ax.set_ylim(-0.01, 0.53)

# (b) interface velocity
ax = fig.add_subplot(gs[0, 1:])
g = defaultdict(list)
for r in coarse:
    g[r["alpha"]].append(r["v"])
a = np.array(sorted(g)); v = np.array([np.nanmean(g[x]) for x in a])
ax.plot(a, v, "o-", color="0.55", ms=3.5, lw=1.2, label="coarse, Ly = 128 (2 seeds)")
for ly, col in [(128, "#1f5fa8"), (256, "#0b2f5e")]:
    g = defaultdict(list)
    for r in fine:
        if r["Ly"] == ly:
            g[r["alpha"]].append(r["v"])
    af = np.array(sorted(g)); vf = np.array([np.nanmean(g[x]) for x in af])
    ef = np.array([np.nanstd(g[x]) / np.sqrt(len(g[x])) for x in af])
    ax.errorbar(af, vf, ef, fmt="o", ms=4, color=col, capsize=2, label=f"fine, Ly = {ly} (4 seeds)")
ax.axhline(0, color="k", lw=0.8); ax.axvline(ALPHA_STAR, color="0.4", ls=":", lw=1)
ax.text(0.41, 0.03, "Life invades Seeds", color=LIFE, fontsize=9)
ax.text(0.80, 0.03, "Seeds invades Life", color=SEEDS, fontsize=9)
ax.set_xlabel("α", color=INK2); ax.set_ylabel("interface velocity v\n(cells per update per cell)", color=INK2)
ax.set_title("(b) Interface velocity changes sign at α* = 0.689 ± 0.002, for both strip heights", loc="left", color=INK)
ax.legend(frameon=False, fontsize=8, loc="lower left")

# (c) CID on both branches
ax = fig.add_subplot(gs[1, 1:])
a, k = branch("life_rich", "K_lz77"); _, kc = branch("life_rich", "K_ctx12")
ax.plot(a, k, "-o", ms=4, color="#3b6fb6", lw=1.6)
ax.plot(a, kc, "-o", ms=4, color="#a33b20", lw=1.6)
a, k = branch("seeds_rich", "K_lz77"); _, kc = branch("seeds_rich", "K_ctx12")
ax.plot(a, k, "s", ms=6, color="#3b6fb6", mfc="white", mew=1.4)
ax.plot(a, kc, "s", ms=6, color="#a33b20", mfc="white", mew=1.4)
ax.axvline(ALPHA_STAR, color="0.4", ls=":", lw=1)
ax.text(1.005, 0.795, "CID (LZ77)", color="#3b6fb6", fontsize=8.5, va="center")
ax.text(1.005, 0.725, "ctx12", color="#a33b20", fontsize=8.5, va="center")
ax.set_xlim(0.38, 1.07)
ax.annotate("same α, two phases:\nCID 0.86 vs 0.74", xy=(0.70, 0.80), xytext=(0.745, 0.88), fontsize=7.5, color=INK2,
            arrowprops=dict(arrowstyle="-", color="0.6", lw=0.8))
ax.set_xlabel("α", color=INK2); ax.set_ylabel("code length 𝒦 of occupancy".replace("𝒦", "K"), color=INK2)
ax.set_title("(c) CID jumps at the switch and is double-valued in the hysteresis loop", loc="left", color=INK)
ax.text(0.41, 0.25, "lines: from Life-rich start\nopen squares: from Seeds-rich start", fontsize=7.5, color=INK2)

# (d) strip snapshots
cmap = ListedColormap(["#ffffff", LIFE, SEEDS])
snap_t = [0, 400, 1200]
for j, alpha in enumerate([0.55, 0.80]):
    rng = C.seed_rng("front", "free", alpha, 0)
    rule = C.make_rule("free")
    s = np.zeros((128, 512), np.int8)
    s[:, :256] = (rng.random((128, 256)) < 0.35).astype(np.int8)
    s[:, 256:] = 2 * (rng.random((128, 256)) < 0.30).astype(np.int8)
    frames = {0: s.copy()}
    n = int(np.ceil(max(snap_t) / alpha))
    keep = {int(round(t / alpha)): t for t in snap_t[1:]}
    for t in range(1, n + 1):
        s = np.where(rng.random(s.shape) < alpha, rule(s), s).astype(np.int8)
        if t in keep:
            frames[keep[t]] = s.copy()
    sub = gs[2, :].subgridspec(len(snap_t), 2, hspace=0.08, wspace=0.12)
    for i, t in enumerate(snap_t):
        axs = fig.add_subplot(sub[i, j])
        axs.imshow(frames[t], cmap=cmap, vmin=0, vmax=2, interpolation="nearest", aspect="auto")
        axs.set_xticks([]); axs.set_yticks([])
        axs.set_ylabel(f"τ = {t}", rotation=0, ha="right", va="center", fontsize=8, color=INK2)
        if i == 0:
            word = "Life (blue) invades Seeds" if alpha < ALPHA_STAR else "Seeds (orange) invades Life"
            axs.set_title(f"(d) α = {alpha}: {word} (512 × 128 strip)", loc="left", color=INK, fontsize=9)

fig.suptitle("Life vs Seeds under α-asynchronous updating: a synchrony-driven first-order transition",
              x=0.07, ha="left", fontsize=13, color=INK, y=0.975)
fig.text(0.07, 0.925, "Alone, Life is active below α = 0.911 and Seeds above 0.395. Competing for space, they switch "
         "discontinuously at α* = 0.689:\nLife stays metastable up to ≈ 0.72, Seeds down to ≈ 0.40, "
         "where Life can still nucleate.", fontsize=9, color=INK2)
fig.savefig("fig_switch.png", dpi=140)
print("saved fig_switch.png")
