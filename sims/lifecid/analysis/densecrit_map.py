"""First look at the dense whole-triangle alpha windows (runs/v74/sweep_dense_crit.jsonl) next to the existing sweep
(runs/v74/sweep_all2.jsonl): per point and alpha, the mean end active area over the 8 seeds (share of 8x8 blocks that are
gas; frozen or settled runs count 0; runs down to one species follow plain Life: their gas counts below alpha 0.910, 0 above). Ternary maps, one per alpha.
--mixed: only runs that still hold two or more species at the end (no single-species rule needed); points with no mixed run are grey.
usage: python densecrit_map.py out.png [--mixed] [--json out]"""
import json, sys
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

MIXED = "--mixed" in sys.argv

def load(fn, keep=None):
    d = defaultdict(list)
    for line in open(fn):
        r = json.loads(line)
        a = round(r["alpha"], 3)
        if keep and a not in keep:
            continue
        frozen = r["absorbed_step"] is not None or r["settled_step"] is not None
        ph = r.get("phase") or {}
        # end active area: share of 8x8 blocks with >= 10% unstable cells (isolated flicker in frozen regions does not count);
        # a run that froze or settled counts 0; a monoculture keeps its gas (plain Life of one species)
        mono = r["mono_step"] is not None and not frozen
        if MIXED and mono:
            continue
        # one species left = plain asynchronous Life from then on: its gas lives below Life's alpha_c = 0.910 and dies above
        v = 0.0 if frozen else (float(ph.get("active_frac", 0.0)) if (not mono or a < 0.910) else 0.0)
        d[(a, tuple(round(x, 4) for x in r["w"]))].append(v)
    return d
D = load("runs/v74/sweep_dense_crit.jsonl")
D.update(load("runs/v74/sweep_all2.jsonl", keep={0.85, 0.9, 0.95, 1.0}) | {k: v for k, v in D.items()})
alphas = sorted({k[0] for k in D})
pts = sorted({k[1] for k in D})
share = {a: np.array([np.mean(D[(a, p)]) if (a, p) in D else np.nan for p in pts]) for a in alphas}
P = np.array(pts)
X = P[:, 2] + 0.5 * P[:, 1]; Y = P[:, 1] * np.sqrt(3) / 2        # A bottom-left, C bottom-right, B top
n = len(alphas); cols = 4; rows = int(np.ceil(n / cols))
cm = LinearSegmentedColormap.from_list("w2b", ["#f3f5f7", "#9cc3ee", "#1d55a8", "#0c2f6b"])
fig, axs = plt.subplots(rows, cols, figsize=(3.3 * cols, 3.1 * rows))
for ax in axs.ravel():
    ax.axis("off")
for ax, a in zip(axs.ravel(), alphas):
    s = share[a]
    nan = np.isnan(s)
    ax.scatter(X[nan], Y[nan], c="#c9ced3", s=34, marker="h", edgecolors="none")
    ax.scatter(X[~nan], Y[~nan], c=s[~nan], cmap=cm, vmin=0, vmax=1, s=34, marker="h", edgecolors="none")
    ax.plot([0, 1, 0.5, 0], [0, 0, np.sqrt(3) / 2, 0], color="#5b6369", lw=0.8)
    new = a not in (0.85, 1.0)
    ax.set_title(f"α = {a:.3f}" + ("" if new else "  (earlier sweep)"), fontsize=10, color="#111416" if new else "#5b6369")
    ax.text(-0.04, -0.06, "A", fontsize=9, color="#e6b400", fontweight="bold"); ax.text(1.0, -0.06, "C", fontsize=9, color="#d93a3a", fontweight="bold")
    ax.text(0.47, 0.89, "B", fontsize=9, color="#2f6fdb", fontweight="bold")
    ax.text(0.5, -0.12, f"gas > 10%: {np.mean(s[~nan] > 0.1):.0%} of points", ha="center", fontsize=8.5, color="#5b6369")
    ax.set_xlim(-0.08, 1.08); ax.set_ylim(-0.16, 0.95); ax.set_aspect("equal")
sm = plt.cm.ScalarMappable(cmap=cm, norm=plt.Normalize(0, 1))
cb = fig.colorbar(sm, ax=axs.ravel().tolist(), shrink=0.5, pad=0.01); cb.set_label("end active area (gas share of the board), mean of 8 seeds")
fig.suptitle("v7.4 whole triangle (231 points, L = 256): where a gas survives, α = 0.85 to 1.0" + ("; runs still mixed at the end only (grey: none)" if MIXED else ""), x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.savefig(sys.argv[1], dpi=140, bbox_inches="tight")
for a in alphas:
    print(f"a {a:.3f}: mean active area {np.nanmean(share[a]):.3f}; points with gas > 10% {np.mean(share[a][~np.isnan(share[a])] > 0.1):.2f}, > 50% {np.mean(share[a][~np.isnan(share[a])] > 0.5):.2f}, points with no run counted {np.isnan(share[a]).sum()}")
if "--json" in sys.argv:
    json.dump(dict(points=pts, share={str(a): share[a].tolist() for a in alphas}), open(sys.argv[sys.argv.index("--json") + 1], "w"))
