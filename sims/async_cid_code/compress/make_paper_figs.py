"""Figures for the reframed article, from async_rules_compare.jsonl.
figA_life_compress.png   Life (and HighLife): R vs alpha by estimator; decay at alpha_c; exponent of K vs exponent of rho
figB_rules_compress.png  HighLife, 2x2, Maze, Day & Night: R vs alpha, LZ77 vs context models
figC_exact.png           st9 / chi h2(alpha) and excess / KT-regret bound, all rules
"""
import json
from collections import defaultdict

import matplotlib.pyplot as plt
import numpy as np

plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
runs = [json.loads(l) for l in open("async_rules_compare.jsonl")]
by = defaultdict(list)
for r in runs:
    by[r["rule"]].append(r)
COL = {"lz77": "#3b6fb6", "lzma": "#8fb3df", "ctx4": "#e0a03a", "ctx12": "#a33b20"}
LAB = {"lz77": "LZ77 (CID)", "lzma": "lzma", "ctx4": "ctx4", "ctx12": "ctx12"}
AC = {"Life": 0.911, "HighLife": 0.961, "2x2": 0.245, "Day & Night": 0.315}


def late_R(r, e):
    fr = [f for f in r["frames"] if f.get("final")] if r["absorbed_at"] else r["frames"][-3:]
    fr = [f for f in fr if "K_shuf" in f]
    return np.mean([f["K"][e] / f["K_shuf"][e] for f in fr]) if fr else np.nan


def R_curve(rule, e):
    g = defaultdict(list)
    for r in by[rule]:
        g[r["alpha"]].append(late_R(r, e))
    a = np.array(sorted(g))
    return a, np.array([np.nanmean(g[x]) for x in a]), np.array([np.nanstd(g[x]) for x in a])


def slope(t, y, t1, t2):
    t, y = np.asarray(t, float), np.asarray(y, float)
    m = (t >= t1) & (t <= t2) & (y > 0)
    return -np.polyfit(np.log(t[m]), np.log(y[m]), 1)[0]


# ---------- Fig A: Life ----------
fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
for e in ["lz77", "lzma", "ctx4", "ctx12"]:
    a, m, s = R_curve("Life", e)
    ax[0].errorbar(a, m, s, fmt="o-", ms=3, lw=1.2, capsize=2, color=COL[e], label=LAB[e])
ax[0].axvline(AC["Life"], color="0.5", ls=":", lw=1)
ax[0].set_xlabel("α"); ax[0].set_ylabel("R = K / K(site-shuffled)")
ax[0].set_title("(a) Life: late-time R (3 seeds, L = 256)", loc="left"); ax[0].legend(frameon=False, fontsize=8)

r = next(x for x in by["Life"] if x["alpha"] == 0.909 and x["seed"] == 0)
fr = [f for f in r["frames"] if not f.get("final")]
t = np.array([f["t_eff"] for f in fr])
for name, y, c, ls in [("χ (activity)", [f["chi"] for f in fr], "k", "-"), ("d (density)", [f["rho"] for f in fr], "0.55", "-")] + \
        [(LAB[e], [f["K"][e] for f in fr], COL[e], "--") for e in ["lz77", "ctx12"]]:
    y = np.array(y, float)
    ax[1].loglog(t, y / y[0], ls, color=c, lw=1.4, label=name)
ax[1].set_xlabel("τ (updates per cell)"); ax[1].set_ylabel("y(τ) / y(1)")
ax[1].set_title("(b) Life, α = 0.909: decay", loc="left"); ax[1].legend(frameon=False, fontsize=8)

for rule, mk, win in [("Life", "o", (30, 30000)), ("HighLife", "s", (30, 10000))]:
    for r in by[rule]:
        if (rule == "Life" and r["alpha"] not in (0.906, 0.909, 0.912)) or (rule == "HighLife" and r["alpha"] not in (0.955, 0.96, 0.965)):
            continue
        fr = [f for f in r["frames"] if not f.get("final")]
        t = [f["t_eff"] for f in fr]
        xr = slope(t, [f["rho"] for f in fr], *win)
        for e in ["lz77", "ctx12"]:
            ax[2].plot(xr, slope(t, [f["K"][e] for f in fr], *win), mk, color=COL[e], ms=5, mfc="none" if rule == "HighLife" else COL[e])
lim = [0.15, 0.42]
ax[2].plot(lim, lim, "k-", lw=0.8)
ax[2].set_xlim(lim); ax[2].set_ylim(0.12, 0.42)
ax[2].set_xlabel("decay exponent of d"); ax[2].set_ylabel("decay exponent of K")
ax[2].set_title("(c) K exponent vs density exponent", loc="left")
ax[2].plot([], [], "o", color=COL["ctx12"], label="ctx12, Life"); ax[2].plot([], [], "o", color=COL["lz77"], label="LZ77, Life")
ax[2].plot([], [], "s", color="0.3", mfc="none", label="HighLife (open)"); ax[2].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig("figA_life_compress.png", dpi=150)

# ---------- Fig B: other rules ----------
fig, axs = plt.subplots(1, 4, figsize=(14, 3.4))
for ax, rule in zip(axs, ["HighLife", "2x2", "Day & Night", "Maze"]):
    for e in ["lz77", "lzma", "ctx4", "ctx12"]:
        a, m, s = R_curve(rule, e)
        ax.plot(a, m, "o-", ms=3, lw=1.2, color=COL[e], label=LAB[e])
    if rule in AC:
        ax.axvline(AC[rule], color="0.5", ls=":", lw=1)
    ax.set_xlabel("α"); ax.set_title(f"{rule}", loc="left")
axs[0].set_ylabel("late-time R"); axs[0].legend(frameon=False, fontsize=8)
for ax, lab in zip(axs, "abcd"):
    ax.set_title(f"({lab}) " + ax.get_title(loc="left"), loc="left")
fig.tight_layout(); fig.savefig("figB_rules_compress.png", dpi=150)

# ---------- Fig C: exact dynamical entropy ----------
from scipy.special import xlogy  # noqa: E402
fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.6))
marks = {"Life": "o", "HighLife": "s", "2x2": "^", "Day & Night": "v", "Morley": "D", "Maze": "P", "Anneal": "X"}
for rule, mk in marks.items():
    P = np.array([(f["chi"], f["st9"] / f["st_exact"], (f["st9"] - f["st_exact"]) / f["st9_regret"])
                  for r in by[rule] if r["alpha"] < 1 for f in r["frames"]
                  if "st9" in f and f["chi"] * 65536 >= 500])
    if len(P):
        ax[0].loglog(P[:, 0], P[:, 1], mk, ms=3, alpha=0.6, label=rule)
        ax[1].semilogx(P[:, 0], P[:, 2], mk, ms=3, alpha=0.6)
ax[0].axhline(1, color="k", lw=0.8)
ax[0].set_xlabel("χ"); ax[0].set_ylabel("ĥ_st / χ h₂(α)")
ax[0].set_title("(a) space-time code length / exact rate", loc="left"); ax[0].legend(frameon=False, fontsize=7, ncol=2)
ax[1].axhline(1, color="k", lw=0.8)
ax[1].set_xlabel("χ"); ax[1].set_ylabel("(ĥ_st − χ h₂(α)) / KT regret bound")
ax[1].set_title("(b) excess / learning-cost bound", loc="left"); ax[1].set_ylim(0.4, 1.1)
fig.tight_layout(); fig.savefig("figC_exact.png", dpi=150)
print("ok")
