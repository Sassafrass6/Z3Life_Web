"""Tables and figure for run_async_rules.py output.
Prints: late-time K and R = K/K(site-shuffled) per rule and alpha for each estimator;
dynamical st9 vs the exact chi*h2(alpha); decay exponents near the transitions.
Saves fig_async_compressors.png and async_rules_compare_summary.json."""
import json
from collections import defaultdict

import matplotlib.pyplot as plt
import numpy as np

EST = ["lz77", "zlib", "bz2", "lzma", "ctx4", "ctx8", "ctx12"]
SHOW = ["lz77", "lzma", "ctx4", "ctx12"]
ALPHA_C = {"Life": 0.911, "HighLife": 0.961, "2x2": 0.245, "Day & Night": 0.315}
ORDER = ["Life", "HighLife", "2x2", "Day & Night", "Morley", "Maze", "Anneal"]
runs = [json.loads(l) for l in open("async_rules_compare.jsonl")]
by = defaultdict(list)
for r in runs:
    by[r["rule"]].append(r)
for k in by:
    by[k].sort(key=lambda r: r["alpha"])


def late(r, n=3):
    """Mean K and R over the last n frames (the final, frozen frame alone if absorbed)."""
    fr = [f for f in r["frames"] if f.get("final")] if r["absorbed_at"] else r["frames"][-n:]
    K = {e: np.mean([f["K"][e] for f in fr]) for e in EST}
    sh = [f for f in fr if "K_shuf" in f]
    R = {e: np.mean([f["K"][e] / f["K_shuf"][e] for f in sh]) if sh else np.nan for e in EST}
    return K, R, np.mean([f["chi"] for f in fr]), np.mean([f["rho"] for f in fr])


summary = {"late": {}, "dynamic": {}, "decay": {}}
print("=== Late-time K (ctx12 / lz77) and R = K/K_shuf for lz77, lzma, ctx4, ctx12 ===")
for rule in ORDER:
    print(f"\n{rule}  (alpha_c = {ALPHA_C.get(rule, '-')})")
    print(f"{'alpha':>6} {'runs':>4} {'abs':>4} {'rho':>6} {'chi':>8}  {'K_lz77':>7} {'K_ctx12':>7} {'ratio':>6}  "
          + " ".join(f"R_{e:>5}" for e in SHOW))
    summary["late"][rule] = []
    groups = defaultdict(list)
    for r in by[rule]:
        groups[r["alpha"]].append(r)
    for alpha in sorted(groups):
        rs = groups[alpha]
        ls = [late(r) for r in rs]
        K = {e: float(np.mean([l[0][e] for l in ls])) for e in EST}
        R = {e: float(np.nanmean([l[1][e] for l in ls])) for e in EST}
        Rsd = {e: float(np.nanstd([l[1][e] for l in ls])) for e in EST}
        chi = float(np.mean([l[2] for l in ls])); rho = float(np.mean([l[3] for l in ls]))
        nabs = sum(bool(r["absorbed_at"]) for r in rs)
        r = {"alpha": alpha, "seed": len(rs), "absorbed_at": f"{nabs}/{len(rs)}"}
        print(f"{r['alpha']:6.3f} {r['seed']:4d} {r['absorbed_at']:>4} {rho:6.3f} {chi:8.5f}  "
              f"{K['lz77']:7.4f} {K['ctx12']:7.4f} {K['ctx12'] / K['lz77']:6.3f}  "
              + " ".join(f"{R[e]:7.3f}" for e in SHOW))
        summary["late"][rule].append({"alpha": alpha, "n_runs": len(rs), "absorbed": r["absorbed_at"],
                                      "rho": rho, "chi": chi, "K": K, "R": R, "R_sd": Rsd})

print("\n=== Dynamical: st9 / exact chi*h2(alpha); frames with >= 500 unstable cells, alpha < 1 ===")
print(f"{'rule':12s} {'n':>4} {'st9/ex med':>10} {'min':>6} {'max':>7} {'(st9-regret)/ex med':>20} {'min':>6} {'max':>6}"
      f" {'st9c4/st9':>9}")
allratio = []
for rule in ORDER:
    fr = [(r["alpha"], f) for r in by[rule] for f in r["frames"]
          if "st9" in f and r["alpha"] < 1 and f["chi"] * 65536 >= 500]
    if not fr:
        print(f"{rule:12s}    0  (no active frames with a successor)")
        continue
    q = np.array([f["st9"] / f["st_exact"] for _, f in fr])
    q2 = np.array([(f["st9"] - f["st9_regret"]) / f["st_exact"] for _, f in fr])
    c4 = np.array([f["st9c4"] / f["st9"] for _, f in fr])
    ex = np.array([(f["st9"] - f["st_exact"]) / f["st9_regret"] for _, f in fr])
    print(f"   {rule}: excess bits / KT-regret bound: median {np.median(ex):.3f} [{ex.min():.3f}, {ex.max():.3f}];"
          f" frames below exact: {(q < 1).sum()}")
    allratio += list(zip([rule] * len(fr), [f["chi"] for _, f in fr], q, q2))
    print(f"{rule:12s} {len(q):4d} {np.median(q):10.3f} {q.min():6.3f} {q.max():7.2f} {np.median(q2):20.3f}"
          f" {q2.min():6.3f} {q2.max():6.3f} {np.median(c4):9.3f}")
    summary["dynamic"][rule] = {"n": len(q), "ratio_median": float(np.median(q)), "ratio_min": float(q.min()),
                                "ratio_max": float(q.max()), "corrected_median": float(np.median(q2)),
                                "corrected_min": float(q2.min()), "corrected_max": float(q2.max()),
                                "c4_over_st9_median": float(np.median(c4)),
                                "excess_over_regret_median": float(np.median(ex)),
                                "excess_over_regret_range": [float(ex.min()), float(ex.max())],
                                "n_below_exact": int((q < 1).sum())}
# well-sampled frames only: enough active cells that learning cost is small
big = [(q, q2) for _, chi, q, q2 in allratio if chi > 0.05]
if big:
    b = np.array(big)
    print(f"frames with chi > 0.05: n={len(b)}, st9/exact median {np.median(b[:, 0]):.3f} "
          f"[{b[:, 0].min():.3f}, {b[:, 0].max():.3f}]; corrected median {np.median(b[:, 1]):.3f} "
          f"[{b[:, 1].min():.3f}, {b[:, 1].max():.3f}]")
    summary["dynamic"]["chi>0.05"] = {"n": len(b), "ratio_median": float(np.median(b[:, 0])),
                                      "ratio_range": [float(b[:, 0].min()), float(b[:, 0].max())],
                                      "corrected_median": float(np.median(b[:, 1])),
                                      "corrected_range": [float(b[:, 1].min()), float(b[:, 1].max())]}


def slope(t, y, tmin, tmax):
    t, y = np.asarray(t, float), np.asarray(y, float)
    m = (t >= tmin) & (t <= tmax) & (y > 0)
    if m.sum() < 3:
        return np.nan
    return float(-np.polyfit(np.log(t[m]), np.log(y[m]), 1)[0])


print("\n=== Decay exponents near the transition (fit over t_eff window; K minus late plateau not subtracted) ===")
DECAY = {"Life": ([0.909, 0.912], (30, 30000)), "HighLife": ([0.96, 0.965], (30, 10000)),
         "2x2": ([0.245], (10, 10000)), "Day & Night": ([0.32, 0.34], (10, 10000))}
for rule, (alphas, (t1, t2)) in DECAY.items():
    for r in by[rule]:
        if r["alpha"] not in alphas:
            continue
        fr = [f for f in r["frames"] if not f.get("final")]
        t = [f["t_eff"] for f in fr]
        row = {"chi": slope(t, [f["chi"] for f in fr], t1, t2), "rho": slope(t, [f["rho"] for f in fr], t1, t2)}
        row.update({e: slope(t, [f["K"][e] for f in fr], t1, t2) for e in EST})
        print(f"{rule:12s} a={r['alpha']:.3f} s={r['seed']} t=[{t1},{t2}]  chi {row['chi']:.3f}  rho {row['rho']:.3f}  "
              + "  ".join(f"{e} {row[e]:.3f}" for e in EST))
        summary["decay"][f"{rule} {r['alpha']} seed{r['seed']}"] = row

json.dump(summary, open("async_rules_compare_summary.json", "w"), indent=1, default=float)

# ---------- figure ----------
cols = {"lz77": "#3b6fb6", "lzma": "#7aa6d8", "ctx4": "#d9822b", "ctx12": "#a33b20"}
fig, axes = plt.subplots(3, 4, figsize=(16, 11))
for ax, rule in zip(axes.ravel()[:7], ORDER):
    L = summary["late"][rule]
    a = [x["alpha"] for x in L]
    for e in SHOW:
        ax.plot(a, [x["R"][e] for x in L], "o-", ms=3, color=cols[e], label=e)
    if rule in ALPHA_C:
        ax.axvline(ALPHA_C[rule], color="0.5", ls=":", lw=1)
    ax.set_title(f"{rule}: R = K/K(shuffled), late time")
    ax.set_xlabel("α")
axes[0, 0].legend(fontsize=8)
# tightness: ctx12/lz77 vs alpha
ax = axes.ravel()[7]
for rule in ORDER:
    L = summary["late"][rule]
    ax.plot([x["alpha"] for x in L], [x["K"]["ctx12"] / x["K"]["lz77"] for x in L], "o-", ms=3, label=rule)
ax.set_title("Tightness: K(ctx12) / K(lz77), late time"); ax.set_xlabel("α"); ax.legend(fontsize=7)
# dynamical check
ax = axes.ravel()[8]
for rule in ORDER:
    pts = [(chi, q, q2) for rr, chi, q, q2 in allratio if rr == rule]
    if pts:
        p = np.array(pts)
        ax.loglog(p[:, 0], p[:, 1], "o", ms=3, label=rule)
ax.axhline(1, color="k", lw=0.8)
ax.set_xlabel("χ (unstable fraction)"); ax.set_ylabel("st9 / χ h2(α)")
ax.set_title("Space-time model vs exact entropy rate"); ax.legend(fontsize=7)
ax = axes.ravel()[9]
for rule in ORDER:
    pts = [(chi, q2) for rr, chi, q, q2 in allratio if rr == rule]
    if pts:
        p = np.array(pts)
        ax.semilogx(p[:, 0], p[:, 1], "o", ms=3, label=rule)
ax.axhline(1, color="k", lw=0.8)
ax.set_xlabel("χ"); ax.set_ylabel("(st9 − KT regret) / exact")
ax.set_title("After subtracting the learning-cost bound")
# decay at Life alpha_c
for ax, (rule, alpha) in zip(axes.ravel()[10:], [("Life", 0.909), ("HighLife", 0.96)]):
    r = next(x for x in by[rule] if x["alpha"] == alpha and x["seed"] == 0)
    frs = [f for f in r["frames"] if not f.get("final")]
    t = np.array([f["t_eff"] for f in frs])
    for name, y, c in [("χ", [f["chi"] for f in frs], "k"), ("ρ", [f["rho"] for f in frs], "0.6")] + \
            [(e, [f["K"][e] for f in frs], cols[e]) for e in SHOW]:
        y = np.array(y, float)
        ax.loglog(t, y / y[0], "-", color=c, label=name)
    ax.set_title(f"{rule}, α = {alpha}: decay (normalised)"); ax.set_xlabel("updates per cell")
    ax.legend(fontsize=7)
fig.tight_layout()
fig.savefig("fig_async_compressors.png", dpi=110)
print("saved fig_async_compressors.png")
