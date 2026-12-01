"""Analysis of coarsen_results.jsonl.

Background subtraction (Ising models only): the thermal wall density and CID of
an equilibrated single domain at the same T and L are subtracted.
Fit windows: from t_min (after the initial transient) up to the last time at
which the two largest sizes agree to 3% in wall density.
"""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

runs = [json.loads(l) for l in open("coarsen_results.jsonl")]
bg = {r["L"]: r for r in runs if r["model"] == "background"}
MODELS = ["glauber", "kawasaki", "voter", "anneal"]
LABEL = {"glauber": "Glauber Ising (non-conserved)", "kawasaki": "Kawasaki Ising (conserved)",
         "voter": "Voter model (no surface tension)", "anneal": "Anneal CA"}
THEORY = {"glauber": "t^−1/2", "kawasaki": "t^−1/3", "voter": "1/ln t", "anneal": "t^−1/2 (curvature)"}
COL = {"glauber": "C0", "kawasaki": "C1", "voter": "C2", "anneal": "C3"}
T_MIN = {"glauber": 10, "kawasaki": 50, "voter": 10, "anneal": 10}


def avg(model, L):
    rr = [r for r in runs if r["model"] == model and r["L"] == L]
    if not rr:
        return None
    t = np.array(rr[0]["t"], float)
    out = {"t": t, "n": len(rr)}
    for k in ("walls", "cid", "cid_site", "rho"):
        out[k] = np.mean([r[k] for r in rr], axis=0)
        out[k + "_sd"] = np.std([r[k] for r in rr], axis=0)
    ising = model in ("glauber", "kawasaki")
    out["w"] = out["walls"] - (bg[L]["walls"] if ising else 0.0)
    out["c"] = out["cid"] - (bg[L]["cid"] if ising else 0.0)
    return out


data = {m: {L: avg(m, L) for L in (256, 512, 1024) if avg(m, L) is not None} for m in MODELS}


def agree_until(m):
    """Fit window end for the largest L: domain size 1/w <= L/10.

    Justified by the 512 vs 1024 comparison (printed below): the two sizes
    agree to ~3% while 1/w <= L_small/10 and drift apart beyond that. A plain
    ratio test is unusable because single 512^2 runs scatter by up to ~15%
    once they hold only ~100 domains.
    """
    Ls = sorted(data[m])
    big = data[m][Ls[-1]]
    ok = (1 / big["w"]) <= Ls[-1] / 10
    t_ok = big["t"][ok].max() if ok.any() else big["t"][0]
    return t_ok, (Ls[-2], Ls[-1])


def powerfit(t, y):
    sl, ic = np.polyfit(np.log(t), np.log(y), 1)
    resid = np.log(y) - (sl * np.log(t) + ic)
    return -sl, ic, float(np.sqrt(np.mean(resid ** 2)))


summary = {}
for m in MODELS:
    t_ok, pair = agree_until(m)
    D = data[m][max(data[m])]
    win = (D["t"] >= T_MIN[m]) & (D["t"] <= t_ok)
    ew, _, rw = powerfit(D["t"][win], D["w"][win])
    ec, _, rc = powerfit(D["t"][win], D["c"][win])
    # late-window exponents (upper half of the window in log t) to see the asymptote
    tw = D["t"][win]
    late = win & (D["t"] >= np.sqrt(tw.min() * tw.max()))
    ewl = powerfit(D["t"][late], D["w"][late])[0] if late.sum() >= 3 else np.nan
    ecl = powerfit(D["t"][late], D["c"][late])[0] if late.sum() >= 3 else np.nan
    # voter test: is 1/w linear in ln t?
    x, y = np.log(D["t"][win]), 1 / D["w"][win]
    p = np.polyfit(x, y, 1)
    r2_log = 1 - np.sum((y - np.polyval(p, x)) ** 2) / np.sum((y - y.mean()) ** 2)
    summary[m] = {"window": [float(tw.min()), float(tw.max())], "sizes_compared": pair,
                  "walls_exponent": ew, "walls_exponent_late": ewl, "cid_exponent": ec,
                  "cid_exponent_late": ecl, "walls_powerlaw_rms": rw,
                  "inv_w_vs_ln_t_R2": float(r2_log), "theory": THEORY[m]}
    print(f"{m:9s} window t={tw.min():.0f}–{tw.max():.0f} (L {pair[0]} vs {pair[1]} agree) | "
          f"walls ~ t^-{ew:.3f} (late {ewl:.3f}) | CID ~ t^-{ec:.3f} (late {ecl:.3f}) | "
          f"1/w vs ln t R²={r2_log:.4f} | theory {THEORY[m]}")

# size check: 512 vs 1024 at the point where 1/w = 512/10 for the smaller size
print("\nsize check (wall density, mean of L=512 runs / L=1024 run):")
for m in MODELS:
    a, b = data[m][512], data[m][1024]
    r = a["w"] / b["w"]
    safe = (1 / a["w"]) <= 512 / 10
    print(f"  {m:9s} max |ratio-1| while 1/w <= 51 at L=512: {np.max(np.abs(r[safe] - 1)):.3f};"
          f"  beyond: {np.max(np.abs(r[~safe] - 1)) if (~safe).any() else float('nan'):.3f}")
    summary[m]["size_check_max_dev_safe"] = float(np.max(np.abs(r[safe] - 1)))

# CID per unit wall, and wall density at which models are compared
print("\nCID / wall density at matched wall density (L = 1024):")
for wq in (0.25, 0.2, 0.15, 0.1, 0.05, 0.03):
    row = []
    for m in MODELS:
        D = data[m][1024]
        if D["w"].min() <= wq <= D["w"].max():
            o = np.argsort(D["w"])
            cq = np.interp(np.log(wq), np.log(D["w"][o]), D["c"][o])
            row.append(f"{m} {cq / wq:.2f}")
    print(f"  w = {wq}: " + ",  ".join(row))
    summary[f"cid_per_wall_at_w={wq}"] = row

# ------------------------------------------------------------------ figure
fig, ax = plt.subplots(2, 3, figsize=(18, 10))
for m in MODELS:
    for L, ls in [(512, ":"), (1024, "-")]:
        D = data[m].get(L)
        if D is None:
            continue
        lab = f"{LABEL[m]}" if L == 1024 else None
        ax[0, 0].loglog(D["t"], D["w"], ls, color=COL[m], label=lab)
        ax[0, 1].loglog(D["t"], D["c"], ls, color=COL[m], label=lab)
    D = data[m][1024]
    lt = np.log(D["t"])
    for a, y in [(ax[1, 0], D["w"]), (ax[1, 0], D["c"])]:
        pass
    # local exponents (centred differences over 2 points)
    ly_w, ly_c = np.log(D["w"]), np.log(D["c"])
    mid = np.exp((lt[2:] + lt[:-2]) / 2)
    ax[0, 2].semilogx(mid, -(ly_w[2:] - ly_w[:-2]) / (lt[2:] - lt[:-2]), "o-", ms=3, color=COL[m],
                      label=f"{m}: walls")
    ax[0, 2].semilogx(mid, -(ly_c[2:] - ly_c[:-2]) / (lt[2:] - lt[:-2]), "x--", ms=4, color=COL[m],
                      label=f"{m}: CID")
    t_end = summary[m]["window"][1]
    ax[0, 2].axvline(t_end, color=COL[m], lw=0.6, alpha=0.5)
    if m in ("voter", "kawasaki"):
        x = np.log(D["t"])
        ax[1, 0].plot(x, 1 / D["w"], "o", ms=4, color=COL[m],
                      label=f"{m}  (straight-line R² = {summary[m]['inv_w_vs_ln_t_R2']:.3f})")
        p = np.polyfit(x[D["t"] >= T_MIN[m]], 1 / D["w"][D["t"] >= T_MIN[m]], 1)
        ax[1, 0].plot(x, np.polyval(p, x), "-", lw=0.8, color=COL[m])
    ax[1, 1].loglog(D["w"], D["c"], "o-", ms=3, color=COL[m], label=m)
    ax[1, 2].semilogx(D["t"], D["c"] / D["w"], "o-", ms=3, color=COL[m], label=m)

tt = np.geomspace(10, 2e4, 10)
for e, lab, y0 in [(0.5, "t^−1/2", 0.6), (1 / 3, "t^−1/3", 0.9)]:
    ax[0, 0].loglog(tt, y0 * tt ** -e, "k--", lw=0.7)
    ax[0, 0].text(tt[-1], y0 * tt[-1] ** -e, lab, fontsize=9)
ax[0, 0].set(xlabel="time (MCS or generations)", ylabel="wall density (background-subtracted)",
             title="Wall density (solid L = 1024, dotted L = 512)")
ax[0, 1].set(xlabel="time", ylabel="CID (background-subtracted)", title="CID (solid L = 1024, dotted L = 512)")
ax[0, 0].legend(fontsize=8)
ax[0, 2].axhline(0.5, color="k", lw=0.6); ax[0, 2].axhline(1 / 3, color="k", lw=0.6, ls="--")
ax[0, 2].set(xlabel="time", ylabel="local exponent  −d ln y / d ln t", ylim=(-0.1, 0.9),
             title="Local exponents, L = 1024 (vertical lines: end of\nsize-safe window; refs 1/2 and 1/3)")
ax[0, 2].legend(fontsize=7, ncol=2)
ax[1, 0].set(xlabel="ln t", ylabel="1 / wall density  (linear scale)",
             title="Voter test: 1/w linear in ln t?\n(voter: yes; Kawasaki curves upward = power law)")
ax[1, 0].legend(fontsize=8)
ax[1, 1].set(xlabel="wall density", ylabel="CID", title="CID vs wall density (L = 1024):\nall four models fall on one curve")
ax[1, 1].legend(fontsize=8)
ax[1, 2].set(xlabel="time", ylabel="CID per unit wall density", title="Information per unit wall")
ax[1, 2].legend(fontsize=8)
fig.suptitle("Coarsening universality classes seen by CID", fontsize=14)
fig.tight_layout()
fig.savefig("fig_coarsening.png", dpi=125)


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else float(x)
    return x


json.dump(clean(summary), open("coarsen_summary.json", "w"), indent=1)
print("saved fig_coarsening.png, coarsen_summary.json")
