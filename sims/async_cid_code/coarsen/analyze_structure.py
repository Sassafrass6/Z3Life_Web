"""Growth exponents from wall density, structure factor and pair correlation,
compared with the calibrated-CID values; scaling collapse and shape checks.

Length scales per snapshot:
  l_w = 1 / (wall density - thermal background)
  l_S = 1 / <k>, first moment of S(k) - S_bg(k) over 0 < k <= pi/2
  l_C = r where the radially averaged C(r) first drops below 1/2
Fits on L = 1024 for t >= t_min while l_w <= L/10 (the window validated
earlier); the +- is the standard deviation over the 1024 run and the two
L = 512 runs (each in its own window, l_w <= 51).
Shape checks on the scaled S(k): small-k slope (k*l in [0.15, 0.6]) and
large-k slope (k*l in [3, 10], k <= 1).
"""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

d = np.load("structure_results.npz")
MODELS = ["glauber", "anneal", "kawasaki", "voter"]
LABEL = {"glauber": "Glauber Ising", "anneal": "Anneal CA", "kawasaki": "Kawasaki Ising", "voter": "Voter"}
THEORY = {"glauber": "1/2", "anneal": "1/2", "kawasaki": "1/3 (late)", "voter": "0 (log)"}
T_MIN = {"glauber": 10, "kawasaki": 50, "voter": 10, "anneal": 10}
ISING = ("glauber", "kawasaki")


def run(model, L, seed):
    p = f"{model}_{L}_{seed}_"
    if p + "t" not in d.files:
        return None
    t = d[p + "t"].astype(float)
    w = d[p + "walls"].copy()
    Sk = d[p + "Sk"].copy()
    if model in ISING:
        w = w - float(d[f"bg_{L}_walls"])
        Sk = np.clip(Sk - d[f"bg_{L}_Sk"][None, :], 0, None)
    Cr = d[p + "Cr"]
    k = 2 * np.pi * np.arange(Sk.shape[1]) / L
    sel = (k > 0) & (k <= np.pi / 2)
    l_S = 1 / ((Sk[:, sel] * k[sel]).sum(1) / Sk[:, sel].sum(1))
    l_C = []
    for c in Cr:
        j = np.where(c < 0.5)[0][0]
        l_C.append(j - 1 + (c[j - 1] - 0.5) / (c[j - 1] - c[j]))
    return {"t": t, "l_w": 1 / w, "l_S": l_S, "l_C": np.array(l_C), "Sk": Sk, "Cr": Cr, "k": k, "L": L}


def fit_n(R, key, Lsize, model):
    win = (R["t"] >= T_MIN[model]) & (R["l_w"] <= Lsize / 10)
    t, y = R["t"][win], R[key][win]
    n_full = np.polyfit(np.log(t), np.log(y), 1)[0]
    late = t >= np.sqrt(t.min() * t.max())
    n_late = np.polyfit(np.log(t[late]), np.log(y[late]), 1)[0] if late.sum() >= 3 else np.nan
    return n_full, n_late, (t.min(), t.max())


cid = json.load(open("growth_exponents.json"))
res, shapes = {}, {}
for m in MODELS:
    big = run(m, 1024, 0)
    smalls = [r for r in (run(m, 512, 0), run(m, 512, 1)) if r is not None]
    res[m] = {}
    for key in ("l_w", "l_S", "l_C"):
        nf, nl, win = fit_n(big, key, 1024, m)
        scat = np.std([nf] + [fit_n(r, key, 512, m)[0] for r in smalls], ddof=1)
        res[m][key] = (nf, nl, scat)
    res[m]["window"] = win
    res[m]["cid_cal"] = (cid[m]["cid_calibrated"]["full"], cid[m]["cid_calibrated"]["late"],
                         cid[m]["cid_calibrated"]["scatter"])
    # shape checks on scaled S(k), pooled over the late half of the window
    win_mask = (big["t"] >= T_MIN[m]) & (big["l_w"] <= 102)
    tw = big["t"][win_mask]
    use = np.where(win_mask & (big["t"] >= np.sqrt(tw.min() * tw.max())))[0]
    xs, ys = [], []
    for i in use:
        l = big["l_S"][i]
        x = big["k"][1:] * l
        y = big["Sk"][i, 1:] / l ** 2
        ok = (big["k"][1:] <= 1.0) & (y > 0)
        xs.append(x[ok]); ys.append(y[ok])
    xs, ys = np.concatenate(xs), np.concatenate(ys)
    lo = (xs >= 0.15) & (xs <= 0.6)
    hi = (xs >= 3) & (xs <= 10)
    shapes[m] = {"small_k_slope": float(np.polyfit(np.log(xs[lo]), np.log(ys[lo]), 1)[0]) if lo.sum() > 5 else None,
                 "large_k_slope": float(np.polyfit(np.log(xs[hi]), np.log(ys[hi]), 1)[0]) if hi.sum() > 5 else None}

# ------------------------------------------------------------------ table
fmt = lambda v: f"{v[0]:.3f} ± {v[2]:.3f} ({v[1]:.3f})"  # noqa: E731
print(f"{'model':9s} {'window':>10s} | {'walls':>22s} | {'S(k) 1st moment':>22s} | {'C(r) = 1/2':>22s} | "
      f"{'calibrated CID':>22s} | theory")
for m in MODELS:
    r = res[m]
    print(f"{m:9s} {r['window'][0]:4.0f}–{r['window'][1]:<5.0f} | {fmt(r['l_w']):>22s} | {fmt(r['l_S']):>22s} | "
          f"{fmt(r['l_C']):>22s} | {fmt(r['cid_cal']):>22s} | {THEORY[m]}")
print("\nScaled S(k) shape (L = 1024, late window):")
for m in MODELS:
    print(f"  {m:9s} small-k slope {shapes[m]['small_k_slope']}  large-k slope {shapes[m]['large_k_slope']}")

# ----------------------------------------------------------------- figure
fig, ax = plt.subplots(3, 4, figsize=(21, 14))
cm = plt.get_cmap("viridis")
for j, m in enumerate(MODELS):
    R = run(m, 1024, 0)
    win = (R["t"] >= T_MIN[m]) & (R["l_w"] <= 102)
    a = ax[0, j]
    for key, mk, lab in [("l_w", "o", "1 / wall density"), ("l_S", "s", "1 / ⟨k⟩ of S(k)"),
                         ("l_C", "^", "C(r) = 1/2")]:
        y = R[key] / R[key][win][0]
        a.loglog(R["t"], y, mk + "-", ms=4, label=f"{lab}: n = {res[m][key][0]:.2f}")
    a.axvspan(R["t"][win].min(), R["t"][win].max(), color="0.93", zorder=0)
    a.set(xlabel="t", ylabel="ℓ(t) / ℓ(start of window)", title=f"{LABEL[m]}: domain size three ways")
    a.legend(fontsize=8)
    idx = np.where(win)[0]
    pick = idx[np.linspace(0, len(idx) - 1, 6).astype(int)]
    for c_i, i in enumerate(pick):
        l = R["l_S"][i]
        x, y = R["k"][1:] * l, R["Sk"][i, 1:] / l ** 2
        ok = (R["k"][1:] <= np.pi) & (y > 0)
        ax[1, j].loglog(x[ok], y[ok], "-", color=cm(c_i / 5), lw=1.2, label=f"t = {R['t'][i]:.0f}")
        r = np.arange(len(R["Cr"][i]))
        lc = R["l_C"][i]
        ax[2, j].plot(r / lc, R["Cr"][i], "-", color=cm(c_i / 5), lw=1.2, label=f"t = {R['t'][i]:.0f}")
    xx = np.array([0.1, 0.8], float)
    ax[1, j].loglog(xx, 0.5 * (xx / 0.8) ** 4 * 0.05, "k--", lw=0.8)
    ax[1, j].text(0.12, 0.5 * (0.12 / 0.8) ** 4 * 0.05, "k⁴", fontsize=9)
    xx = np.array([3.0, 30.0])
    ax[1, j].loglog(xx, 0.3 * xx ** -3, "k:", lw=0.8)
    ax[1, j].text(20, 0.3 * 20 ** -3 * 1.5, "k⁻³ (Porod)", fontsize=9)
    s_ = shapes[m]
    tail = f"{s_['large_k_slope']:.1f}" if s_["large_k_slope"] is not None else "n/a (ℓ too small)"
    ax[1, j].set(xlabel="k ℓ", ylabel="S(k, t) / ℓ²",
                 title=f"S(k) collapse: small-k slope {s_['small_k_slope']:+.1f}, tail {tail}")
    ax[1, j].legend(fontsize=7)
    ax[2, j].set(xlabel="r / ℓ_C", ylabel="C(r, t)", xlim=(0, 4), title="C(r) collapse")
    ax[2, j].axhline(0, color="k", lw=0.6)
fig.suptitle("Growth exponents and scaling forms without CID (L = 1024; shaded = size-safe window)", fontsize=14)
fig.tight_layout()
fig.savefig("fig_structure.png", dpi=115)


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else float(x)
    return x


json.dump(clean({"exponents": res, "shapes": shapes}), open("structure_summary.json", "w"), indent=1)
print("saved fig_structure.png, structure_summary.json")
