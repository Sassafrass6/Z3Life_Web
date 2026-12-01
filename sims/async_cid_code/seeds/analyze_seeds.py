"""Critical point and exponents of asynchronous Seeds, and how CID tracks them.

2+1-dimensional directed percolation (reference):
  beta = 0.583, nu_par = 1.295, nu_perp = 0.733, delta = delta' = 0.451,
  theta = 0.230, z = 1.766 (2/z = 1.133)
"""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

import run_seeds as R

DP = dict(beta=0.583, nu_par=1.295, nu_perp=0.733, delta=0.451, theta=0.230, two_over_z=1.133)
summary = {"DP": DP}
dec = [json.loads(l) for l in open("decay.jsonl")]
spr = [json.loads(l) for l in open("spread.jsonl")]
flu = [json.loads(l) for l in open("fluct.jsonl")]
tb = np.sqrt(R.EDGES[1:] * R.EDGES[:-1]).astype(float)


def local_slope(t, y, w=3):
    """-d ln y / d ln t over a window of w bins on each side."""
    lt, ly = np.log(t), np.log(np.maximum(y, 1e-12))
    out = np.full(len(t), np.nan)
    for i in range(w, len(t) - w):
        out[i] = -np.polyfit(lt[i - w:i + w + 1], ly[i - w:i + w + 1], 1)[0]
    return out


# ------------------------------------------------------------ 1. critical decay
alphas_d = sorted({r["alpha"] for r in dec if r["alpha"] <= 0.400})
decay = {}
for a in alphas_d:
    rr = [r for r in dec if r["alpha"] == a]
    rho_a = np.mean([r["rho_a"] for r in rr], axis=0)
    eff = local_slope(tb, rho_a)
    late = (tb >= 300) & (tb <= 3000) & np.isfinite(eff)
    trend = np.polyfit(np.log(tb[late]), eff[late], 1)[0]  # d(delta_eff)/d ln t
    decay[a] = {"rho_a": rho_a, "eff": eff, "eff_late": float(np.nanmean(eff[late])), "trend": float(trend),
                "n": len(rr), "absorbed": sum(r["absorbed_at"] is not None for r in rr)}
A = np.array(alphas_d)
tr = np.array([decay[a]["trend"] for a in A])
j = np.where(np.diff(np.sign(tr)) != 0)[0]
if len(j):
    j = j[0]
    ac_decay = float(A[j] + (0 - tr[j]) * (A[j + 1] - A[j]) / (tr[j + 1] - tr[j]))
    delta_decay = float(np.interp(ac_decay, A[j:j + 2], [decay[A[j]]["eff_late"], decay[A[j + 1]]["eff_late"]]))
else:
    ac_decay, delta_decay = np.nan, np.nan
summary["decay"] = {"alpha_c": ac_decay, "delta": delta_decay,
                    "per_alpha": {str(a): {"delta_eff_late": decay[a]["eff_late"], "trend": decay[a]["trend"],
                                           "absorbed": decay[a]["absorbed"], "n": decay[a]["n"]} for a in A}}
print(f"[decay] α_c = {ac_decay:.5f}, δ = {delta_decay:.3f}   (DP δ = {DP['delta']})")
for a in A:
    print(f"   α={a:.4f}: late δ_eff = {decay[a]['eff_late']:.3f}, trend d δ_eff/d ln t = {decay[a]['trend']:+.4f}, "
          f"absorbed {decay[a]['absorbed']}/{decay[a]['n']}")

# ------------------------------------------------------------ 2. spreading
alphas_s = sorted({r["alpha"] for r in spr})
spread = {}
for a in alphas_s:
    rr = [r for r in spr if r["alpha"] == a]
    n = sum(r["runs"] for r in rr)
    surv = np.sum([r["surv"] for r in rr], axis=0) / n
    N = np.sum([r["N_sum"] for r in rr], axis=0) / n
    R2 = np.sum([r["R2_weighted_sum"] for r in rr], axis=0) / np.maximum(np.sum([r["N_for_R2"] for r in rr], axis=0), 1)
    t = np.arange(len(surv)).astype(float)
    tl = np.unique(np.round(np.geomspace(3, len(surv) - 1, 40)).astype(int))
    P, Nn, RR = surv[tl], N[tl], R2[tl]
    spread[a] = {"t": tl.astype(float), "P": P, "N": Nn, "R2": RR, "runs": n,
                 "dprime_eff": local_slope(tl.astype(float), P), "theta_eff": -local_slope(tl.astype(float), Nn),
                 "twoz_eff": -local_slope(tl.astype(float), RR)}
    late = tl >= 300
    for k in ("dprime_eff", "theta_eff", "twoz_eff"):
        e = spread[a][k]; m = late & np.isfinite(e)
        spread[a][k + "_late"] = float(np.nanmean(e[m]))
        spread[a][k + "_trend"] = float(np.polyfit(np.log(tl[m]), e[m], 1)[0])
As = np.array(alphas_s)
tr = np.array([spread[a]["theta_eff_trend"] for a in As])  # N(t): curves up above alpha_c
j = np.where(np.diff(np.sign(tr)) != 0)[0]
if len(j):
    j = j[0]
    ac_spread = float(As[j] + (0 - tr[j]) * (As[j + 1] - As[j]) / (tr[j + 1] - tr[j]))
    ex = {k: float(np.interp(ac_spread, As[j:j + 2], [spread[As[j]][k + "_late"], spread[As[j + 1]][k + "_late"]]))
          for k in ("dprime_eff", "theta_eff", "twoz_eff")}
else:
    ac_spread, ex = np.nan, {}
summary["spreading"] = {"alpha_c": ac_spread, **ex, "runs_per_alpha": spread[As[0]]["runs"],
                        "per_alpha": {str(a): {k: spread[a][k] for k in spread[a] if k.endswith(("_late", "_trend"))}
                                      for a in As}}
print(f"\n[spreading] α_c = {ac_spread:.5f}: δ' = {ex.get('dprime_eff', np.nan):.3f} (DP 0.451), "
      f"θ = {ex.get('theta_eff', np.nan):.3f} (DP 0.230), 2/z = {ex.get('twoz_eff', np.nan):.3f} (DP 1.133)")
for a in As:
    s = spread[a]
    print(f"   α={a:.3f}: survival(3000) = {s['P'][-1]:.4f}; late δ' {s['dprime_eff_late']:.3f} ({s['dprime_eff_trend']:+.3f}), "
          f"θ {s['theta_eff_late']:.3f} ({s['theta_eff_trend']:+.3f}), 2/z {s['twoz_eff_late']:.3f}")

AC = float(np.nanmean([ac_decay, ac_spread]))
AC_ERR = abs(ac_decay - ac_spread) / 2 if np.isfinite(ac_decay) and np.isfinite(ac_spread) else 0.001
AC_ERR = max(AC_ERR, 0.0005)
summary["alpha_c"] = {"value": AC, "half_difference_of_methods": AC_ERR}
print(f"\n[α_c] combined {AC:.5f} ± {AC_ERR:.5f} (half the difference between decay and spreading estimates)")

# ------------------------------------------------------------ 3. steady state -> beta
steady = {}
for a in sorted({r["alpha"] for r in dec}):
    rr = [r for r in dec if r["alpha"] == a and r["absorbed_at"] is None]
    if a <= AC + 1e-9 or not rr:
        continue
    rho_a = np.mean([r["rho_a"] for r in rr], axis=0)
    last = rho_a[-6:]
    # steady only if the last decade is flat (|local slope| < 0.05)
    flat = abs(np.polyfit(np.log(tb[-6:]), np.log(last), 1)[0]) < 0.05
    cr = [r["cid"] for r in rr if r["cid"]["t"]]
    Rr = np.mean([c["cid"][-1] / c["cid_site"][-1] for c in cr]) if cr else np.nan
    steady[a] = {"rho_a": float(last.mean()), "flat": bool(flat), "R": float(Rr)}
pts = [(a - AC, v["rho_a"]) for a, v in steady.items() if v["flat"] and a - AC <= 0.06]
betas = {}
for shift in (-AC_ERR, 0.0, AC_ERR):
    acx = AC + shift
    pp = [(a - acx, v["rho_a"]) for a, v in steady.items() if v["flat"] and 0 < a - acx <= 0.06]
    betas[f"{shift:+.5f}"] = float(np.polyfit(np.log([p[0] for p in pp]), np.log([p[1] for p in pp]), 1)[0]) if len(pp) >= 3 else np.nan
summary["steady"] = {"beta": betas, "points": {str(a): v for a, v in steady.items()}}
print(f"\n[steady state] β (α_c −err/0/+err) = " + ", ".join(f"{v:.3f}" for v in betas.values()) + f"   (DP {DP['beta']})")
for a, v in steady.items():
    print(f"   α={a}: ρ_a = {v['rho_a']:.4f} flat={v['flat']} CID/CID_shuf = {v['R']:.3f}")


# ------------------------------------------------------------ 4. fluctuations -> nu_par
def acf(x):
    x = np.asarray(x, float); x = x - x.mean(); n = len(x)
    f = np.fft.rfft(x, 2 * n); c = np.fft.irfft(f * np.conj(f))[:n] / np.arange(n, 0, -1)
    return c / c[0]


def tau_acf(c, dt):
    below = np.where(c[1:] < 0.1 * c[1])[0]
    kmax = max(6, (below[0] + 1) if len(below) else 50)
    kk = np.arange(1, min(kmax, len(c)))
    p, _ = curve_fit(lambda t, A_, tau: A_ * np.exp(-t / tau), kk * dt, c[kk], p0=[c[1], dt * 5],
                     bounds=([0, 1e-3], [2, 1e9]), maxfev=20000)
    return p[1]


fl = {}
for r in flu:
    if r["died"]:
        continue
    a = r["alpha"]
    ra = np.array(r["rho_a"])
    fl[a] = {"tau_rho_a": tau_acf(acf(ra), a), "tau_cid": tau_acf(acf(r["cid"]), r["dt_steps"] * a)}
if fl:
    af = np.array(sorted(fl))
    af = af[af > AC + AC_ERR]
    nus = {}
    for q in ("tau_rho_a", "tau_cid"):
        y = np.array([fl[a][q] for a in af])
        nus[q] = {f"{s:+.5f}": float(-np.polyfit(np.log(af - (AC + s)), np.log(y), 1)[0]) for s in (-AC_ERR, 0.0, AC_ERR)}
        print(f"[fluctuations] ν∥ from {q} (α_c −err/0/+err): " + ", ".join(f"{v:.3f}" for v in nus[q].values()))
    summary["fluctuations"] = {"nu_par": nus, "tau": {str(a): fl[a] for a in af},
                               "tau_ratio_cid_over_rho_a": {str(a): fl[a]["tau_cid"] / fl[a]["tau_rho_a"] for a in af}}
    print("   τ(CID)/τ(ρ_a): " + ", ".join(f"{a}: {fl[a]['tau_cid'] / fl[a]['tau_rho_a']:.2f}" for a in af))

# ------------------------------------------------------------ 5. CID near alpha_c
a_star = min(alphas_d, key=lambda a: abs(a - AC))
cr = [r["cid"] for r in dec if r["alpha"] == a_star and r["cid"]["t"]]
tc = np.array(cr[0]["t"], float)
cm_ = np.mean([c["cid"] for c in cr], axis=0); cs_ = np.mean([c["cid_site"] for c in cr], axis=0)
rh_ = np.mean([c["rho"] for c in cr], axis=0)
m = tc >= 100
cid_exp = float(-np.polyfit(np.log(tc[m]), np.log(cm_[m]), 1)[0])
rho_exp = float(-np.polyfit(np.log(tc[m]), np.log(rh_[m]), 1)[0])
ratio_exp = float(-np.polyfit(np.log(tc[m]), np.log(cm_[m] / cs_[m]), 1)[0])
summary["cid_at_alpha_c"] = {"alpha": a_star, "cid_decay": cid_exp, "density_decay": rho_exp, "ratio_decay": ratio_exp}
print(f"\n[CID at α={a_star}] density ~ t^-{rho_exp:.3f}, CID ~ t^-{cid_exp:.3f}, CID/CID_shuf ~ t^-{ratio_exp:.3f}")

# scaling relation
nu_rho = list(summary.get("fluctuations", {}).get("nu_par", {}).get("tau_rho_a", {}).values() or [np.nan, np.nan])[1]
b0 = list(betas.values())[1]
summary["scaling_check"] = {"beta": b0, "delta_times_nu_par": delta_decay * nu_rho}
print(f"[scaling] β = {b0:.3f} vs δ·ν∥ = {delta_decay:.3f} × {nu_rho:.3f} = {delta_decay * nu_rho:.3f}")

# ------------------------------------------------------------------- figure
fig, ax = plt.subplots(2, 3, figsize=(19, 10.5))
cmap = plt.get_cmap("coolwarm")
for i, a in enumerate(A):
    c = cmap(i / (len(A) - 1))
    ax[0, 0].semilogx(tb, decay[a]["eff"], "-", color=c, lw=1.3, label=f"{a}")
ax[0, 0].axhline(DP["delta"], color="k", ls="--", lw=1, label="DP δ = 0.451")
ax[0, 0].set(xlabel="updates per cell", ylabel="local exponent −d ln ρ_a / d ln t", ylim=(0, 1.2),
             title=f"Decay from a random start (L = 512)\nflat curve ⇒ α_c ≈ {ac_decay:.4f}, δ ≈ {delta_decay:.3f}")
ax[0, 0].legend(fontsize=7, ncol=2)
for i, a in enumerate(As):
    c = cmap(i / (len(As) - 1))
    s = spread[a]
    ax[0, 1].semilogx(s["t"], s["theta_eff"], "-", color=c, lw=1.3, label=f"θ, α={a}")
    ax[0, 1].semilogx(s["t"], s["dprime_eff"], "--", color=c, lw=1.0)
ax[0, 1].axhline(DP["theta"], color="k", ls="-", lw=0.8)
ax[0, 1].axhline(DP["delta"], color="k", ls="--", lw=0.8)
ax[0, 1].set(xlabel="updates per cell", ylabel="local exponents", ylim=(-0.3, 1.0),
             title=f"Spreading from a 4×4 seed ({spread[As[0]]['runs']} runs per α)\n"
                   f"solid: θ (N ~ t^θ), dashed: δ' (P ~ t^−δ'); black: DP; α_c ≈ {ac_spread:.4f}")
ax[0, 1].legend(fontsize=7)
for i, a in enumerate(As):
    s = spread[a]
    ax[0, 2].semilogx(s["t"], s["twoz_eff"], "-", color=cmap(i / (len(As) - 1)), lw=1.3, label=f"{a}")
ax[0, 2].axhline(DP["two_over_z"], color="k", ls="--", lw=1, label="DP 2/z = 1.133")
ax[0, 2].set(xlabel="updates per cell", ylabel="local exponent of R²(t)", ylim=(0.6, 1.6),
             title="Spreading: mean squared radius R² ~ t^(2/z)")
ax[0, 2].legend(fontsize=7)
pa = np.array([a for a in steady if steady[a]["flat"]])
ax[1, 0].loglog(pa - AC, [steady[a]["rho_a"] for a in pa], "o", ms=7, label="steady active fraction")
xx = np.geomspace((pa - AC).min(), (pa - AC).max(), 10)
y0 = steady[pa[0]]["rho_a"]
ax[1, 0].loglog(xx, y0 * (xx / (pa[0] - AC)) ** b0, "k-", lw=1, label=f"fit β = {b0:.2f}")
ax[1, 0].loglog(xx, y0 * (xx / (pa[0] - AC)) ** DP["beta"], "k--", lw=1, label="DP β = 0.583")
ax[1, 0].set(xlabel="α − α_c", ylabel="ρ_a", title="Steady state above α_c (L = 512)")
ax[1, 0].legend(fontsize=8)
if fl:
    ax[1, 1].loglog(af - AC, [fl[a]["tau_rho_a"] for a in af], "o-", label=f"active fraction: ν∥ = {list(nus['tau_rho_a'].values())[1]:.2f}")
    ax[1, 1].loglog(af - AC, [fl[a]["tau_cid"] for a in af], "x--", ms=8, label=f"CID (128² window): ν∥ = {list(nus['tau_cid'].values())[1]:.2f}")
    xx = np.geomspace((af - AC).min(), (af - AC).max(), 10)
    ax[1, 1].loglog(xx, fl[af[0]]["tau_rho_a"] * (xx / (af[0] - AC)) ** -DP["nu_par"], "k:", lw=1, label="DP ν∥ = 1.295")
    ax[1, 1].set(xlabel="α − α_c", ylabel="autocorrelation time (updates per cell)",
                 title="Steady-state fluctuations (L = 256)")
    ax[1, 1].legend(fontsize=8)
a2 = ax[1, 2]
a2.loglog(tc, rh_, "o-", label=f"density ~ t^−{rho_exp:.2f}")
a2.loglog(tc, cm_, "s-", label=f"CID ~ t^−{cid_exp:.2f}")
a2.loglog(tc, cm_ / cs_, "^-", label=f"CID / CID(shuffled) ~ t^−{ratio_exp:.2f}")
a2.set(xlabel="updates per cell", title=f"CID at α = {a_star} (closest to α_c)")
a2.legend(fontsize=8)
fig.suptitle("Asynchronous Seeds (B2/S): critical point and exponents", fontsize=14)
fig.tight_layout()
fig.savefig("fig_seeds.png", dpi=115)


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple, np.ndarray)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, (np.integer,)):
        return int(x)
    return x


json.dump(clean(summary), open("seeds_summary.json", "w"), indent=1)
print("saved fig_seeds.png, seeds_summary.json")
