"""Analysis of the asynchronous-Life sweep: critical point and exponents from
every metric, finite-size checks, structure, and debris decomposition.

Reference (2+1-dimensional directed percolation):
  beta = 0.583, nu_par = 1.295, nu_perp = 0.733, delta = 0.451
"""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

DP = {"beta": 0.583, "nu_par": 1.295, "nu_perp": 0.733, "delta": 0.451}
runs = [json.loads(l) for l in open("async_sweep.jsonl")]
fl = [json.loads(l) for l in open("async_fluct.jsonl")] if __import__("os").path.exists("async_fluct.jsonl") else []
ALPHAS = sorted({r["alpha"] for r in runs})
LS = sorted({r["L"] for r in runs})
summary = {}


def group(alpha, L):
    rr = [r for r in runs if r["alpha"] == alpha and r["L"] == L]
    if not rr:
        return None
    g = {"t": np.array(rr[0]["t"], float), "n": len(rr),
         "absorbed": [r["absorbed_at"] for r in rr]}
    for k in ("rho_a", "rho", "cid", "cid_site"):
        g[k] = np.mean([r[k] for r in rr], axis=0)
        g[k + "_all"] = np.array([r[k] for r in rr])
    g["Sk"] = np.mean([r["Sk"] for r in rr], axis=0)
    g["Cr"] = np.mean([r["Cr"] for r in rr], axis=0)
    g["runs"] = rr
    return g


G = {(a, L): group(a, L) for a in ALPHAS for L in LS}
LATE = 4  # last 4 measurement times (t >= ~1.2e4) = steady state


def lengths(Sk, Cr, L):
    k = 2 * np.pi * np.arange(len(Sk)) / L
    sel = (k > 0) & (k <= np.pi / 2)
    if Sk[sel].sum() <= 0:
        return np.nan, np.nan, np.nan
    lS = 1 / ((Sk[sel] * k[sel]).sum() / Sk[sel].sum())
    j = np.where(Cr < 0.5)[0]
    lC = (j[0] - 1 + (Cr[j[0] - 1] - 0.5) / (Cr[j[0] - 1] - Cr[j[0]])) if len(j) and j[0] > 0 else np.nan
    kp = k[1:][np.argmax(Sk[1:])]
    return lS, lC, kp


ss = {}
for (a, L), g in G.items():
    if g is None:
        continue
    Sk_l = np.mean(g["Sk"][-LATE:], axis=0) if g["Sk"].ndim == 2 else g["Sk"]
    Cr_l = np.mean(g["Cr"][-LATE:], axis=0)
    lS, lC, kp = lengths(Sk_l, Cr_l, L)
    alive = np.mean([x is None for x in g["absorbed"]])
    ss[(a, L)] = {"rho_a": g["rho_a"][-LATE:].mean(), "rho": g["rho"][-LATE:].mean(),
                  "cid": g["cid"][-LATE:].mean(), "R": (g["cid"][-LATE:] / np.maximum(g["cid_site"][-LATE:], 1e-9)).mean(),
                  "lS": lS, "lC": lC, "k_peak": kp, "alive_frac": alive}

# --------------------------------------------- alpha_c, beta from order parameter
def fit_order(L, amax=0.915):
    a = np.array([x for x in ALPHAS if x <= amax and ss[(x, L)]["alive_frac"] == 1.0])
    y = np.array([ss[(x, L)]["rho_a"] for x in a])
    best = None
    for ac in np.arange(a.max() + 0.0005, 0.925, 0.0005):
        m = (ac - a) <= 0.06
        if m.sum() < 4:
            continue
        p = np.polyfit(np.log(ac - a[m]), np.log(y[m]), 1)
        res = np.sum((np.polyval(p, np.log(ac - a[m])) - np.log(y[m])) ** 2)
        if best is None or res < best[0]:
            best = (res, ac, p[0], p[1])
    return best[1], best[2], best[3]


order_fit = {}
for L in LS:
    try:
        ac, beta, lnA = fit_order(L)
        order_fit[L] = {"alpha_c": ac, "beta": beta, "lnA": lnA}
        print(f"[order parameter] L={L}: alpha_c = {ac:.4f}, beta = {beta:.3f}")
    except Exception as e:
        print("order fit failed", L, e)
summary["order_parameter_fit_free_alpha_c"] = order_fit
AC = 0.9115
AC_RANGE = (0.9100, 0.9115, 0.9130)
summary["alpha_c_estimate"] = {"value": AC, "range": [AC_RANGE[0], AC_RANGE[-1]],
                               "basis": "L=512 alive at 0.909, absorbed at 0.912; free order-parameter fits 0.9115 (L=256), 0.9135 (L=512)"}


def beta_fixed(L, ac, lo=0.86):
    pts = [(a, ss[(a, L)]["rho_a"]) for a in ALPHAS if lo <= a < ac and ss[(a, L)]["alive_frac"] == 1.0]
    a = np.array([p[0] for p in pts]); y = np.array([p[1] for p in pts])
    return np.polyfit(np.log(ac - a), np.log(y), 1)[0]


summary["beta"] = {f"L={L}": {f"{ac:.4f}": beta_fixed(L, ac) for ac in AC_RANGE} for L in LS if L >= 256}
for L in LS:
    if L >= 256:
        print(f"[beta, alpha_c fixed] L={L}: " + ", ".join(f"α_c={ac:.4f} → β={beta_fixed(L, ac):.3f}" for ac in AC_RANGE))

# --------------------------------------------- relaxation times
def model(t, amp, tau, delta, yinf):
    return amp * np.exp(-t / tau) * t ** (-delta) + yinf


def fit_tau(t, y, tmin=5):
    m = t >= tmin
    t, y = t[m], y[m]
    yinf0 = np.mean(y[-3:])
    best = None
    for tau0 in np.geomspace(10, 3 * t[-1], 8):
        for d0 in (0.1, 0.45, 0.8):
            try:
                popt, _ = curve_fit(model, t, y, p0=[(y[0] - yinf0) * tmin ** 0.4, tau0, d0, yinf0],
                                    bounds=([-50, 1, 0, -1], [50, 50 * t[-1], 2, 2]), maxfev=20000)
            except (RuntimeError, ValueError):
                continue
            r = np.sum((model(t, *popt) - y) ** 2)
            if best is None or r < best[0]:
                best = (r, popt)
    return best[1][1] if best else np.nan


TAU_L = [L for L in LS if L >= 256]
taus = {q: {} for q in ("rho_a", "rho", "cid")}
for q in taus:
    for a in ALPHAS:
        ys = [G[(a, L)][q] for L in TAU_L]
        t = G[(a, TAU_L[0])]["t"]
        taus[q][a] = fit_tau(t, np.mean(ys, axis=0))


def fit_tau_divergence(tq):
    """log tau = c_side - nu log|alpha - alpha_c| with common alpha_c and nu."""
    a = np.array([x for x in ALPHAS if 0.85 <= x <= 0.97 and np.isfinite(tq[x])])
    y = np.log(np.array([tq[x] for x in a]))
    best = None
    for ac in np.arange(0.895, 0.93, 0.0005):
        d = np.abs(a - ac)
        if d.min() < 1e-4:
            continue
        side = (a > ac).astype(float)
        X = np.column_stack([-np.log(d), 1 - side, side])
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        res = np.sum((X @ coef - y) ** 2)
        if best is None or res < best[0]:
            best = (res, ac, coef[0])
    return best[1], best[2]


tau_fit = {}
TAU_MAX_OK = 1e5  # fits that ran into the bound are dropped


def nu_side(tq, ac, side):
    a = np.array([x for x in ALPHAS if np.isfinite(tq[x]) and tq[x] < TAU_MAX_OK and
                  ((side == "active" and 0.86 <= x < ac) or (side == "absorbing" and ac < x <= 0.94))])
    if len(a) < 3:
        return np.nan
    return -np.polyfit(np.log(np.abs(a - ac)), np.log([tq[x] for x in a]), 1)[0]


for q in taus:
    tau_fit[q] = {side: {f"{ac:.4f}": nu_side(taus[q], ac, side) for ac in AC_RANGE} for side in ("active", "absorbing")}
    print(f"[relaxation time, {q:6s}] effective ν∥ active side: " +
          ", ".join(f"{v:.2f}" for v in tau_fit[q]["active"].values()) +
          " | absorbing side: " + ", ".join(f"{v:.2f}" for v in tau_fit[q]["absorbing"].values()) +
          f"   (α_c = {', '.join(f'{x:.4f}' for x in AC_RANGE)})")
ratio = [taus["cid"][a] / taus["rho_a"][a] for a in ALPHAS if taus["rho_a"][a] < TAU_MAX_OK]
summary["tau_cid_over_tau_rho_a"] = {"mean": float(np.mean(ratio)), "min": float(np.min(ratio)), "max": float(np.max(ratio))}
print(f"[relaxation time] τ(CID)/τ(ρ_a) over all α: mean {np.mean(ratio):.3f}, range {np.min(ratio):.3f}–{np.max(ratio):.3f}")
summary["relaxation_time_fit"] = tau_fit

# CID extremum
Lb = max(LS)
Rs = np.array([ss[(a, Lb)]["R"] for a in ALPHAS])
cids = np.array([ss[(a, Lb)]["cid"] for a in ALPHAS])
summary["cid_extremum"] = {"R_min_alpha": ALPHAS[int(np.argmin(Rs))], "cid_min_alpha": ALPHAS[int(np.argmin(cids))]}
print(f"[CID] steady-state CID/CID_shuffled minimum at alpha = {ALPHAS[int(np.argmin(Rs))]}; "
      f"raw CID minimum at alpha = {ALPHAS[int(np.argmin(cids))]}")

# critical decay: bracket alpha_c with the two nearest alphas
crit = {}
for a_star in (0.909, 0.912):
    g = G[(a_star, Lb)]
    m = (g["t"] >= 100) & (g["t"] <= 1e4) & (g["rho_a"] > 0)
    crit[a_star] = {"delta_rho_a": -np.polyfit(np.log(g["t"][m]), np.log(g["rho_a"][m]), 1)[0],
                    "decay_cid": -np.polyfit(np.log(g["t"][m]), np.log(g["cid"][m]), 1)[0],
                    "decay_cid_ratio": -np.polyfit(np.log(g["t"][m]), np.log(g["cid"][m] / g["cid_site"][m]), 1)[0]}
    print(f"[critical decay] α = {a_star}: ρ_a ~ t^-{crit[a_star]['delta_rho_a']:.3f}, "
          f"CID ~ t^-{crit[a_star]['decay_cid']:.3f}, CID/CID_shuf ~ t^-{crit[a_star]['decay_cid_ratio']:.3f} (t = 100–1e4)")
summary["critical_decay"] = crit

# --------------------------------------------- steady-state autocorrelation (part B)
def acf(x):
    x = np.asarray(x, float); x = x - x.mean()
    n = len(x); f = np.fft.rfft(x, 2 * n)
    c = np.fft.irfft(f * np.conj(f))[:n] / np.arange(n, 0, -1)
    return c / c[0]


def tau_acf(c, dt):
    k = np.arange(1, len(c))
    below = np.where(c[1:] < 0.1 * c[1])[0]
    kmax = max(6, (below[0] + 1) if len(below) else 50)
    kk = np.arange(1, min(kmax, len(c)))
    popt, _ = curve_fit(lambda t, A, tau: A * np.exp(-t / tau), kk * dt, c[kk], p0=[c[1], dt * 5],
                        bounds=([0, 1e-3], [2, 1e8]), maxfev=20000)
    return popt[1]


fl2 = [json.loads(l) for l in open("async_fluct256.jsonl")] if __import__("os").path.exists("async_fluct256.jsonl") else []
auto, xi = {}, {}
for r in fl2:
    if r["died"] or len(r["cid"]) < 200:
        continue
    auto[r["alpha"]] = {"tau_rho_a": tau_acf(acf(r["rho_a"]), 1), "tau_cid": tau_acf(acf(r["cid"]), r["dt_cid"])}
    Sa = np.array(r["Sk_active"]); k = 2 * np.pi * np.arange(len(Sa)) / r["L"]
    sel = (k > 0) & (k <= 0.6)
    # Ornstein-Zernike: S(k) = S0 / (1 + (k xi)^2)
    popt, _ = curve_fit(lambda k, S0, x: S0 / (1 + (k * x) ** 2), k[sel], Sa[sel], p0=[Sa[1], 3.0],
                        bounds=([0, 0.1], [1e4, 200]), maxfev=20000)
    xi[r["alpha"]] = {"xi_active": popt[1], "S0_active": popt[0]}
if auto:
    a = np.array(sorted(auto))
    for q in ("tau_rho_a", "tau_cid"):
        y = np.array([auto[x][q] for x in a])
        nus = {f"{ac:.4f}": -np.polyfit(np.log(ac - a), np.log(y), 1)[0] for ac in AC_RANGE}
        summary.setdefault("autocorrelation", {})[q] = {"nu_par": nus, "taus": dict(zip(map(str, a), y.tolist()))}
        print(f"[steady-state autocorrelation, L=256] ν∥ from {q}: " + ", ".join(f"{v:.2f}" for v in nus.values()))
    y = np.array([xi[x]["xi_active"] for x in a])
    nus = {f"{ac:.4f}": -np.polyfit(np.log(ac - a), np.log(y), 1)[0] for ac in AC_RANGE}
    summary["correlation_length"] = {"nu_perp": nus, "xi": dict(zip(map(str, a), y.tolist()))}
    print("[activity-field correlation length] ξ⊥ = " + ", ".join(f"{x}:{v:.2f}" for x, v in zip(a, y)) +
          " | ν⊥: " + ", ".join(f"{v:.2f}" for v in nus.values()))
    rat = [auto[x]["tau_cid"] / auto[x]["tau_rho_a"] for x in a]
    print("[steady-state autocorrelation] τ(CID)/τ(ρ_a): " + ", ".join(f"{x}:{v:.2f}" for x, v in zip(a, rat)))

# --------------------------------------------- debris decomposition above alpha_c
dec = {}
for a in ALPHAS:
    rr = [r for r in runs if r["alpha"] == a and "cid_obj" in r and r["L"] == Lb] or \
         [r for r in runs if r["alpha"] == a and "cid_obj" in r and r["L"] == 256]
    if not rr:
        continue
    site = np.array([r["cid_site"][-1] for r in rr]); ash = np.array([r["cid"][-1] for r in rr])
    obj = np.array([np.mean(r["cid_obj"]) for r in rr]); con = np.array([np.mean(r["cid_const"]) for r in rr])
    cen = {}
    for r in rr:
        for k, v in r["census"].items():
            cen[k] = cen.get(k, 0) + v
    tot = sum(cen.values())
    dec[a] = {"L": rr[0]["L"], "n": len(rr), "composition": float((site - obj).mean()),
              "arrangement": float((obj - ash).mean()), "beyond": float((con - ash).mean()),
              "density": float(np.mean([r["rho"][-1] for r in rr])),
              "census": {k: v / tot for k, v in sorted(cen.items(), key=lambda kv: -kv[1])[:6]}}
summary["debris"] = dec
for a, v in dec.items():
    print(f"[debris] alpha={a}: L={v['L']} n={v['n']} density {v['density']:.4f} composition {v['composition']:.4f} "
          f"arrangement {v['arrangement']:.4f} beyond {v['beyond']:.4f}  census {dict(list(v['census'].items())[:4])}")

# --------------------------------------------- finite-size table near alpha_c
print("\nsteady state by size (rho_a, R = CID/CID_shuffled, l_C, alive fraction):")
for a in ALPHAS:
    if 0.86 <= a <= 0.93:
        print(f"  alpha={a:.3f} " + "  ".join(
            f"L={L}: {ss[(a, L)]['rho_a']:.4f} {ss[(a, L)]['R']:.3f} {ss[(a, L)]['lC']:.2f} {ss[(a, L)]['alive_frac']:.2f}"
            for L in LS))

# ======================================================================= figures
col = {128: "C2", 256: "C1", 512: "C0"}
fig, ax = plt.subplots(2, 4, figsize=(22, 10))
A = np.array(ALPHAS)
for L in LS:
    ax[0, 0].plot(A, [ss[(a, L)]["rho_a"] for a in A], "o-", ms=4, color=col[L], label=f"L = {L}")
    ax[0, 1].plot(A, [ss[(a, L)]["rho"] for a in A], "o-", ms=4, color=col[L], label=f"L = {L}")
    ax[0, 2].plot(A, [ss[(a, L)]["R"] for a in A], "o-", ms=4, color=col[L], label=f"L = {L}")
    ax[0, 3].plot(A, [ss[(a, L)]["lC"] for a in A], "o-", ms=4, color=col[L], label=f"ℓ_C, L = {L}")
pts = [(a, ss[(a, Lb)]["rho_a"]) for a in ALPHAS if 0.86 <= a < AC and ss[(a, Lb)]["alive_frac"] == 1.0]
pa = np.array([p[0] for p in pts]); py = np.array([p[1] for p in pts])
bb, lnA_ = np.polyfit(np.log(AC - pa), np.log(py), 1)
aa = np.linspace(0.85, AC - 1e-4, 100)
ax[0, 0].plot(aa, np.exp(lnA_) * (AC - aa) ** bb, "k--", lw=1, label=f"fit (L = {Lb}, α_c = {AC}): β = {bb:.2f}")
for a_ in ax[0]:
    a_.axvline(AC, color="0.5", ls=":", lw=1)
ax[0, 0].set(xlabel="α", ylabel="steady active fraction ρ_a", title="Order parameter")
ax[0, 1].set(xlabel="α", ylabel="final density", title="Density (absorbed boards: frozen debris)")
ax[0, 2].set(xlabel="α", ylabel="CID / CID(site-shuffled)", title="Order beyond density (steady / final)")
ax[0, 3].set(xlabel="α", ylabel="ℓ_C (C(r) = 1/2)", title="Correlation length from C(r)")
for a_ in ax[0]:
    a_.legend(fontsize=8)

a_ = ax[1, 0]
for q, mk in [("rho_a", "o"), ("rho", "s"), ("cid", "x")]:
    y = np.array([taus[q][a] if taus[q][a] < TAU_MAX_OK else np.nan for a in A])
    a_.semilogy(A, y, mk + "-", ms=5, label=f"{q}")
a_.axvline(AC, color="0.5", ls=":", lw=1)
a_.set(xlabel="α", ylabel="relaxation time τ (fit to A e^−t/τ t^−δ + y∞)",
       title="Relaxation times (L ≥ 256): CID tracks ρ_a,\nbut slopes are shallower than DP (see text)")
a_.legend(fontsize=8)

a_ = ax[1, 1]
cm = plt.get_cmap("coolwarm")
for a in ALPHAS:
    if 0.88 <= a <= 0.94:
        g = G[(a, Lb)]
        a_.loglog(g["t"], np.maximum(g["rho_a"], 1e-5), "-", color=cm((a - 0.88) / 0.06), lw=1.2, label=f"{a:.3f}")
tt = np.geomspace(30, 3e4, 10)
a_.loglog(tt, 0.4 * tt ** -DP["delta"], "k--", lw=1, label="t^−0.451 (DP δ)")
a_.set(xlabel="t", ylabel="ρ_a(t)", title=f"Active fraction vs time (L = {Lb})", ylim=(1e-4, 0.5))
a_.legend(fontsize=7, ncol=2)

a_ = ax[1, 2]
for a in ALPHAS:
    if 0.88 <= a <= 0.94:
        g = G[(a, Lb)]
        a_.semilogx(g["t"], g["cid"] / np.maximum(g["cid_site"], 1e-9), "-", color=cm((a - 0.88) / 0.06), lw=1.2)
a_.set(xlabel="t", ylabel="CID / CID(site-shuffled)", title="Order beyond density vs time (blue: active side)")

a_ = ax[1, 3]
xs = sorted(dec)
if xs:
    a_.bar(np.arange(len(xs)) - 0.25, [dec[x]["composition"] for x in xs], 0.25, label="which objects")
    a_.bar(np.arange(len(xs)), [dec[x]["arrangement"] for x in xs], 0.25, label="where they sit")
    a_.bar(np.arange(len(xs)) + 0.25, [dec[x]["beyond"] for x in xs], 0.25, label="beyond constellations")
    a_.set_xticks(range(len(xs)), [f"{x:.3f}" for x in xs])
a_.axhline(0, color="k", lw=0.6)
a_.set(xlabel="α (absorbed runs)", ylabel="CID reduction vs site-shuffled", title="Frozen debris: where the order lives")
a_.legend(fontsize=8)
fig.suptitle("Asynchronous Game of Life: transition at α_c (dotted) seen by every metric", fontsize=14)
fig.tight_layout()
fig.savefig("fig_async_overview.png", dpi=115)

# structure + autocorrelation figure
fig, ax = plt.subplots(1, 3, figsize=(18, 5))
for a in ALPHAS:
    if a <= 0.909:
        Sk = np.mean(G[(a, Lb)]["Sk"][-LATE:], axis=0)
        k = 2 * np.pi * np.arange(len(Sk)) / Lb
        ax[0].loglog(k[1:], Sk[1:], "-", color=cm((a - 0.80) / 0.11), lw=1.2, label=f"{a:.3f}")
        Cr = np.mean(G[(a, Lb)]["Cr"][-LATE:], axis=0)
        ax[1].plot(np.arange(len(Cr)), Cr, "-", color=cm((a - 0.80) / 0.11), lw=1.2, label=f"{a:.3f}")
ax[0].set(xlabel="k", ylabel="S(k)", title=f"Steady-state structure factor (L = {Lb}), active phase")
ax[0].legend(fontsize=7, ncol=2)
ax[1].set(xlabel="r", ylabel="C(r)", xlim=(0, 30), title="Steady-state pair correlation")
ax[1].axhline(0, color="k", lw=0.6)
if auto:
    a = np.array(sorted(auto)); d = AC - a
    for q, mk in [("tau_rho_a", "o"), ("tau_cid", "x")]:  # noqa
        ax[2].loglog(d, [auto[x][q] for x in a], mk + "-", ms=7,
                     label=f"{q.replace('tau_', '')}: ν∥ = {summary['autocorrelation'][q]['nu_par']['0.9115']:.2f}")
    ax[2].loglog(d, [xi[x]["xi_active"] * 30 for x in a], "s-", ms=6,
                 label=f"30 × ξ⊥ (activity field): ν⊥ = {summary['correlation_length']['nu_perp']['0.9115']:.2f}")
    ax[2].loglog(d, auto[a[0]]["tau_rho_a"] * (d / d[0]) ** -DP["nu_par"], "k--", lw=1, label="DP ν∥ = 1.295")
    ax[2].loglog(d, 30 * xi[a[0]]["xi_active"] * (d / d[0]) ** -DP["nu_perp"], "k:", lw=1, label="DP ν⊥ = 0.733")
    ax[2].set(xlabel="α_c − α  (α_c = 0.9115)", ylabel="autocorrelation time", title="Steady-state fluctuations (L = 256)")
    ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig("fig_async_structure.png", dpi=115)

# snapshots
from asynclife import step  # noqa: E402
fig, ax = plt.subplots(1, 4, figsize=(18, 4.8))
for a_, a in zip(ax, [0.85, 0.90, round(AC, 3), 0.95]):
    rng = np.random.default_rng(5)
    s = rng.random((256, 256)) < 0.35
    for t in range(20000):
        s, _ = step(s, a, rng)
    a_.imshow(s[:128, :128], cmap="Greys", interpolation="nearest")
    a_.set_title(f"α = {a}, t = 20000  (density {s.mean():.3f})")
    a_.set_xticks([]); a_.set_yticks([])
fig.tight_layout()
fig.savefig("fig_async_snapshots.png", dpi=110)


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else float(x)
    return x


summary["steady_state"] = {f"{a}_{L}": v for (a, L), v in ss.items()}
summary["tau"] = taus
json.dump(clean(summary), open("async_summary.json", "w"), indent=1)
print("saved figures and async_summary.json")
