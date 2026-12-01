"""Analysis of refine_rules.jsonl: transitions of alpha-asynchronous Life-like rules.

Per rule:
  alpha_c    where the fraction of surviving (never-absorbed) runs crosses 1/2
             (L = 256 and 128; the difference shows the finite-size shift)
  beta       steady active fraction ~ |alpha - alpha_c|^beta on the active
             side, alpha_c fixed at the L = 256 estimate, then +- 0.005
  delta      decay of the active fraction near alpha_c (t_eff = 30–3000)
  tau        relaxation times of the active fraction and of CID (paper's form)
  static CID CID / CID(site-shuffled) at the end of each run
Time is in updates per cell (t_eff = alpha x steps).
"""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

DP = {"beta": 0.583, "delta": 0.451, "nu_par": 1.295}
runs = [json.loads(l) for l in open("refine_rules.jsonl")]
RULES = ["HighLife", "Seeds", "2x2", "Day & Night"]
DIRECTION = {"HighLife": "active below", "Seeds": "active above", "2x2": "active below", "Day & Night": "active above"}
LATE = 3
summary = {}


def cell(rule, a, L):
    rr = [r for r in runs if r["rule"] == rule and r["alpha"] == a and r["L"] == L]
    if not rr:
        return None
    out = {"n": len(rr), "n_alive": sum(r["absorbed_at_teff"] is None for r in rr), "alive": np.mean([r["absorbed_at_teff"] is None for r in rr]),
           "frozen_mixed": np.mean([r["frozen_mixed"] for r in rr]),
           "t": np.array(rr[0]["t_eff"], float)}
    for k in ("rho_a", "rho", "cid", "cid_site"):
        out[k] = np.mean([r[k] for r in rr], axis=0)
    out["rho_a_ss"] = out["rho_a"][-LATE:].mean()
    out["R"] = float(np.mean([r["cid"][-1] / max(r["cid_site"][-1], 1e-9) for r in rr]))
    # survivors only, for the order parameter
    alive = [r for r in rr if r["absorbed_at_teff"] is None]
    out["rho_a_alive"] = float(np.mean([np.mean(r["rho_a"][-LATE:]) for r in alive])) if alive else np.nan
    return out


def model(t, amp, tau, delta, yinf):
    return amp * np.exp(-t / tau) * t ** (-delta) + yinf


def fit_tau(t, y, tmin=3):
    m = t >= tmin
    t, y = t[m], y[m]
    y0 = np.mean(y[-3:])
    best = None
    for tau0 in np.geomspace(5, 3 * t[-1], 8):
        for d0 in (0.1, 0.45, 0.8):
            try:
                p, _ = curve_fit(model, t, y, p0=[(y[0] - y0) * tmin ** 0.4, tau0, d0, y0],
                                 bounds=([-50, 0.5, 0, -1], [50, 50 * t[-1], 2, 2]), maxfev=20000)
            except (RuntimeError, ValueError):
                continue
            r = np.sum((model(t, *p) - y) ** 2)
            if best is None or r < best[0]:
                best = (r, p)
    return best[1][1] if best else np.nan


def crossing(alphas, alive, direction):
    """alpha where the survival fraction crosses 1/2 (linear interpolation)."""
    a = np.array(alphas); s = np.array(alive)
    if direction == "active above":
        a, s = a, s
    else:
        a, s = a[::-1], s[::-1]
    for i in range(len(a) - 1):
        if (s[i] < 0.5) != (s[i + 1] < 0.5):
            return float(a[i] + (0.5 - s[i]) * (a[i + 1] - a[i]) / (s[i + 1] - s[i]))
    return np.nan


res = {}
for rule in RULES:
    alphas = sorted({r["alpha"] for r in runs if r["rule"] == rule})
    if not alphas:
        continue
    D = {L: {a: c for a in alphas if (c := cell(rule, a, L)) is not None} for L in (128, 256)}
    ac = {L: crossing(sorted(D[L]), [D[L][a]["alive"] for a in sorted(D[L])], DIRECTION[rule]) for L in (128, 256)}
    AC = ac[256]
    ac_from = "survival"
    if not np.isfinite(AC):  # no absorption (2x2): use the peak of the active-fraction relaxation time
        tau_tmp = {a: fit_tau(D[256][a]["t"], D[256][a]["rho_a"]) for a in alphas}
        AC = max((a for a in alphas if tau_tmp[a] < 1e5), key=lambda a: tau_tmp[a])
        ac_from = "relaxation-time peak"
    # beta with alpha_c fixed
    betas = {}
    for shift in (-0.005, 0.0, 0.005):
        acx = AC + shift
        if DIRECTION[rule] == "active below":
            pts = [(acx - a, D[256][a]["rho_a_alive"]) for a in alphas if a < acx and D[256][a]["alive"] == 1]
        else:
            pts = [(a - acx, D[256][a]["rho_a_alive"]) for a in alphas if a > acx and D[256][a]["alive"] == 1]
        pts = [p for p in pts if 0 < p[0] <= 0.08 and p[1] > 0]
        betas[f"{shift:+.3f}"] = (float(np.polyfit(np.log([p[0] for p in pts]), np.log([p[1] for p in pts]), 1)[0])
                                  if len(pts) >= 3 else np.nan)
    # critical decay at the alpha closest to alpha_c
    a_star = min(alphas, key=lambda a: abs(a - AC))
    c = D[256][a_star]
    m = (c["t"] >= 30) & (c["t"] <= 3000) & (c["rho_a"] > 0)
    delta = float(-np.polyfit(np.log(c["t"][m]), np.log(c["rho_a"][m]), 1)[0]) if m.sum() >= 3 else np.nan
    # relaxation times
    tau_a = {a: fit_tau(D[256][a]["t"], D[256][a]["rho_a"]) for a in alphas}
    tau_c = {a: fit_tau(D[256][a]["t"], D[256][a]["cid"]) for a in alphas}
    ok = [a for a in alphas if tau_a[a] < 1e5 and tau_c[a] < 1e5]
    ratio = [tau_c[a] / tau_a[a] for a in ok]
    res[rule] = {"alpha_c_256": AC, "alpha_c_128": ac[128], "alpha_c_from": ac_from, "beta": betas, "delta_at": a_star, "delta": delta,
                 "tau_peak_rho_a": max(ok, key=lambda a: tau_a[a]) if ok else None,
                 "tau_peak_cid": max(ok, key=lambda a: tau_c[a]) if ok else None,
                 "tau_ratio_mean": float(np.mean(ratio)) if ratio else None,
                 "tau_ratio_range": [float(np.min(ratio)), float(np.max(ratio))] if ratio else None,
                 "R": {a: D[256][a]["R"] for a in alphas},
                 "alive_256": {a: D[256][a]["alive"] for a in alphas},
                 "alive_128": {a: D[128][a]["alive"] for a in D[128]},
                 "frozen_mixed_256": {a: D[256][a]["frozen_mixed"] for a in alphas},
                 "rho_a_alive_256": {a: D[256][a]["rho_a_alive"] for a in alphas},
                 "tau_rho_a": tau_a, "tau_cid": tau_c}
    res[rule]["_D"] = D
    print(f"\n== {rule} ({DIRECTION[rule]})")
    print(f"  α_c ({ac_from}): L=256 {AC:.4f}   L=128 {ac[128]:.4f}")
    print("  β (α_c shifted −0.005/0/+0.005): " + ", ".join(f"{v:.2f}" for v in betas.values()) + f"   [DP {DP['beta']}]")
    print(f"  δ at α={a_star}: {delta:.3f}   [DP {DP['delta']}]")
    print(f"  τ peaks: active fraction at α={res[rule]['tau_peak_rho_a']}, CID at α={res[rule]['tau_peak_cid']}; "
          f"τ_CID/τ_ρa mean {res[rule]['tau_ratio_mean']:.2f} range {res[rule]['tau_ratio_range']}")
    print("  α:        " + " ".join(f"{a:7.3f}" for a in alphas))
    print("  alive256: " + " ".join(f"{D[256][a]['n_alive']:>3d}/{D[256][a]['n']:<3d}" for a in alphas))
    print("  alive128: " + " ".join(f"{D[128][a]['alive']:7.2f}" if a in D[128] else "      -" for a in alphas))
    print("  ρ_a(alive,256): " + " ".join(f"{D[256][a]['rho_a_alive']:.4f}" for a in alphas))
    print("  R(256):   " + " ".join(f"{D[256][a]['R']:7.3f}" for a in alphas))
    if rule == "Day & Night":
        print("  frozen with mixed density (256): " + " ".join(f"{D[256][a]['frozen_mixed']:.2f}" for a in alphas))

# --------------------------------------------------------------------- figure
fig, ax = plt.subplots(len(res), 4, figsize=(21, 4.6 * len(res)))
for i, rule in enumerate(res):
    D = res[rule]["_D"]; alphas = sorted(D[256]); AC = res[rule]["alpha_c_256"]
    A = np.array(alphas)
    for L, c in ((128, "C2"), (256, "C0")):
        AL = np.array(sorted(D[L]))
        ax[i, 0].plot(AL, [D[L][a]["rho_a_alive"] for a in AL], "o-", color=c, label=f"active fraction (survivors), L={L}")
        ax[i, 0].plot(AL, [D[L][a]["alive"] for a in AL], "s:", color=c, alpha=0.5, label=f"fraction surviving, L={L}")
        ax[i, 1].plot(AL, [D[L][a]["R"] for a in AL], "o-", color=c, label=f"L={L}")
    ax[i, 0].set_yscale("log"); ax[i, 0].set_ylim(1e-4, 1.5)
    for j in range(2):
        ax[i, j].axvline(AC, color="0.5", ls=":")
    ax[i, 0].set(xlabel="α", title=f"{rule}: order parameter and survival  (α_c ≈ {AC:.3f})")
    ax[i, 0].legend(fontsize=7)
    ax[i, 1].set(xlabel="α", ylabel="CID / CID(site-shuffled), end of run", title=f"{rule}: static CID")
    ax[i, 1].legend(fontsize=7)
    ta, tc = res[rule]["tau_rho_a"], res[rule]["tau_cid"]
    ax[i, 2].semilogy(A, [ta[a] if ta[a] < 1e5 else np.nan for a in A], "o-", label="active fraction")
    ax[i, 2].semilogy(A, [tc[a] if tc[a] < 1e5 else np.nan for a in A], "x--", label="CID")
    ax[i, 2].axvline(AC, color="0.5", ls=":")
    ax[i, 2].set(xlabel="α", ylabel="τ (updates per cell)", title=f"{rule}: relaxation times (L = 256)")
    ax[i, 2].legend(fontsize=8)
    cm = plt.get_cmap("coolwarm")
    for k, a in enumerate(A):
        c = D[256][a]
        ax[i, 3].loglog(c["t"], np.maximum(c["rho_a"], 1e-5), "-", color=cm(k / (len(A) - 1)), lw=1.1, label=f"{a}")
    tt = np.geomspace(30, 1e4, 5)
    ax[i, 3].loglog(tt, 0.5 * tt ** -DP["delta"], "k--", lw=1, label="t^−0.451")
    ax[i, 3].set(xlabel="updates per cell", ylabel="active fraction", ylim=(1e-4, 1),
                 title=f"{rule}: active fraction vs time (L = 256)")
    ax[i, 3].legend(fontsize=6, ncol=2)
fig.tight_layout()
fig.savefig("fig_async_rules.png", dpi=105)

# snapshots either side of each transition
from async_rules import RHO0, RULES_ASYNC, make_async  # noqa: E402
fig, ax = plt.subplots(len(res), 2, figsize=(8, 4 * len(res)))
for i, rule in enumerate(res):
    AC = res[rule]["alpha_c_256"]
    step = make_async(RULES_ASYNC[rule])
    for j, a in enumerate((round(AC - 0.04, 3), round(min(AC + 0.04, 0.99), 3))):
        rng = np.random.default_rng(3)
        s = rng.random((128, 128)) < RHO0.get(rule, 0.35)
        for _ in range(int(3000 / a)):
            s, _a = step(s, a, rng)
        ax[i, j].imshow(s, cmap="Greys", interpolation="nearest")
        ax[i, j].set_title(f"{rule}, α = {a}, 3000 updates/cell", fontsize=9)
        ax[i, j].set_xticks([]); ax[i, j].set_yticks([])
fig.tight_layout()
fig.savefig("fig_async_rules_snapshots.png", dpi=100)

for r in res.values():
    r.pop("_D")


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else float(x)
    return x


json.dump(clean(res), open("async_rules_summary.json", "w"), indent=1)
print("\nsaved fig_async_rules.png, fig_async_rules_snapshots.png, async_rules_summary.json")
