"""Analyze below.npz + above.npz: relaxation times, nu_parallel, steady-state CID.

Fits each seed-averaged time series with the form used in the PRX paper,
    y(t) = A * exp(-t / tau) * t^(-delta) + y_inf ,
then fits tau ~ |p - p_c|^(-nu_par) separately below and above p_c.
Errors come from bootstrapping over seeds.
"""
from __future__ import annotations

import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

from dk import DP_EXPONENTS, SITE_DP_PC, run

PC = SITE_DP_PC
DELTA_MAX = 0.1  # only use |p - p_c| <= this for exponent fits
T_MIN = 5        # skip the first few steps (initial transient)


def model(t, amp, tau, delta, yinf):
    return amp * np.exp(-t / tau) * t ** (-delta) + yinf


def fit_tau(t, y):
    """Fit y(t) = amp e^{-t/tau} t^{-delta} + y_inf; amp may have either sign
    (CID falls toward the absorbing state but rises when a full row thins out)."""
    m = t >= T_MIN
    t, y = t[m].astype(float), y[m]
    yinf0 = np.mean(y[-3:])
    amp0 = (y[0] - yinf0) * T_MIN ** 0.15
    best = None
    for tau0 in np.geomspace(10, 3 * t[-1], 8):  # multi-start
        for d0 in (0.05, 0.16, 0.4):
            try:
                popt, _ = curve_fit(model, t, y, p0=[amp0, tau0, d0, yinf0],
                                    bounds=([-50, 1, 0, -1], [50, 50 * t[-1], 1.5, 2]),
                                    maxfev=20000)
            except (RuntimeError, ValueError):
                continue
            r = np.sum((model(t, *popt) - y) ** 2)
            if best is None or r < best[0]:
                best = (r, popt)
    return best[1]


def fit_nu(deltas, taus):
    m = np.isfinite(taus) & (taus > 0)
    slope, icpt = np.polyfit(np.log(deltas[m]), np.log(taus[m]), 1)
    return -slope, icpt


def taus_for(series, ps, times, idx_seeds):
    """tau for each p from the seed-subset-averaged series."""
    y = np.nanmean(series[:, idx_seeds, :], axis=1)
    return np.array([fit_tau(times, y[i])[1] for i in range(len(ps))])


def load_side(path, side):
    d = np.load(path)
    dp = d["ps"] - PC
    m = (dp < 0) if side == "below" else (dp > 0)
    return dict(ps=d["ps"][m], times=d["times"], rho=d["rho"][m], cid=d["cid"][m],
                cid_shuf=d["cid_shuf"][m], L=int(d["L"]),
                rho0=float(d["rho0"]) if "rho0" in d else 0.5)


def main(below_path="below.npz", above_path="above.npz", n_boot=40):
    data = {"below": load_side(below_path, "below"), "above": load_side(above_path, "above")}
    n_seeds = data["below"]["rho"].shape[1]
    qkey = {"density": "rho", "CID": "cid"}

    rng = np.random.default_rng(0)
    taus, nus, dps = {}, {}, {}
    for side, D in data.items():
        dp = D["ps"] - PC
        dps[side] = dp
        m = np.abs(dp) <= DELTA_MAX + 1e-9
        for q, k in qkey.items():
            taus[(q, side)] = taus_for(D[k], D["ps"], D["times"], np.arange(n_seeds))
            nu, _ = fit_nu(np.abs(dp[m]), taus[(q, side)][m])
            boot = []
            for _ in range(n_boot):
                sel = rng.integers(0, n_seeds, n_seeds)
                tb = taus_for(D[k][m], D["ps"][m], D["times"], sel)
                boot.append(fit_nu(np.abs(dp[m]), tb)[0])
            nus[(q, side)] = (nu, float(np.std(boot)))
            print(f"nu_par from {q:7s} {side} (rho0={D['rho0']}): "
                  f"{nu:.3f} +- {np.std(boot):.3f}", flush=True)

    # ------------------------------------------------------------ figures
    fig, ax = plt.subplots(2, 3, figsize=(15, 9))
    cmap = plt.get_cmap("coolwarm")
    norm = plt.Normalize(-0.12, 0.12)
    for j, (q, k) in enumerate(qkey.items()):
        a = ax[0, j]
        for side, D in data.items():
            y = np.nanmean(D[k], axis=1)
            for i, dpi in enumerate(dps[side]):
                if abs(dpi) <= DELTA_MAX + 1e-9:
                    a.loglog(np.maximum(D["times"], 0.8), np.maximum(y[i], 1e-5),
                             color=cmap(norm(dpi)), lw=1.2)
        a.set_xlabel("t (sweeps)")
        a.set_ylabel(q)
        a.set_title(f"{q} vs time\n(blue: p<p_c from ρ0=0.5; red: p>p_c from ρ0=1)")
    a = ax[0, 2]
    styles = {("density", "below"): ("o", "C0"), ("density", "above"): ("o", "C3"),
              ("CID", "below"): ("x", "C0"), ("CID", "above"): ("x", "C3")}
    for (q, side), (mk, c) in styles.items():
        m = np.abs(dps[side]) <= DELTA_MAX + 1e-9
        nu, err = nus[(q, side)]
        a.loglog(np.abs(dps[side][m]), taus[(q, side)][m], mk, color=c, ms=8,
                 mfc="none" if mk == "o" else None,
                 label=f"{q}, {side}: ν∥ = {nu:.2f} ± {err:.2f}")
    xx = np.geomspace(0.005, 0.12, 50)
    for side in ("below", "above"):
        m = np.abs(dps[side]) <= DELTA_MAX + 1e-9
        ref = np.exp(np.mean(np.log(taus[("density", side)][m]) +
                             DP_EXPONENTS["nu_par"] * np.log(np.abs(dps[side][m]))))
        a.loglog(xx, ref * xx ** -DP_EXPONENTS["nu_par"], "k--", lw=0.8,
                 label="DP, ν∥ = 1.734" if side == "below" else None)
    a.set_xlabel("|p − p_c|")
    a.set_ylabel("τ")
    a.legend(fontsize=8)
    a.set_title("Relaxation time: density vs CID")

    # steady state in the active phase, compared across initial conditions
    last = slice(-5, None)
    A = data["above"]
    ss = {k: np.nanmean(A[k][:, :, last], axis=(1, 2)) for k in ("rho", "cid", "cid_shuf")}
    d_both = np.load(below_path)
    mb = d_both["ps"] > PC
    ss_alt = np.nanmean(d_both["cid"][mb][:, :, last], axis=(1, 2)) if mb.any() else None
    dpa = dps["above"]
    a = ax[1, 0]
    a.plot(A["ps"], ss["cid"], "o-", label="CID (dynamics)")
    a.plot(A["ps"], ss["cid_shuf"], "s-", label="CID (same row, shuffled)")
    if ss_alt is not None and np.allclose(d_both["ps"][mb], A["ps"]):
        a.plot(A["ps"], ss_alt, "k+", ms=9, label="CID (dynamics, started from ρ0=0.5)")
    a.axvline(PC, color="k", ls=":", lw=1)
    a.set_xlabel("p")
    a.set_ylabel("steady-state CID")
    a.legend(fontsize=8)
    a.set_title("Active-phase steady state")
    a = ax[1, 1]
    a.semilogx(dpa, ss["cid"] / ss["cid_shuf"], "o-", label="CID / CID_shuffled")
    a.semilogx(dpa, ss["cid_shuf"] - ss["cid"], "s-", label="CID_shuffled − CID")
    a.set_xlabel("p − p_c")
    a.legend()
    a.set_title("Spatial order beyond density alone")
    a = ax[1, 2]
    st = run(512, PC, PC, 600, [], np.random.default_rng(3), rho0=1.0, keep_spacetime=600)
    a.imshow(st, aspect="auto", cmap="Greys", interpolation="nearest")
    a.set_xlabel("site (sheared lattice)")
    a.set_ylabel("t")
    a.set_title("Space-time at p = p_c (L = 512, from full row)")
    fig.suptitle(f"Domany–Kinzel automaton, site-DP line (p1 = p2 = p, p_c = {PC}), "
                 f"L = {A['L']}, {n_seeds} seeds per p", fontsize=13)
    fig.tight_layout()
    fig.savefig("dk_cid_results.png", dpi=130)
    print("saved dk_cid_results.png")

    summary = {
        "nu_par": {f"{q}_{s}": {"value": v[0], "err": v[1]} for (q, s), v in nus.items()},
        "nu_par_DP_literature": DP_EXPONENTS["nu_par"],
        "steady_state_active": {f"{p:.5f}": {"rho": float(ss["rho"][i]), "cid": float(ss["cid"][i]),
                                              "cid_shuf": float(ss["cid_shuf"][i])}
                                for i, p in enumerate(A["ps"])},
        "tau": {f"{q}_{s}": {f"{p:.5f}": float(t) for p, t in zip(data[s]["ps"], taus[(q, s)])}
                for (q, s) in taus},
    }
    with open("summary.json", "w") as f:
        json.dump(summary, f, indent=1)
    print("saved summary.json")


if __name__ == "__main__":
    main(*sys.argv[1:3])
