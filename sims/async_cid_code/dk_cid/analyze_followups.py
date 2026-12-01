"""Figures and numbers for the three follow-up experiments.

  python analyze_followups.py   ->  fig_autocorr.png, fig_excess_order.png,
                                    fig_critical_line.png, followups.json
Each part is skipped if its .npz file is missing.
"""
from __future__ import annotations

import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import curve_fit

from dk import DP_EXPONENTS, SITE_DP_PC

PC = SITE_DP_PC
summary = {}


# ------------------------------------------------------------------ helpers
def acf(x):
    x = x[np.isfinite(x)]
    x = x - x.mean()
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    a = np.fft.irfft(f * np.conj(f))[:n]
    a /= np.arange(n, 0, -1)
    return a / a[0]


def fit_acf_tau(c, dt):
    """Fit c(k) = A exp(-k dt / tau) for k >= 1 down to c < 0.1 c(1).

    Starting at k = 1 skips the lag-0 spike from uncorrelated estimator noise.
    """
    k1 = 1
    below = np.where(c[k1:] < 0.1 * c[k1])[0]
    kmax = k1 + (below[0] if len(below) else 50)
    kmax = max(kmax, k1 + 5)
    k = np.arange(k1, kmax)
    t = k * dt
    tau0 = -dt / np.log(max(min(c[2] / c[1], 0.999), 1e-3))
    popt, _ = curve_fit(lambda t, A, tau: A * np.exp(-t / tau), t, c[k],
                        p0=[c[1], tau0], bounds=([0, 1e-3], [2, 1e8]), maxfev=20000)
    return popt[1]


def powerfit(x, y):
    m = np.isfinite(y) & (y > 0)
    sl, ic = np.polyfit(np.log(x[m]), np.log(y[m]), 1)
    return -sl, ic


# ------------------------------------------------------- 1. autocorrelation
def part_autocorr():
    d = np.load("autocorr.npz")
    ps, dts = d["ps"], d["dts"]
    dp = ps - PC
    out = {}
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    cmap = plt.get_cmap("viridis")
    for q, key, mk in [("density", "rho", "o"), ("CID", "cid", "x")]:
        n_seed = d[key].shape[1]
        acfs = [[acf(d[key][i, s]) for s in range(n_seed)] for i in range(len(ps))]

        def taus_from(sel):
            out_t = np.zeros(len(ps))
            for i in range(len(ps)):
                cs = [acfs[i][s] for s in sel]
                n = min(len(c) for c in cs)
                out_t[i] = fit_acf_tau(np.mean([c[:n] for c in cs], axis=0), dts[i])
            return out_t

        mean_tau = taus_from(range(n_seed))
        for i in range(len(ps)):
            n = min(len(c) for c in acfs[i])
            cm = np.mean([c[:n] for c in acfs[i]], axis=0)
            kk = np.arange(0, min(n, 200))
            a_ = ax[1] if q == "CID" else ax[0]
            a_.plot(kk * dts[i] * dp[i] ** DP_EXPONENTS["nu_par"], cm[kk],
                    color=cmap(i / len(ps)), lw=1.2,
                    label=f"p−p_c={dp[i]:.3f}" if q == "CID" else None)
        near = dp <= 0.05  # tau >= ~10 sweeps: enough lags above estimator noise
        rngb = np.random.default_rng(1)
        boot, boot_n = [], []
        for _ in range(100):
            tb = taus_from(rngb.integers(0, n_seed, n_seed))
            boot.append(powerfit(dp, tb)[0])
            boot_n.append(powerfit(dp[near], tb[near])[0])
        nu, _ = powerfit(dp, mean_tau)
        nu_n, _ = powerfit(dp[near], mean_tau[near])
        out[q] = {"nu_par": float(nu), "err": float(np.std(boot)),
                  "nu_par_dp_le_0.05": float(nu_n), "err_dp_le_0.05": float(np.std(boot_n)),
                  "tau": {f"{x:.4f}": float(t) for x, t in zip(dp, mean_tau)}}
        print(f"[autocorr] nu_par from {q} (p-p_c <= 0.05): {nu_n:.3f} +- {np.std(boot_n):.3f}")
        ax[2].loglog(dp, mean_tau, mk, ms=8, mfc="none" if mk == "o" else None,
                     label=f"{q}: ν∥ = {nu:.2f} ± {np.std(boot):.2f} (all), "
                           f"{nu_n:.2f} ± {np.std(boot_n):.2f} (p−p_c ≤ 0.05)")
        print(f"[autocorr] nu_par from {q}: {nu:.3f} +- {np.std(boot):.3f}")
    xx = np.geomspace(dp.min() * 0.8, dp.max() * 1.2, 20)
    ref = np.exp(np.mean(np.log(np.array(list(out["density"]["tau"].values()))) +
                         DP_EXPONENTS["nu_par"] * np.log(dp)))
    ax[2].loglog(xx, ref * xx ** -DP_EXPONENTS["nu_par"], "k--", lw=1, label="DP, ν∥ = 1.734")
    ax[0].set(xlabel="lag × (p − p_c)^1.734", ylabel="autocorrelation", xlim=(0, 0.6),
              title="Density fluctuations: ACF, time rescaled by DP ν∥")
    ax[1].set(xlabel="lag × (p − p_c)^1.734", ylabel="autocorrelation",
              title="CID fluctuations: ACF, same rescaling", xlim=(0, 0.6))
    ax[1].legend(fontsize=7, ncol=2)
    ax[2].set(xlabel="p − p_c", ylabel="autocorrelation time τ",
              title="Active phase: τ from steady-state fluctuations")
    ax[2].legend(fontsize=8)
    fig.suptitle(f"Active-phase autocorrelation, site DP, L = {int(d['L'])}", fontsize=12)
    fig.tight_layout()
    fig.savefig("fig_autocorr.png", dpi=130)
    summary["autocorr"] = out


# ------------------------------------------------------- 2. excess order
def part_excess():
    d = np.load("excess_order.npz")
    ps, Ls = d["ps"], d["Ls"]
    dp = ps - PC
    fig, ax = plt.subplots(1, 4, figsize=(20, 4.6))
    cmapL = plt.get_cmap("plasma")
    ell = {}
    ratio = {}
    for jL, L in enumerate(Ls):
        R, ls = [], []
        for i in range(len(ps)):
            k = f"L{L}_i{i}"
            c = d[k + "_cid"]
            blk = d[k + "_block"]
            bs = d[k + "_bs"]
            site = blk[:, 0]
            R.append(np.mean(c) / np.mean(site))
            gap = blk.mean(0) - c.mean()
            noise = np.std(site - c) / np.sqrt(len(c))
            if gap[0] > 4 * noise:
                g = gap / gap[0]
                j = np.where(g < 0.5)[0]
                if len(j) and j[0] > 0:
                    j = j[0]
                    x0, x1 = np.log(bs[j - 1]), np.log(bs[j])
                    l = np.exp(x0 + (0.5 - g[j - 1]) * (x1 - x0) / (g[j] - g[j - 1]))
                else:
                    l = np.nan
            else:
                g, l = None, np.nan
            ls.append(l)
            if L == Ls.max() and g is not None:
                ax[1].semilogx(bs, g, "o-", ms=3, color=plt.get_cmap("viridis")(i / len(ps)),
                               label=f"{dp[i]:.3f}")
                ax[3].semilogx(bs * dp[i] ** DP_EXPONENTS["nu_perp"], g, "o-", ms=3,
                               color=plt.get_cmap("viridis")(i / len(ps)))
        ratio[int(L)] = np.array(R)
        ell[int(L)] = np.array(ls)
        ax[0].semilogx(dp, R, "o-", color=cmapL(jL / len(Ls)), label=f"L = {L}")
        ax[2].loglog(dp, ell[int(L)], "o", color=cmapL(jL / len(Ls)), label=f"L = {L}")
    Lmax = int(Ls.max())
    m = np.isfinite(ell[Lmax]) & (dp <= 0.1)
    nu_perp, ic = powerfit(dp[m], ell[Lmax][m])
    # bootstrap over points
    rng = np.random.default_rng(0)
    idx = np.where(m)[0]
    boot = [powerfit(dp[s], ell[Lmax][s])[0] for s in
            (rng.choice(idx, len(idx)) for _ in range(300)) if len(set(s)) > 2]
    xx = np.geomspace(dp.min() * 0.8, 0.12, 20)
    ax[2].loglog(xx, np.exp(ic) * xx ** -nu_perp, "k-", lw=1,
                 label=f"fit (L = {Lmax}): ν⊥ = {nu_perp:.2f} ± {np.std(boot):.2f}")
    ax[2].loglog(xx, np.exp(np.mean(np.log(ell[Lmax][m]) + DP_EXPONENTS["nu_perp"] * np.log(dp[m])))
                 * xx ** -DP_EXPONENTS["nu_perp"], "k--", lw=1, label="DP, ν⊥ = 1.097")
    oneR = 1 - ratio[Lmax]
    mm = (oneR > 0.01) & (dp <= 0.1)
    expo, _ = powerfit(dp[mm], oneR[mm])
    summary_1R = {"exponent_of_1_minus_R": float(-expo)}
    print(f"[excess] 1 - CID/CID_shuf ~ (p-p_c)^{-expo:.3f}")
    print(f"[excess] nu_perp from l_CID (L={Lmax}): {nu_perp:.3f} +- {np.std(boot):.3f}")
    ax[0].set(xlabel="p − p_c", ylabel="CID / CID(site-shuffled)",
              title="Order beyond density, by system size")
    ax[0].legend()
    ax[1].set(xlabel="block size b", ylabel="remaining gap (normalized)",
              title=f"Block-shuffle curves (L = {Lmax}); colour = p − p_c")
    ax[1].axhline(0.5, color="k", ls=":", lw=1)
    ax[1].legend(fontsize=7, ncol=2)
    ax[2].set(xlabel="p − p_c", ylabel="ℓ_CID (half-gap block size)",
              title="CID length scale vs distance from p_c")
    ax[2].legend(fontsize=8)
    ax[3].set(xlabel="b × (p − p_c)^1.097", ylabel="remaining gap (normalized)",
              title="Same curves, b rescaled by DP ξ⊥")
    ax[3].axhline(0.5, color="k", ls=":", lw=1)
    fig.suptitle("Spatial order in the active steady state: does CID see ξ⊥?", fontsize=12)
    fig.tight_layout()
    fig.savefig("fig_excess_order.png", dpi=130)
    summary["excess_order"] = {
        **summary_1R,
        "nu_perp": float(nu_perp), "err": float(np.std(boot)), "nu_perp_DP": DP_EXPONENTS["nu_perp"],
        "ratio_by_L": {L: {f"{x:.4f}": float(r) for x, r in zip(dp, R)} for L, R in ratio.items()},
        "ell_by_L": {L: {f"{x:.4f}": (None if not np.isfinite(v) else float(v))
                         for x, v in zip(dp, e)} for L, e in ell.items()},
    }


# ------------------------------------------------------- 3. critical line
def part_critical():
    d = np.load("critical_line.npz", allow_pickle=False)
    names = [str(n) for n in d["names"]]
    t = d["times"]
    fig, ax = plt.subplots(1, 4, figsize=(20, 4.6))
    out = {}
    for i, name in enumerate(names):
        rho = d[f"{i}_rho"].mean(0)
        c = d[f"{i}_cid"].mean(0)
        cs = d[f"{i}_cid_shuf"].mean(0)
        ax[0].loglog(t, rho, "-", lw=1.5, label=name)
        ax[1].loglog(t, c, "-", lw=1.5, label=name)
        ax[2].semilogx(t, c / cs, "-", lw=1.5, label=name)
        late = t >= 1000
        dslope = -np.polyfit(np.log(t[late]), np.log(rho[late]), 1)[0]
        cslope = -np.polyfit(np.log(t[late]), np.log(c[late]), 1)[0]
        st = d[f"{i}_st_cid"]
        rowm = d[f"{i}_st_rowmean"]
        shuf = d[f"{i}_st_shuf"]
        out[name] = {"density_decay_exponent_t>1000": float(dslope),
                     "cid_decay_exponent_t>1000": float(cslope),
                     "rho_final": float(rho[-1]), "cid_final": float(c[-1]),
                     "cid_over_shuffled_final": float(c[-1] / cs[-1]),
                     "spacetime_over_rowmean": np.nanmean(st / rowm, axis=0).tolist(),
                     "spacetime_over_shuffled": np.nanmean(st / shuf, axis=0).tolist()}
        print(f"[critical] {name:11s} rho slope {dslope:.3f}  CID slope {cslope:.3f}  "
              f"CID/shuf(final) {c[-1] / cs[-1]:.3f}  space-time/rows "
              f"{np.round(np.nanmean(st / rowm, axis=0), 3)}")
    ax[0].loglog(t, 0.5 * t ** -DP_EXPONENTS["delta"] * 1.0, "k--", lw=0.8, label="t^−0.159 (DP δ)")
    ax[0].set(xlabel="t", ylabel="density", title="Density at the critical point")
    ax[1].set(xlabel="t", ylabel="CID", title="CID at the critical point")
    ax[2].set(xlabel="t", ylabel="CID / CID(shuffled)", title="Order beyond density")
    for a in ax[:3]:
        a.legend(fontsize=8)
    starts = d["st_starts"]
    w = 0.2
    for i, name in enumerate(names):
        v = np.nanmean(d[f"{i}_st_cid"] / d[f"{i}_st_rowmean"], axis=0)
        ax[3].bar(np.arange(len(starts)) + (i - 1.5) * w, v, w, label=name)
    ax[3].set_xticks(np.arange(len(starts)), [f"t₀ = {s}" for s in starts])
    ax[3].set(ylabel="CID(space-time window) / mean CID(its rows)",
              title="Extra information in the time direction\n(256×256 windows, Hilbert scan)")
    ax[3].axhline(1, color="k", lw=0.8)
    ax[3].set_ylim(0, 1.3)
    ax[3].legend(fontsize=8, ncol=2, loc="upper center")
    fig.suptitle("Along the Domany–Kinzel critical line: three DP points vs the compact-DP endpoint",
                 fontsize=12)
    fig.tight_layout()
    fig.savefig("fig_critical_line.png", dpi=130)
    summary["critical_line"] = out


if __name__ == "__main__":
    for f, part in [("critical_line.npz", part_critical), ("excess_order.npz", part_excess),
                    ("autocorr.npz", part_autocorr)]:
        if os.path.exists(f):
            part()
        else:
            print("skip", f)
    with open("followups.json", "w") as fh:
        json.dump(summary, fh, indent=1)
