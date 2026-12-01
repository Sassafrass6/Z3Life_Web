"""Critical point and exponents of the RPS2 B-C duel (triangle point M_BC), from
configs/rps2_points.sh mbc:
  runs/rps2_mbc_decay.jsonl  decay from the face start, alpha 0.716-0.728, L = 512, 1024, 2048
  runs/rps2_mbc_fluct.jsonl  stationary fluctuations on the active side, L = 512

  python analysis/analyze_mbc.py [decay.jsonl] [fluct.jsonl] [--tmin 300 --tmax 3000]

Outputs runs/rps2_mbc_summary.json, runs/rps2_mbc.png and viz/rps2_mbc.json (for the map page).
Methods as in the manuscript (Sec. III E): alpha_c where the late-time drift of
delta_eff = -dln chi/dln tau changes sign; delta at alpha_c; z from the collapse of
chi tau^delta against tau / L^z; beta from stationary chi; nu_par from the autocorrelation
time of chi (and of windowed CID).
"""
import argparse
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lcanalysis as A  # noqa: E402

CAT = ["#84b9f3", "#2370cd", "#0e3d7e"]
INK, INK2, GRID, RED = "#111416", "#5b6369", "#e6e6e6", "#d81e12"


def style(ax, title, xl, yl):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8, colors=INK2)
    ax.set_title(title, fontsize=9.5, loc="left", color=INK)
    ax.set_xlabel(xl, fontsize=8.5, color=INK2)
    ax.set_ylabel(yl, fontsize=8.5, color=INK2)


def frame_series(runs, key, sub=None):
    """mean over runs of a frame quantity at each planned tau (absorbed runs use their final frame)."""
    taus = sorted({round(f["tau"], 3) for r in runs for f in r["frames"] if "tau" in f})
    out = []
    for t in taus:
        vals = []
        for r in runs:
            fr = [f for f in r["frames"] if "tau" in f and abs(f["tau"] - t) < 1e-3]
            f = fr[0] if fr else (r.get("final") if r.get("absorbed_tau") and r["absorbed_tau"] <= t else None)
            if f is None:
                continue
            v = f.get(key) if sub is None else f.get(key, {}).get(sub)
            if v is not None:
                vals.append(v)
        out.append(np.mean(vals) if vals else np.nan)
    return np.array(taus), np.array(out)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("decay", nargs="?", default="runs/rps2_mbc_decay.jsonl")
    p.add_argument("fluct", nargs="?", default="runs/rps2_mbc_fluct.jsonl")
    p.add_argument("--tmin", type=float, default=300)
    p.add_argument("--tmax", type=float, default=3000)
    p.add_argument("--out", default="runs/rps2_mbc")
    a = p.parse_args()
    runs = A.load(a.decay, "sweep")
    G = A.group(runs, ("L", "alpha"))
    Ls = sorted({k[0] for k in G})
    alphas = sorted({k[1] for k in G})
    S = {"window": [a.tmin, a.tmax], "per_L": {}}
    print(f"decay: {len(runs)} runs, L = {Ls}, alpha = {alphas[0]}..{alphas[-1]}")
    curves = {}
    for L in Ls:
        rows = []
        for al in alphas:
            g = G.get((L, al))
            if not g:
                continue
            t, chi, rho = A.decay_curves(g)
            d_eff = -A.local_slope(t, chi)
            m = (t >= a.tmin) & (t <= a.tmax) & np.isfinite(d_eff)
            rows.append({"alpha": al, "n": len(g), "survival": A.survival(g), "drift": A.drift(t, d_eff, a.tmin, a.tmax),
                         "delta_eff": float(np.nanmean(d_eff[m])) if m.any() else np.nan,
                         "abs_tau_median": float(np.median([r["absorbed_tau"] for r in g if r["absorbed_tau"]])) if any(r["absorbed_tau"] for r in g) else None})
            curves[(L, al)] = (t, chi, rho)
        cross = A.zero_crossings([r["alpha"] for r in rows], [r["drift"] for r in rows])
        S["per_L"][L] = {"rows": rows, "alpha_c_drift": cross}
        print(f"\nL = {L}: alpha, survival, delta_eff[{a.tmin:g},{a.tmax:g}], drift")
        for r in rows:
            print(f"  {r['alpha']:.4f}  {r['survival']:.2f}  {r['delta_eff']:.3f}  {r['drift']:+.4f}")
        print(f"  drift zero crossings: {[round(x, 4) for x in cross]}")
    # combined estimate: crossings of the largest L that has one
    ac = next((S["per_L"][L]["alpha_c_drift"][0] for L in reversed(Ls) if S["per_L"][L]["alpha_c_drift"]), np.nan)
    S["alpha_c"] = ac
    # delta at alpha_c (interpolated between bracketing alphas, largest L)
    Lmax = Ls[-1]
    rr = S["per_L"][Lmax]["rows"]
    if np.isfinite(ac):
        xs = np.array([r["alpha"] for r in rr])
        ds = np.array([r["delta_eff"] for r in rr])
        S["delta_at_alpha_c"] = float(np.interp(ac, xs, ds))
        print(f"\nalpha_c = {ac:.4f}; delta at alpha_c (L = {Lmax}) = {S['delta_at_alpha_c']:.3f}   (2+1 DP 0.451)")
        # FSS collapse at the alpha closest to alpha_c
        anear = min(alphas, key=lambda x: abs(x - ac))
        cb = {}
        for L in Ls:
            if (L, anear) in curves:
                t, chi, _ = curves[(L, anear)]
                m = np.isfinite(chi) & (chi > 0) & (t >= 10)
                cb[L] = (t[m], chi[m])
        if len(cb) >= 2:
            d, z, cost = A.fss_decay(cb)
            S["fss"] = {"alpha": anear, "delta": d, "z": z, "cost": cost}
            print(f"FSS collapse at alpha = {anear}: delta = {d:.3f}, z = {z:.3f}  (DP 0.451, 1.766)")
        # density and estimator decay exponents near alpha_c (L max)
        ex = {}
        for al in sorted(alphas, key=lambda x: abs(x - ac))[:2]:
            g = G.get((Lmax, al))
            t, chi, rho = curves[(Lmax, al)]
            m = (t >= a.tmin) & (t <= a.tmax)
            e = {"chi": -A.fit_power(t[m], chi[m])[0], "rho": -A.fit_power(t[m], rho[m])[0]}
            for est in ("lz77", "ctx4"):
                tk, K = frame_series(g, "K", est)
                mk = (tk >= a.tmin) & (tk <= a.tmax) & np.isfinite(K)
                if mk.sum() >= 3:
                    e["K_" + est] = -A.fit_power(tk[mk], K[mk])[0]
            ex[al] = e
            print(f"decay exponents at alpha = {al} (L = {Lmax}): " + ", ".join(f"{k} {v:.3f}" for k, v in e.items()))
        S["decay_exponents"] = ex
    # stationary fluctuations
    fl = A.load(a.fluct, "fluct") if Path(a.fluct).exists() else []
    if fl:
        rows = []
        for r in fl:
            s_ = A.fluct_summary(r)
            s_["seed"] = r["seed"]
            rows.append(s_)
        S["fluct_rows"] = rows
        print("\nstationary (fluct): alpha, seed, died, chi, N var chi, tau_c(chi), tau_c(lz77), span/tau_c")
        for s_ in sorted(rows, key=lambda x: (x["alpha"], x["seed"])):
            print(f"  {s_['alpha']:.3f} {s_['seed']} {str(s_['died']):5s} {s_['chi_mean']:.5f} {s_['susceptibility']:8.3f} "
                  f"{s_.get('tau_chi', np.nan):9.2f} {s_.get('tau_lz77', np.nan):9.2f} {s_.get('span_in_tau_c', np.nan):7.0f}")
        alive = [s_ for s_ in rows if not s_["died"]]
        fa = sorted({s_["alpha"] for s_ in alive})
        mean = lambda k: [np.nanmean([s_.get(k, np.nan) for s_ in alive if s_["alpha"] == x]) for x in fa]
        chi_s, tau_c, tau_k = mean("chi_mean"), mean("tau_chi"), mean("tau_lz77")
        S["stationary"] = {"alpha": fa, "chi": chi_s, "tau_chi": tau_c, "tau_lz77": tau_k}
        if np.isfinite(ac):
            res = {}
            for dac in (-0.001, 0.0, 0.001):
                acc = ac + dac
                res[f"{acc:.4f}"] = {"beta": A.fit_beta(fa, chi_s, acc, True, 0.05),
                                     "nu_par_chi": -A.fit_power(acc - np.array(fa), np.array(tau_c))[0],
                                     "nu_par_lz77": -A.fit_power(acc - np.array(fa), np.array(tau_k))[0] if np.all(np.isfinite(tau_k)) else np.nan}
            S["stationary_exponents"] = res
            for k, v in res.items():
                print(f"alpha_c = {k}: beta = {v['beta']:.3f} (DP 0.580), nu_par from chi = {v['nu_par_chi']:.3f}, from CID = {v['nu_par_lz77']:.3f} (DP 1.287)")
    # ---------------------------------------------------------------- figure
    fig, ax = plt.subplots(2, 3, figsize=(13, 7.4))
    for i, L in enumerate(Ls):
        rr = S["per_L"][L]["rows"]
        ax[0, 0].plot([r["alpha"] for r in rr], [r["survival"] for r in rr], "o-", color=CAT[i % 3], lw=1.6, ms=4, label=f"L = {L}")
        ax[1, 1].plot([r["alpha"] for r in rr], [r["drift"] for r in rr], "o-", color=CAT[i % 3], lw=1.6, ms=4, label=f"L = {L}")
    for x in (ax[0, 0], ax[1, 1]):
        if np.isfinite(ac):
            x.axvline(ac, color=RED, ls=":", lw=1)
        x.legend(fontsize=7.5, frameon=False)
    ax[1, 1].axhline(0, color=INK2, lw=0.8)
    style(ax[0, 0], "Runs still active at tau_max", "alpha", "fraction")
    style(ax[1, 1], "Drift of delta_eff; zero = alpha_c", "alpha", "d delta_eff / d ln tau")
    cols = plt.cm.Blues(np.linspace(0.35, 1, len(alphas)))
    for al, c in zip(alphas, cols):
        if (Lmax, al) not in curves:
            continue
        t, chi, _ = curves[(Lmax, al)]
        ax[0, 1].loglog(t, chi, color=c, lw=1.2, label=f"{al:.3f}")
        ax[1, 0].semilogx(t, -A.local_slope(t, chi), color=c, lw=1.2)
    tt = np.geomspace(30, 3e4, 10)
    ax[0, 1].loglog(tt, 0.4 * tt ** -0.451, color=INK, ls="--", lw=1, label="DP slope")
    ax[0, 1].legend(fontsize=6.5, ncol=2, frameon=False, title="alpha", title_fontsize=7)
    style(ax[0, 1], f"chi(tau), all runs, L = {Lmax}", "tau", "chi")
    ax[1, 0].axhline(0.451, color=INK, ls="--", lw=1)
    ax[1, 0].axvspan(a.tmin, a.tmax, color=GRID, alpha=0.6, lw=0)
    ax[1, 0].set_ylim(-0.1, 1.0)
    style(ax[1, 0], "Local exponent delta_eff (dashed: DP)", "tau", "-dln chi / dln tau")
    if "fss" in S:
        d, z = S["fss"]["delta"], S["fss"]["z"]
        for i, L in enumerate(Ls):
            if (L, S["fss"]["alpha"]) in curves:
                t, chi, _ = curves[(L, S["fss"]["alpha"])]
                ax[0, 2].loglog(t / L ** z, chi * t ** d, color=CAT[i % 3], lw=1.5, label=f"L = {L}")
        ax[0, 2].legend(fontsize=7.5, frameon=False)
        style(ax[0, 2], f"Collapse at alpha = {S['fss']['alpha']}: delta = {d:.3f}, z = {z:.2f}", "tau / L^z", "chi tau^delta")
    else:
        ax[0, 2].axis("off")
    if "stationary" in S and np.isfinite(ac):
        st = S["stationary"]
        dd = ac - np.array(st["alpha"])
        ax[1, 2].loglog(dd, st["chi"], "o-", color=CAT[2], label="chi stationary")
        ax[1, 2].loglog(dd, np.array(st["tau_chi"]) / 1000, "s-", color=RED, label="tau_c(chi) / 1000")
        ax[1, 2].legend(fontsize=7.5, frameon=False)
        style(ax[1, 2], "Active side, L = 512", "alpha_c - alpha", "")
    else:
        ax[1, 2].axis("off")
    fig.suptitle("M_BC (B-C duel, w = (0, 1/2, 1/2)), alpha-asynchronous RPS2", fontsize=11, x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(a.out + ".png", dpi=130)

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (float, np.floating)):
            return None if not np.isfinite(o) else float(o)
        if isinstance(o, np.integer):
            return int(o)
        return o
    Path(a.out + "_summary.json").write_text(json.dumps(clean(S), indent=1))
    # compact data for the map page
    web = {"alpha_c": ac, "Ls": Ls, "alphas": alphas, "window": [a.tmin, a.tmax],
           "rows": {str(L): S["per_L"][L]["rows"] for L in Ls},
           "decay": {f"{L}|{al}": [[float(f"{x:.4g}"), float(f"{y:.4g}")] for x, y in zip(*curves[(L, al)][:2]) if np.isfinite(y) and y > 0]
                     for (L, al) in curves},
           "fss": S.get("fss"), "delta_at_alpha_c": S.get("delta_at_alpha_c"),
           "decay_exponents": S.get("decay_exponents"), "stationary": S.get("stationary"),
           "stationary_exponents": S.get("stationary_exponents")}
    Path("viz/rps2_mbc.json").write_text(json.dumps(clean(web), separators=(",", ":")))
    print(f"\n-> {a.out}.png, {a.out}_summary.json, viz/rps2_mbc.json")


if __name__ == "__main__":
    main()
