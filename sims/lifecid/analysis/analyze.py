"""Summaries and figures from lifecid output.

  python analysis/analyze.py sweep  runs/x.jsonl [--rule Life] [--tmin 300 --tmax 3000] [--active below|above]
  python analysis/analyze.py fluct  runs/x.jsonl --alpha-c 0.3953 [--active above]
  python analysis/analyze.py spread runs/x.jsonl [--tmin 100 --tmax 1000]

Each writes <input>_<rule>_summary.json and a PNG next to the input file and prints a table.
`--active below` means the active phase is at alpha < alpha_c (Life, HighLife); `above` for
inverted transitions (Seeds, 2x2). If omitted it is inferred from survival.
"""
import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

import lcanalysis as A  # noqa: E402

# categorical slots (fixed order) for lattice sizes / estimators; single-hue ramp for ordered alpha
CAT = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
RAMP = ["#b6d5f8", "#84b9f3", "#519ced", "#257de0", "#2370cd", "#1757ac", "#0f4a96", "#0e3d7e"]
INK, INK2, GRID = "#1f1f1f", "#6b6b6b", "#e6e6e6"


def style(ax, title=None, xlabel=None, ylabel=None):
    ax.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    if title:
        ax.set_title(title, fontsize=9.5, color=INK, loc="left")
    if xlabel:
        ax.set_xlabel(xlabel, fontsize=8.5, color=INK2)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=8.5, color=INK2)


def ramp(n):
    idx = np.linspace(0, len(RAMP) - 1, max(n, 1)).round().astype(int)
    return [RAMP[i] for i in idx]


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    return o


# ============================================================================ sweep
def do_sweep(a):
    runs = A.load(a.file, "sweep")
    rules = sorted({r["bs"] for r in runs})
    for bs in rules:
        if a.rule and A.rule_match(a.rule, bs, runs) is False:
            continue
        rr = [r for r in runs if r["bs"] == bs]
        name = rr[0]["rule"]
        G = A.group(rr)
        Ls = sorted({k[1] for k in G})
        alphas = sorted({k[2] for k in G})
        summ = {"rule": name, "bs": bs, "sizes": Ls, "per_alpha": {}}
        # --- table per (L, alpha)
        print(f"\n=== {name} ({bs}) ===")
        print(f"{'L':>5} {'alpha':>8} {'n':>3} {'surv':>5} {'chi_stat':>9} {'rho_stat':>9} {'R_lz77':>7} {'R_ctx12':>7}")
        stat = {}
        for L in Ls:
            for al in alphas:
                g = G.get((bs, L, al))
                if not g:
                    continue
                c, rho, ns = A.stationary(g)
                s = A.survival(g)
                Rl = A.late_R(g, "lz77")[0]
                Rc = A.late_R(g, "ctx12")[0]
                stat[(L, al)] = (s, c)
                summ["per_alpha"][f"L={L} a={al}"] = {"survival": s, "chi_stat": c, "rho_stat": rho, "n": len(g),
                                                     "R_lz77": Rl, "R_ctx12": Rc}
                print(f"{L:>5} {al:>8.4f} {len(g):>3} {s:>5.2f} {c:>9.5f} {rho:>9.5f} {Rl:>7.3f} {Rc:>7.3f}")
        # --- active side
        if a.active:
            below = a.active == "below"
        else:
            sv = [(al, np.mean([stat[(L, al)][0] for L in Ls if (L, al) in stat])) for al in alphas]
            lo = np.mean([s for x, s in sv[: max(1, len(sv) // 3)]])
            hi = np.mean([s for x, s in sv[-max(1, len(sv) // 3):]])
            below = lo >= hi
        summ["active_below"] = below
        # --- alpha_c from the decay drift (largest L)
        Lmax = Ls[-1]
        rows, cross = A.alpha_c_from_decay(G, bs, Lmax, a.tmin, a.tmax)
        summ["decay"] = {"L": Lmax, "window": [a.tmin, a.tmax], "rows": rows, "alpha_c_drift_crossings": cross}
        print(f"\ndecay (L={Lmax}, {a.tmin:g} <= tau <= {a.tmax:g}): alpha, delta_eff, drift d(delta_eff)/dln(tau)")
        for r in rows:
            print(f"  {r['alpha']:.4f}  {r['delta_eff']:.3f}  {r['drift']:+.4f}  (survival {r['survival']:.2f}, n={r['n']})")
        print(f"  drift zero crossings -> alpha_c candidates: {[round(x, 5) for x in cross]}")
        ac = a.alpha_c if a.alpha_c else (cross[0] if cross else np.nan)
        summ["alpha_c_used"] = ac
        # --- beta
        summ["beta"] = {}
        for L in Ls:
            al = [x for x in alphas if (L, x) in stat and stat[(L, x)][0] == 1.0]
            ch = [stat[(L, x)][1] for x in al]
            acf_, bf = A.fit_beta_free(al, ch, below, dmax=a.dmax)
            fixed = {f"{ac + d:.5f}": A.fit_beta(al, ch, ac + d, below, a.dmax) for d in (-a.ac_err, 0, a.ac_err)} if np.isfinite(ac) else {}
            summ["beta"][L] = {"free_alpha_c": acf_, "free_beta": bf, "fixed": fixed}
            print(f"beta L={L}: free fit alpha_c={acf_:.4f} beta={bf:.3f}; fixed alpha_c: "
                  + ", ".join(f"{k}->{v:.3f}" for k, v in fixed.items()))
        # --- relaxation times (largest L)
        tr = {}
        for al in alphas:
            g = G.get((bs, Lmax, al))
            if not g:
                continue
            t, chi, rho = A.decay_curves(g)
            tk, K = A.frames_series(g, None, "lz77")
            tr[al] = {"chi": A.fit_relaxation(t, chi), "rho": A.fit_relaxation(t, rho),
                      "lz77": A.fit_relaxation(tk, K) if len(tk) else np.nan}
        summ["relaxation_times"] = tr
        # --- space-time check
        st = A.st_check(rr)
        if len(st):
            summ["st9"] = {"frames": len(st), "min_ratio": float(st[:, 1].min()), "median_ratio": float(np.median(st[:, 1])),
                           "median_excess_over_regret": float(np.median(st[:, 2]))}
            print(f"st9: {len(st)} frames, st9/exact min {st[:, 1].min():.3f} median {np.median(st[:, 1]):.3f}; "
                  f"excess/regret median {np.median(st[:, 2]):.2f}")
        # --- figure
        fig, ax = plt.subplots(2, 3, figsize=(13, 7.2))
        for i, L in enumerate(Ls):
            al = [x for x in alphas if (L, x) in stat]
            ax[0, 0].plot(al, [stat[(L, x)][0] for x in al], "o-", color=CAT[i % 8], lw=1.5, ms=4, label=f"L = {L}")
            ok = [x for x in al if stat[(L, x)][0] > 0 and np.isfinite(stat[(L, x)][1])]
            ax[0, 1].plot(ok, [stat[(L, x)][1] for x in ok], "o-", color=CAT[i % 8], lw=1.5, ms=4, label=f"L = {L}")
        for axx in (ax[0, 0], ax[0, 1]):
            if np.isfinite(ac):
                axx.axvline(ac, color=INK2, ls=":", lw=1)
            axx.legend(fontsize=7.5, frameon=False)
        style(ax[0, 0], "Survival fraction at tau_max", "alpha", "fraction of runs active")
        style(ax[0, 1], "Stationary activity (surviving runs)", "alpha", "chi")
        cols = ramp(len(rows))
        for r, c in zip(rows, cols):
            t, chi, _ = A.decay_curves(G[(bs, Lmax, r["alpha"])])
            ax[0, 2].loglog(t, chi, color=c, lw=1.2, label=f"{r['alpha']:.4f}")
            d_eff = -A.local_slope(t, chi)
            ax[1, 0].semilogx(t, d_eff, color=c, lw=1.2)
        tt = np.geomspace(10, 1e4, 10)
        ax[0, 2].loglog(tt, 0.3 * tt ** -A.DP_2D["delta"], color=INK, ls="--", lw=1, label="DP slope")
        ax[0, 2].legend(fontsize=6.5, frameon=False, ncol=2, title="alpha", title_fontsize=7)
        style(ax[0, 2], f"chi(tau), mean of all runs, L = {Lmax}", "tau (updates per cell)", "chi")
        ax[1, 0].axhline(A.DP_2D["delta"], color=INK, ls="--", lw=1)
        ax[1, 0].axvspan(a.tmin, a.tmax, color=GRID, alpha=0.5, lw=0)
        ax[1, 0].set_ylim(-0.2, 1.2)
        style(ax[1, 0], "Local exponent delta_eff (dashed: DP 0.451)", "tau", "-dln chi / dln tau")
        ax[1, 1].plot([r["alpha"] for r in rows], [r["drift"] for r in rows], "o-", color=CAT[0], lw=1.5, ms=4)
        ax[1, 1].axhline(0, color=INK2, lw=0.8)
        for x in cross:
            ax[1, 1].axvline(x, color=INK2, ls=":", lw=1)
        style(ax[1, 1], "Drift of delta_eff; zero = alpha_c", "alpha", "d delta_eff / d ln tau")
        for j, est in enumerate(("lz77", "ctx12")):
            for i, L in enumerate(Ls):
                al = [x for x in alphas if G.get((bs, L, x))]
                R = [A.late_R(G[(bs, L, x)], est) for x in al]
                ax[1, 2].errorbar(al, [v[0] for v in R], yerr=[v[1] for v in R], fmt="o-" if j == 0 else "s--",
                                  color=CAT[(i + 2 * j) % 8], lw=1.3, ms=3.5, capsize=2, label=f"{est}, L = {L}")
        if np.isfinite(ac):
            ax[1, 2].axvline(ac, color=INK2, ls=":", lw=1)
        ax[1, 2].legend(fontsize=7, frameon=False)
        style(ax[1, 2], "Late-time R = K / K(site shuffle)", "alpha", "R")
        fig.suptitle(f"{name} ({bs}), alpha-asynchronous", fontsize=11, color=INK, x=0.01, ha="left")
        fig.tight_layout()
        stem = Path(a.file).with_suffix("")
        png = f"{stem}_{name.replace('/', '')}_sweep.png"
        fig.savefig(png, dpi=130)
        Path(f"{stem}_{name.replace('/', '')}_sweep_summary.json").write_text(json.dumps(clean(summ), indent=1))
        print(f"-> {png}")


# ============================================================================ fluct
def do_fluct(a):
    runs = A.load(a.file, "fluct")
    rows = [A.fluct_summary(r) for r in runs]
    rows.sort(key=lambda r: (r["L"], r["alpha"]))
    print(f"{'L':>5} {'alpha':>8} {'died':>5} {'chi':>9} {'N var chi':>10} {'tau_c':>9} {'tau_int':>9} {'span/tau_c':>10} {'tau_lz77':>9}")
    for r in rows:
        print(f"{r['L']:>5} {r['alpha']:>8.4f} {str(r['died']):>5} {r['chi_mean']:>9.5f} {r['susceptibility']:>10.4f} "
              f"{r.get('tau_chi', np.nan):>9.2f} {r.get('tau_int_chi', np.nan):>9.2f} {r.get('span_in_tau_c', np.nan):>10.0f} "
              f"{r.get('tau_lz77', np.nan):>9.2f}")
    out = {"rows": rows}
    if a.alpha_c:
        ac = a.alpha_c
        below = a.active == "below"
        nus = {}
        for q in ("tau_chi", "tau_int_chi", "tau_lz77", "tau_ctx12"):
            for L in sorted({r["L"] for r in rows}):
                pts = [(abs(r["alpha"] - ac), r[q]) for r in rows if r["L"] == L and q in r and not r["died"]
                       and np.isfinite(r[q]) and ((r["alpha"] < ac) == below) and abs(r["alpha"] - ac) <= a.dmax]
                if len(pts) >= 3:
                    x, y = map(np.array, zip(*pts))
                    nus[f"{q} L={L}"] = -A.fit_power(x, y)[0]
        out["nu_par"] = nus
        out["alpha_c"] = ac
        for k, v in nus.items():
            print(f"nu_par from {k}: {v:.3f}   (DP {A.DP_2D['nu_par']})")
    stem = Path(a.file).with_suffix("")
    Path(f"{stem}_fluct_summary.json").write_text(json.dumps(clean(out), indent=1))


# ============================================================================ spread
def do_spread(a):
    runs = A.load(a.file, "spread")
    for bs in sorted({r["bs"] for r in runs}):
        rr = sorted([r for r in runs if r["bs"] == bs], key=lambda r: r["alpha"])
        name = rr[0]["rule"]
        ex = [A.spread_exponents(r, a.tmin, a.tmax) for r in rr]
        print(f"\n=== spreading, {name} ({bs}); window {a.tmin:g}-{a.tmax:g} ===")
        print(f"{'alpha':>8} {'runs':>6} {'delta_p':>8} {'theta':>7} {'2/z':>7} {'theta drift':>12}")
        for e in ex:
            print(f"{e['alpha']:>8.4f} {e['runs']:>6} {e['delta_p']:>8.3f} {e['theta']:>7.3f} {e['two_over_z']:>7.3f} {e['theta_drift']:>+12.4f}")
        cross = A.zero_crossings([e["alpha"] for e in ex], [e["theta_drift"] for e in ex])
        print(f"theta drift zero crossings -> alpha_c: {[round(x, 5) for x in cross]}")
        print(f"DP: delta'={A.DP_2D['delta']}, theta={A.DP_2D['theta']}, 2/z={A.DP_2D['two_over_z']}")
        fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
        cols = ramp(len(ex))
        for e, c in zip(ex, cols):
            for j, k in enumerate(("delta_p", "theta", "two_over_z")):
                t, s = e[k + "_eff"]
                ax[j].semilogx(t, s, color=c, lw=1.3, label=f"{e['alpha']:.4f}")
        for j, (k, lab) in enumerate((("delta", "delta' (survival)"), ("theta", "theta (live cells)"), ("two_over_z", "2/z (spread)"))):
            ax[j].axhline(A.DP_2D[k], color=INK, ls="--", lw=1)
            ax[j].axvspan(a.tmin, a.tmax, color=GRID, alpha=0.5, lw=0)
            style(ax[j], f"Local exponent: {lab}", "tau", "local slope")
        ax[0].legend(fontsize=6.5, frameon=False, title="alpha", title_fontsize=7, ncol=2)
        fig.suptitle(f"{name} ({bs}): spreading from a seed (dashed: 2+1 DP)", fontsize=11, color=INK, x=0.01, ha="left")
        fig.tight_layout()
        stem = Path(a.file).with_suffix("")
        png = f"{stem}_{name.replace('/', '')}_spread.png"
        fig.savefig(png, dpi=130)
        Path(f"{stem}_{name.replace('/', '')}_spread_summary.json").write_text(
            json.dumps(clean({"rule": name, "bs": bs, "alpha_c_theta_drift": cross,
                              "rows": [{k: v for k, v in e.items() if not k.endswith("_eff")} for e in ex]}), indent=1))
        print(f"-> {png}")


def rule_match(want, bs, runs):
    names = {r["rule"].lower() for r in runs if r["bs"] == bs}
    return want.lower() in names or want.upper().replace(" ", "") == bs


A.rule_match = rule_match


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("kind", choices=["sweep", "fluct", "spread"])
    p.add_argument("file")
    p.add_argument("--rule")
    p.add_argument("--tmin", type=float, default=300)
    p.add_argument("--tmax", type=float, default=3000)
    p.add_argument("--alpha-c", type=float)
    p.add_argument("--ac-err", type=float, default=0.0005)
    p.add_argument("--active", choices=["below", "above"])
    p.add_argument("--dmax", type=float, default=0.06, help="max |alpha - alpha_c| for power-law fits")
    a = p.parse_args()
    {"sweep": do_sweep, "fluct": do_fluct, "spread": do_spread}[a.kind](a)


if __name__ == "__main__":
    main()
