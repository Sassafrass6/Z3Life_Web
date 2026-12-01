"""Summaries of first-pass RPS2 alpha sweeps at fixed triangle points (configs/rps2_points.sh firstpass).

  python analysis/rps2_firstpass.py runs/rps2_fp1.jsonl runs/rps2_fp2.jsonl [--late 0.5]

Per point and L, against alpha: fraction of runs still active at tau_max, late-time chi (all runs,
absorbed = 0) and of survivors, density, species shares, late R = K / K(site shuffle) for each
estimator, median absorption time. Flags the alpha ranges where runs freeze. Writes
viz/rps2_firstpass.json and prints a compact table per point.
"""
import argparse
import json
from collections import defaultdict

import numpy as np

NAMES = {
    (0.5, 0.0, 0.5): "M_CA", (0.5, 0.5, 0.0): "M_AB", (0.0, 0.5, 0.5): "M_BC",
    (1 / 6, 5 / 12, 5 / 12): "M_BC–O", (5 / 12, 5 / 12, 1 / 6): "M_AB–O", (5 / 12, 1 / 6, 5 / 12): "M_CA–O",
    (2 / 3, 1 / 6, 1 / 6): "A–O", (1 / 6, 2 / 3, 1 / 6): "B–O", (1 / 6, 1 / 6, 2 / 3): "C–O",
}


def name_of(w):
    for k, v in NAMES.items():
        if np.allclose(k, w, atol=1e-4):
            return v
    return "(" + ",".join(f"{x:.3f}" for x in w) + ")"


def late_mean(r, key, late):
    e = np.array(r["tau_edges"])
    tb = np.sqrt(e[1:] * e[:-1])
    m = tb >= late * r["tau_max"]
    v = np.array([np.nan if x is None else x for x in r[key]], float)[m]
    return float(np.nanmean(v)) if np.isfinite(v).any() else np.nan


def main():
    p = argparse.ArgumentParser()
    p.add_argument("files", nargs="+")
    p.add_argument("--late", type=float, default=0.5)
    p.add_argument("--out", default="viz/rps2_firstpass.json")
    a = p.parse_args()
    G = defaultdict(list)
    order = []
    for f in a.files:
        for line in open(f):
            r = json.loads(line)
            if r.get("protocol") != "sweep" or r["rule"] != "RPS2":
                continue
            nm = name_of(r["w"])
            if nm not in order:
                order.append(nm)
            G[(nm, r["L"], r["alpha"])].append(r)
    out = {"late_fraction": a.late, "points": []}
    for nm in order:
        any_r = next(v[0] for k, v in G.items() if k[0] == nm)
        pt = {"name": nm, "w": any_r["w"], "init": any_r["init"], "tau_max": any_r["tau_max"], "L": {}}
        Ls = sorted({k[1] for k in G if k[0] == nm})
        print(f"\n=== {nm}  w = {tuple(round(x, 4) for x in any_r['w'])}  start {any_r['init']}")
        for L in Ls:
            al = sorted({k[2] for k in G if k[0] == nm and k[1] == L})
            d = {k: [] for k in ("alpha", "n", "surv", "chi", "chi_surv", "rho", "sA", "sB", "sC", "R_lz77", "R_ctx4", "abs_tau")}
            for x in al:
                g = G[(nm, L, x)]
                alive = [r for r in g if r["absorbed_step"] is None]
                chi = np.mean([late_mean(r, "chi", a.late) for r in g])
                rho = np.mean([late_mean(r, "rho", a.late) for r in g])
                sh = [np.mean([late_mean(r, "rho_" + s, a.late) for r in g]) / rho if rho > 0 else np.nan for s in "ABC"]
                Rs = {}
                for est in ("lz77", "ctx4"):
                    v = []
                    for r in g:
                        f = r.get("final") or (r["frames"][-1] if r["frames"] else None)
                        if f and "K_shuf" in f and est in f["K_shuf"]:
                            v.append(f["K"][est] / f["K_shuf"][est])
                    Rs[est] = float(np.mean(v)) if v else np.nan
                ta = [r["absorbed_tau"] for r in g if r["absorbed_tau"]]
                d["alpha"].append(x)
                d["n"].append(len(g))
                d["surv"].append(len(alive) / len(g))
                d["chi"].append(chi)
                d["chi_surv"].append(float(np.mean([late_mean(r, "chi", a.late) for r in alive])) if alive else np.nan)
                d["rho"].append(rho)
                for s, v in zip("ABC", sh):
                    d["s" + s].append(v)
                d["R_lz77"].append(Rs["lz77"])
                d["R_ctx4"].append(Rs["ctx4"])
                d["abs_tau"].append(float(np.median(ta)) if ta else np.nan)
            A_, S_ = np.array(d["alpha"]), np.array(d["surv"])
            frozen = A_[S_ == 0]
            part = A_[(S_ > 0) & (S_ < 1)]
            cross = [round(float(A_[i] + (0.5 - S_[i]) * (A_[i + 1] - A_[i]) / (S_[i + 1] - S_[i])), 3)
                     for i in range(len(A_) - 1) if (S_[i] - 0.5) * (S_[i + 1] - 0.5) < 0]
            d["frozen_alphas"] = frozen.tolist()
            d["survival_half_crossings"] = cross
            pt["L"][str(L)] = d
            fz = f"{frozen.min():.2f}–{frozen.max():.2f} ({len(frozen)} values)" if len(frozen) else "none"
            print(f"  L={L}: all runs frozen at alpha {fz}; partly frozen at {[round(float(x), 2) for x in part]}; "
                  f"survival = 1/2 crossings {cross}; chi max {np.nanmax(d['chi']):.3f} at alpha {A_[np.nanargmax(d['chi'])]:.2f}")
        L0 = str(max(Ls))
        d = pt["L"][L0]
        sel = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1.0]
        idx = [int(np.argmin(np.abs(np.array(d["alpha"]) - s))) for s in sel]
        print(f"  L={L0}  alpha: " + " ".join(f"{d['alpha'][i]:>6.2f}" for i in idx))
        for k, f in (("surv", "{:6.2f}"), ("chi", "{:6.4f}"), ("rho", "{:6.3f}"), ("R_ctx4", "{:6.3f}")):
            print(f"  {k:>12}: " + " ".join(f.format(d[k][i]) for i in idx))
        print("   A : B : C  : " + " ".join("/".join(f"{d['s' + s][i]:.2f}"[1:] if np.isfinite(d['s' + s][i]) else " - " for s in "ABC") for i in idx))
        out["points"].append(pt)

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (float, np.floating)):
            return None if not np.isfinite(o) else round(float(o), 5)
        if isinstance(o, np.integer):
            return int(o)
        return o
    json.dump(clean(out), open(a.out, "w"), separators=(",", ":"))
    print("\n->", a.out)


if __name__ == "__main__":
    main()
