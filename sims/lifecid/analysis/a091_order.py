"""Order of the alpha = 0.91 transition at five crossings (configs/rps2_a091_crossings.sh).

  python analysis/a091_order.py [--tmin 1000 --tmax 10000]    -> viz/a091_crossings.json + summary

For each crossing X1..X5 (paths from the frozen to the active side, coordinate u = signed distance from the
map's boundary point, negative = frozen side):
  * per L (dense start): fraction of runs active at tau = 2e4; final-state chi (all runs, and survivors);
    u_c from the first sign change (frozen -> active) of the late drift of delta_eff;
    onset width = u-distance over which survival rises from 0.1 to 0.9;
  * continuity: beta from chi_survivors = A (u - u_c)^beta over 0 < u - u_c <= 0.03 (largest L);
    jump ratio J = chi just above u_c / chi at the far active end (a finite jump keeps J large as L grows);
  * metastability (L = 512): dense vs sparse start, shift between their survival = 1/2 points and the
    largest difference of survivor chi where both survive.
"""
import argparse
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lcanalysis as A  # noqa: E402


def half_cross(u, s, level=0.5):
    for i in range(len(u) - 1):
        if (s[i] - level) * (s[i + 1] - level) < 0 or s[i] == level:
            return float(u[i] + (level - s[i]) * (u[i + 1] - u[i]) / (s[i + 1] - s[i])) if s[i + 1] != s[i] else float(u[i])
    return None


def profile(rows, tmin, tmax):
    G = defaultdict(list)
    for r in rows:
        G[(round(r["u"], 6), r["L"])].append(r)
    out = {}
    for L in sorted({k[1] for k in G}):
        us = sorted({k[0] for k in G if k[1] == L})
        d = {"u": us, "surv": [], "chi": [], "chi_surv": [], "drift": [], "delta_eff": []}
        for u in us:
            g = G[(u, L)]
            t, chi, _ = A.decay_curves(g)
            m = t >= 0.5 * g[0]["tau_max"]
            d["surv"].append(float(np.mean([r["absorbed_step"] is None for r in g])))
            d["chi"].append(float(np.nanmean(chi[m])))
            sv = [np.nanmean(np.array([np.nan if x is None else x for x in r["chi"]], float)[m]) for r in g if r["absorbed_step"] is None]
            d["chi_surv"].append(float(np.mean(sv)) if sv else None)
            de = -A.local_slope(t, chi)
            d["drift"].append(A.drift(t, de, tmin, tmax))
            mm = (t >= tmin) & (t <= tmax) & np.isfinite(de)
            d["delta_eff"].append(float(np.nanmean(de[mm])) if mm.any() else None)
        dr = np.array([np.nan if x is None else x for x in d["drift"]])
        uc = None
        for i in range(len(us) - 1):
            if dr[i] > 0 and dr[i + 1] <= 0:
                uc = float(us[i] + dr[i] * (us[i + 1] - us[i]) / (dr[i] - dr[i + 1]))
                break
        s = np.array(d["surv"])
        d["u_c_drift"] = uc
        d["u_half"] = half_cross(np.array(us), s)
        lo, hi = half_cross(np.array(us), s, 0.1), half_cross(np.array(us), s, 0.9)
        d["onset_width"] = (hi - lo) if (lo is not None and hi is not None) else None
        out[str(L)] = d
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tmin", type=float, default=1000)
    p.add_argument("--tmax", type=float, default=10000)
    a = p.parse_args()
    C = json.load(open("runs/a091/crossings.json"))
    res = {"alpha": 0.91, "contour": C["contour_survival_half"], "crossings": []}
    for c in C["crossings"]:
        p0, f0, a0 = map(np.array, (c["point"], c["frozen_end"], c["active_end"]))
        dirn = (a0 - f0) / np.linalg.norm(a0 - f0)
        rec = {**c}
        for kind in ("dense", "sparse"):
            fn = Path(f"runs/a091/{c['id']}_{kind}.jsonl")
            if not fn.exists():
                continue
            rows = [json.loads(l) for l in open(fn)]
            for r in rows:
                r["u"] = float((np.array(r["w"]) - p0) @ dirn)
            rec[kind] = profile(rows, a.tmin, a.tmax)
        if "dense" not in rec:
            res["crossings"].append(rec)
            continue
        Ls = sorted(rec["dense"], key=int)
        big = rec["dense"][Ls[-1]]
        uc = big["u_c_drift"] if big["u_c_drift"] is not None else big["u_half"]
        rec["u_c"] = uc
        if uc is not None:
            u = np.array(big["u"]); cs = np.array([np.nan if x is None else x for x in big["chi_surv"]])
            m = (u > uc) & (u - uc <= 0.03) & np.isfinite(cs) & (cs > 0)
            rec["beta"] = float(np.polyfit(np.log(u[m] - uc), np.log(cs[m]), 1)[0]) if m.sum() >= 3 else None
            rec["jump_ratio"] = {}
            for L in Ls:
                dL = rec["dense"][L]; uu = np.array(dL["u"]); cc = np.array([np.nan if x is None else x for x in dL["chi_surv"]])
                k = np.nonzero((uu > uc) & np.isfinite(cc))[0]
                rec["jump_ratio"][L] = float(cc[k[0]] / np.nanmax(cc)) if len(k) else None
        if "sparse" in rec and "512" in rec["dense"]:
            ds, sp = rec["dense"]["512"], rec["sparse"]["512"]
            rec["sparse_shift"] = (sp["u_half"] - ds["u_half"]) if (sp["u_half"] is not None and ds["u_half"] is not None) else None
            diffs = [abs(x - y) for x, y in zip(ds["chi_surv"], sp["chi_surv"]) if x is not None and y is not None]
            rec["sparse_chi_maxdiff"] = max(diffs) if diffs else None
        res["crossings"].append(rec)
        f = lambda v, n=4: "-" if v is None else f"{v:.{n}f}"
        print(f"\n{c['id']} at w = {c['point']}" + (f"  ({c['note']})" if c.get("note") else ""))
        for L in Ls:
            d = rec["dense"][L]
            print(f"  L={L:>4}: u_c (drift) {f(d['u_c_drift'])}  survival 1/2 at {f(d['u_half'])}  onset width {f(d['onset_width'])}  jump ratio {f(rec.get('jump_ratio', {}).get(L), 3)}")
        print(f"  beta (L={Ls[-1]}, u - u_c <= 0.03): {f(rec.get('beta'), 3)}   (2+1 DP 0.58)")
        if "sparse_shift" in rec:
            print(f"  sparse vs dense start (L=512): survival-1/2 shift {f(rec['sparse_shift'])}, largest survivor-chi difference {f(rec['sparse_chi_maxdiff'])}")

    def clean(o):
        if isinstance(o, dict):
            return {str(k): clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (float, np.floating)):
            return None if not np.isfinite(o) else round(float(o), 6)
        return o
    Path("viz/a091_crossings.json").write_text(json.dumps(clean(res), separators=(",", ":")))
    print("\n-> viz/a091_crossings.json")


if __name__ == "__main__":
    main()
