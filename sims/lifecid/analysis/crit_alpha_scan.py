"""Locate the absorbing-state critical alpha of an alpha scan (v5sweep files a<alpha>.jsonl, act_series every 10 steps).
Per alpha: end-state active-block fraction rho_b (seed mean +- s.e.), share of runs halted (frozen / quiet / one species),
seed-mean activity a(t) = changed cells per cell and step (0 after a halt), its late log-log slope over [t0, t1] with a
bootstrap over seeds, and the spread of halting times. The critical alpha is where the slope crosses -delta
(directed percolation in 2D: delta = 0.451), found by linear interpolation of the bootstrap medians; its interval comes
from the bootstrap draws. usage: python crit_alpha_scan.py <dir> [t0 t1] [--json out]
"""
import glob
import json
import sys

import numpy as np

D = sys.argv[1]
nums = [a for a in sys.argv[2:] if not a.startswith("--")]
T0, T1 = (float(nums[0]), float(nums[1])) if len(nums) >= 2 else (1000.0, 5000.0)
OUT = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else None
DELTA = 0.451
rng = np.random.default_rng(7)
rows = []
for fn in sorted(glob.glob(f"{D}/a*.jsonl")):
    rs = [json.loads(line) for line in open(fn)]
    if not rs:
        continue
    a, L = rs[0]["alpha"], rs[0]["L"]
    n_pts = max(len(r["act_series"]["changed"]) for r in rs)
    A = np.zeros((len(rs), n_pts))
    halt, rb = [], []
    for i, r in enumerate(rs):
        ch = np.array(r["act_series"]["changed"], float) / L**2
        A[i, :len(ch)] = ch
        h = next((r[k] for k in ("absorbed_step", "mono_step", "settled_step") if r[k] is not None), None)
        halt.append(h)
        rb.append(sorted(r["frames"], key=lambda f: f["t"])[-1].get("rho_b", 0.0) if h is None else 0.0)
    t = (np.arange(n_pts) + 1) * r["act_series"]["every"]
    w = (t >= T0) & (t <= T1)

    def slope(idx):
        m = A[idx].mean(0)[w]
        ok = m > 0
        return np.polyfit(np.log(t[w][ok]), np.log(m[ok]), 1)[0] if ok.sum() > 5 else np.nan

    boots = np.array([slope(rng.integers(0, len(rs), len(rs))) for _ in range(400)])
    hs = np.array([h for h in halt if h is not None], float)
    rows.append(dict(alpha=a, n=len(rs), rho_b=float(np.mean(rb)), rho_b_se=float(np.std(rb) / np.sqrt(len(rb))),
                     halted=float(np.mean([h is not None for h in halt])), slope=float(slope(np.arange(len(rs)))),
                     slope_lo=float(np.nanpercentile(boots, 16)), slope_hi=float(np.nanpercentile(boots, 84)), boots=boots,
                     t_halt_med=float(np.median(hs)) if len(hs) else None, t_halt_iqr=float(np.subtract(*np.percentile(hs, [75, 25]))) if len(hs) > 3 else None,
                     act_end=float(A[:, -1].mean()), act_curve=A.mean(0)[::10].round(6).tolist(), t_curve=t[::10].tolist()))
rows.sort(key=lambda x: x["alpha"])
print(f"window t = {T0:.0f}-{T1:.0f} steps; DP delta = {DELTA}")
for x in rows:
    print(f"a {x['alpha']:.3f} n {x['n']:3d} rho_b {x['rho_b']:.3f}±{x['rho_b_se']:.3f} halted {x['halted']:.2f} "
          f"slope {x['slope']:+.3f} [{x['slope_lo']:+.3f},{x['slope_hi']:+.3f}] act_end {x['act_end']:.4f} "
          f"t_halt med {x['t_halt_med']} iqr {x['t_halt_iqr']}")


def crossing(sl):
    al = np.array([x["alpha"] for x in rows])
    for k in range(len(al) - 1):
        a0, a1, s0, s1 = al[k], al[k + 1], sl[k], sl[k + 1]
        if np.isfinite(s0) and np.isfinite(s1) and (s0 + DELTA) * (s1 + DELTA) <= 0 and s0 != s1:
            return a0 + (-DELTA - s0) * (a1 - a0) / (s1 - s0)
    return np.nan


ac = crossing([x["slope"] for x in rows])
draws = np.array([crossing([x["boots"][j] for x in rows]) for j in range(400)])
draws = draws[np.isfinite(draws)]
ci = (np.percentile(draws, 2.5), np.percentile(draws, 97.5)) if len(draws) > 20 else (np.nan, np.nan)
print(f"\nslope = -{DELTA} at alpha_c = {ac:.4f}  (95% bootstrap {ci[0]:.4f}-{ci[1]:.4f}, {len(draws)}/400 draws cross)")
if OUT:
    for x in rows:
        x.pop("boots")
    json.dump(dict(rows=rows, alpha_c=ac, ci=ci, window=[T0, T1], delta=DELTA), open(OUT, "w"))
