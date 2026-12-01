"""Domain-growth exponent n (l ~ t^n, l ~ 1/w) three ways, per model:
  1. from wall density directly
  2. from raw CID (naive: treat CID as if it were proportional to 1/l)
  3. from CID converted back to wall density with a calibration curve
     log w = poly3(log CID) fitted on the OTHER three models (leave-one-out)
Fits on L = 1024 inside the size-safe window (1/w <= L/10, t >= t_min);
'late' = upper half of that window in log t. Scatter from the individual
L = 512 runs (each in its own safe window, 1/w <= 51).
"""
import json
import numpy as np

runs = [json.loads(l) for l in open("coarsen_results.jsonl")]
bg = {r["L"]: r for r in runs if r["model"] == "background"}
MODELS = ["glauber", "anneal", "kawasaki", "voter"]
T_MIN = {"glauber": 10, "kawasaki": 50, "voter": 10, "anneal": 10}


def series(r):
    t = np.array(r["t"], float)
    w, c = np.array(r["walls"]), np.array(r["cid"])
    if r["model"] in ("glauber", "kawasaki"):
        w, c = w - bg[r["L"]]["walls"], c - bg[r["L"]]["cid"]
    return t, w, c


def slope(t, y):
    return -np.polyfit(np.log(t), np.log(y), 1)[0]


big = {m: series(next(r for r in runs if r["model"] == m and r["L"] == 1024)) for m in MODELS}
cal = {}
for m in MODELS:
    xs = np.concatenate([np.log(big[o][2]) for o in MODELS if o != m])
    ys = np.concatenate([np.log(big[o][1]) for o in MODELS if o != m])
    cal[m] = (np.polyfit(xs, ys, 3), xs.min(), xs.max())


def exps(m, t, w, c, Lsize):
    win = (t >= T_MIN[m]) & (1 / w <= Lsize / 10)
    tw = t[win]
    late = win & (t >= np.sqrt(tw.min() * tw.max()))
    p, lo, hi = cal[m]
    w_cid = np.exp(np.polyval(p, np.clip(np.log(c), lo, hi)))
    out = {}
    for name, y in [("walls", w), ("cid_raw", c), ("cid_calibrated", w_cid)]:
        out[name] = (slope(t[win], y[win]), slope(t[late], y[late]) if late.sum() >= 3 else np.nan)
    in_range = np.mean((np.log(c[win]) >= lo) & (np.log(c[win]) <= hi))
    return out, (tw.min(), tw.max()), in_range


table = {}
for m in MODELS:
    t, w, c = big[m]
    e, win, cov = exps(m, t, w, c, 1024)
    small = []
    for r in [r for r in runs if r["model"] == m and r["L"] == 512]:
        small.append(exps(m, *series(r), 512)[0])
    scat = {k: float(np.std([s[k][0] for s in small] + [e[k][0]], ddof=1)) for k in e}
    table[m] = {"window": win, "calib_coverage": cov, **{k: {"full": v[0], "late": v[1], "scatter": scat[k]}
                                                         for k, v in e.items()}}

theory = {"glauber": "1/2", "anneal": "1/2", "kawasaki": "1/3 (asymptotic)", "voter": "0 (logarithmic)"}
print(f"{'model':9s} {'window':>11s} | {'n from walls':>20s} | {'n from raw CID':>20s} | {'n from calibrated CID':>22s} | theory")
for m in MODELS:
    T = table[m]
    f = lambda k: f"{T[k]['full']:.3f}±{T[k]['scatter']:.3f} ({T[k]['late']:.3f})"
    print(f"{m:9s} {T['window'][0]:4.0f}–{T['window'][1]:<6.0f} | {f('walls'):>20s} | {f('cid_raw'):>20s} | "
          f"{f('cid_calibrated'):>22s} | {theory[m]}   [calib covers {T['calib_coverage']:.0%}]")
json.dump(table, open("growth_exponents.json", "w"), indent=1, default=float)
