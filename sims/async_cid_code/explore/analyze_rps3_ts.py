"""Fluctuations and autocorrelation from the rps3_ts time series.

For each run (measurement window tau 500-1000):
  chi_X   = N var(rho_X)                 susceptibility of species density (X = A, B, C), N = L^2
  chi_act = N var(total activity)        fluctuation of the flip rate ('heat-capacity' analogue)
  chi_cid = N var(CID)                   fluctuation of the CID
  tau_X   = integrated autocorrelation time of rho_X, in units of tau = alpha * steps
            (Sokal automatic window, c = 5); NaN if the series is constant (species extinct)
Seeds at the same (alpha, w) are averaged. Writes rps3_ts_summary.jsonl (one line per point) and
adds the keys to rows so fig_rps3_paths.py can colour by them via rps3_dense_fluct.jsonl.
Usage: python analyze_rps3_ts.py
"""
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

from rps3 import L

N = L * L


def tau_int(x, c=5.0):
    x = np.asarray(x, float) - np.mean(x)
    n = len(x)
    if n < 10 or x.var() == 0:
        return np.nan
    f = np.fft.rfft(x, 2 * n)
    acf = np.fft.irfft(f * np.conj(f))[:n]
    acf /= acf[0]
    tau = 0.5
    for m in range(1, n):
        tau += acf[m]
        if m >= c * tau:
            break
    return tau


rows = [json.loads(l) for l in open("rps3_dense.jsonl")]
out = []
for r in rows:
    d = np.load(Path("rps3_ts") / r["file"])
    a = float(d["alpha"])
    rho, act, cid = d["rho"].astype(float), d["act"].astype(float), d["cid"]
    for i, X in enumerate("ABC"):
        r[f"chi_{X}"] = N * rho[:, i].var()
        r[f"tau_{X}"] = tau_int(rho[:, i]) * a          # steps -> tau
    r["chi_act"] = N * act[:, 3].var()
    r["tau_act"] = tau_int(act[:, 3]) * a
    r["chi_cid"] = N * cid.var()
    r["window_tau"] = len(rho) * a
    out.append(r)
with open("rps3_dense_fluct.jsonl", "w") as fh:
    for r in out:
        fh.write(json.dumps(r, default=float) + "\n")

g = defaultdict(list)
for r in out:
    g[(r["alpha"], tuple(r["w"]))].append(r)
keys = ["dB", "cid", "chi_B", "tau_B", "chi_act", "tau_act", "chi_cid"]
with open("rps3_ts_summary.jsonl", "w") as fh:
    for (a, w), rs in sorted(g.items()):
        s = {"alpha": a, "w": w, "n": len(rs), "P_ext_B": float(np.mean([1 - x["alive"][1] for x in rs]))}
        for k in keys:
            v = np.array([x[k] for x in rs], float)
            s[k] = float(np.nanmean(v)) if np.isfinite(v).any() else None
            s[k + "_err"] = float(np.nanstd(v, ddof=1) / np.sqrt(np.isfinite(v).sum())) if np.isfinite(v).sum() > 1 else None
        fh.write(json.dumps(s) + "\n")
print(len(out), "runs,", len(g), "points")
