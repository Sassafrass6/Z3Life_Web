"""B corner of the A-B edge: the threshold line w_A,c(alpha) where adding A re-activates frozen pure-B Life.
  python analysis/ab_corner.py [runs/ab_corner/firstpass.jsonl] [--tmin 1000 --tmax 10000]
Per (alpha, L): w_A where half the runs survive to tau_max, and the sign change in w_A of the late-time
drift of delta_eff = -dln chi/dln tau (chi averaged over all runs, absorbed = 0). Writes viz/ab_corner.json."""
import argparse, json, sys
from collections import defaultdict
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
import lcanalysis as A

p = argparse.ArgumentParser()
p.add_argument("file", nargs="?", default="runs/ab_corner/firstpass.jsonl")
p.add_argument("--tmin", type=float, default=1000)
p.add_argument("--tmax", type=float, default=10000)
a = p.parse_args()
G = defaultdict(list)
for l in open(a.file):
    r = json.loads(l)
    G[(round(r["w"][0], 4), r["alpha"], r["L"])].append(r)
was = sorted({k[0] for k in G}); als = sorted({k[1] for k in G}); Ls = sorted({k[2] for k in G})
out = {"w_A": was, "alphas": als, "Ls": Ls, "window": [a.tmin, a.tmax], "grid": {}, "line": {}}
for L in Ls:
    surv = np.array([[np.mean([r["absorbed_step"] is None for r in G[(w, al, L)]]) for w in was] for al in als])
    chi = np.zeros_like(surv); drift = np.full_like(surv, np.nan)
    for i, al in enumerate(als):
        for j, w in enumerate(was):
            t, c, _ = A.decay_curves(G[(w, al, L)])
            m = t >= 0.5 * G[(w, al, L)][0]["tau_max"]
            chi[i, j] = np.nanmean(c[m])
            d = -A.local_slope(t, c)
            drift[i, j] = A.drift(t, d, a.tmin, a.tmax)
    out["grid"][str(L)] = {"surv": surv.round(3).tolist(), "chi": np.nan_to_num(chi).round(5).tolist(),
                           "drift": [[None if not np.isfinite(x) else round(float(x), 4) for x in row] for row in drift]}
    rows = []
    for i, al in enumerate(als):
        s = surv[i]
        hs = [was[j] + (0.5 - s[j]) * (was[j + 1] - was[j]) / (s[j + 1] - s[j]) for j in range(len(was) - 1) if (s[j] - 0.5) * (s[j + 1] - 0.5) < 0]
        dc = A.zero_crossings(was, drift[i])
        rows.append({"alpha": al, "wc_survival": hs, "wc_drift": dc})
    out["line"][str(L)] = rows
print("alpha  | w_A,c from survival = 1/2 (L=256 ; 512) | from drift sign change (L=256 ; 512)")
for i, al in enumerate(als):
    f = lambda v: ",".join(f"{x:.3f}" for x in v) or "-"
    r = [out["line"][str(L)][i] for L in Ls]
    print(f"{al:.3f}  | {f(r[0]['wc_survival']):>14s} ; {f(r[-1]['wc_survival']):<14s} | {f(r[0]['wc_drift']):>20s} ; {f(r[-1]['wc_drift'])}")
Path("viz/ab_corner.json").write_text(json.dumps(out, separators=(",", ":")))
