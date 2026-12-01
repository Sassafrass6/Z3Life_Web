"""Single patch in a frozen block field (lifecid inject): survival, size and spread against time.

  python analysis/inject.py runs/inject/*.jsonl      -> viz/inject.json + printed summary

Per setting: P(tau) = fraction of runs still active; N(tau) = mean active cells of surviving runs;
R2(tau) = mean squared distance of active cells from the injection point (surviving runs, cell-weighted);
local slope of R2 against tau (2 = ballistic, 1 = diffusive, < 1 = trapped), measured where >= 20 runs
survive; fraction of the original blocks still in place (surviving runs).
"""
import json
import sys
from pathlib import Path

import numpy as np


def main():
    files = sys.argv[1:] or sorted(str(p) for p in Path("runs/inject").glob("*.jsonl"))
    out = []
    for f in files:
        for line in open(f):
            r = json.loads(line)
            t = np.array(r["tau"]); alive = np.array(r["alive"], float); n = np.array(r["cells_sum"], float)
            P = alive / r["runs"]
            N = np.where(alive > 0, n / np.maximum(alive, 1), np.nan)
            R2 = np.where(n > 0, np.array(r["d2_sum"]) / np.maximum(n, 1), np.nan)
            B = np.where(alive > 0, np.array(r["blocks_intact_sum"]) / np.maximum(alive, 1), np.nan)
            ok = (alive >= 20) & np.isfinite(R2) & (R2 > 0)
            lt, lr = np.log(t), np.log(np.where(ok, R2, np.nan))
            slope = np.full(len(t), np.nan)
            idx = np.nonzero(ok)[0]
            for i in range(len(idx)):
                j = [k for k in idx if abs(lt[k] - lt[idx[i]]) <= 0.35]
                if len(j) >= 3:
                    slope[idx[i]] = np.polyfit(lt[j], lr[j], 1)[0]
            label = "real frozen background" if r.get("background") else f"{r['blocks_per_1000']:g} blocks / 1000"
            rec = {"file": f, "w": r["w"], "alpha": r["alpha"], "L": r["L"], "label": label, "blocks": r["blocks_per_1000"],
                   "blocks_initial": r["blocks_initial_mean"], "runs": r["runs"], "died": r["died"], "escaped": r["escaped"],
                   "escape_tau": r["escape_tau_mean"], "tau": t.tolist(), "P": P.tolist(),
                   "N": [None if not np.isfinite(x) else float(x) for x in N], "R2": [None if not np.isfinite(x) else float(x) for x in R2],
                   "slope": [None if not np.isfinite(x) else float(x) for x in slope], "intact": [None if not np.isfinite(x) else float(x) for x in B]}
            out.append(rec)
            sh = [x for x in (2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000)]
            ii = [int(np.argmin(abs(t - x))) for x in sh]
            print(f"\nw = {[round(x, 3) for x in r['w']]}, alpha {r['alpha']}, L {r['L']}, {label} (initial {r['blocks_initial_mean']:.0f} blocks): "
                  f"{r['died']} of {r['runs']} died, {r['escaped']} reached the edge" + (f" at tau ~ {r['escape_tau_mean']:.0f}" if r["escaped"] else ""))
            print("   tau     " + " ".join(f"{t[i]:7.0f}" for i in ii))
            print("   P       " + " ".join(f"{P[i]:7.3f}" for i in ii))
            print("   N       " + " ".join(f"{N[i]:7.0f}" if np.isfinite(N[i]) else "      -" for i in ii))
            print("   R2      " + " ".join(f"{R2[i]:7.0f}" if np.isfinite(R2[i]) else "      -" for i in ii))
            print("   slope   " + " ".join(f"{slope[i]:7.2f}" if np.isfinite(slope[i]) else "      -" for i in ii))
            print("   intact  " + " ".join(f"{B[i]:7.2f}" if np.isfinite(B[i]) else "      -" for i in ii))
    Path("viz/inject.json").write_text(json.dumps(out))
    print("\n-> viz/inject.json")


if __name__ == "__main__":
    main()
