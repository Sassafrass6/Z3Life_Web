"""Alpha sweep at w = (0.1180, 0.1341, 0.7480) (configs/crit_end2_sweep.sh): per alpha, how runs ended, steady activity
(mean of the last 5000 steps, 0 after a halt), end active area rho_b, phase census of the last frame (Y = A gas, B gas,
R = C gas, G solid; analysis/phase_census.py) and how many of the four phases are present (> 0.5% of blocks).
usage: python end2_sweep.py [dir] [--json out]"""
import glob, json, re, sys
from collections import Counter
import numpy as np
sys.path.insert(0, "analysis")
from phase_census import census  # noqa: E402

D = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else "D:/TriLife/runs/crit/end2"
K = ["Y gas", "B gas", "R gas", "G solid"]
out = {}
for fn in sorted(glob.glob(f"{D}/a*.jsonl"), key=lambda f: float(re.search(r"a([\d.]+)\.jsonl$", f).group(1))):
    rs = [json.loads(l) for l in open(fn)]
    if not rs:
        continue
    a, L = rs[0]["alpha"], rs[0]["L"]
    halts = Counter(next((k.split("_")[0] for k in ("absorbed_step", "mono_step", "settled_step") if r[k] is not None), "cap") for r in rs)
    st, rb, cen, nph, labs, tend = [], [], [], [], Counter(), []
    for r in rs:
        ch = np.array(r["act_series"]["changed"], float) / L**2
        h = next((r[k] for k in ("absorbed_step", "mono_step", "settled_step") if r[k] is not None), None)
        st.append(0.0 if h is not None else ch[-500:].mean()); tend.append(h if h is not None else r["n_steps"])
        fr = sorted([f for f in r["frames"] if "map" in f], key=lambda f: f["t"])[-1]
        rb.append(fr.get("rho_b", 0) if h is None else 0.0)
        c = census(fr["map"]); cen.append([c[k][0] for k in K]); nph.append(sum(c[k][0] > 0.005 for k in K))
        labs[r["phase"]["label"]] += 1
    cen = np.array(cen)
    out[a] = dict(n=len(rs), halts=dict(halts), act=float(np.mean(st)), act_se=float(np.std(st) / np.sqrt(len(st))), rho_b=float(np.mean(rb)),
                  census=dict(zip(K, cen.mean(0).round(4).tolist())), n_phases=float(np.mean(nph)), n_phases_dist=dict(Counter(nph)),
                  t_end_median=float(np.median(tend)), top_labels=labs.most_common(3))
    o = out[a]
    print(f"a {a:<6} halts {o['halts']}  act {o['act']:.4f}  rho_b {o['rho_b']:.3f}  phases {o['n_phases']:.2f} {o['n_phases_dist']}  "
          + " ".join(f"{k[0]}:{v:.3f}" for k, v in o["census"].items()) + f"  | {o['top_labels'][0][0]} x{o['top_labels'][0][1]}")
if "--json" in sys.argv:
    json.dump({str(k): v for k, v in out.items()}, open(sys.argv[sys.argv.index("--json") + 1], "w"))
