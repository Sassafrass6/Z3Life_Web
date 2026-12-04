"""Y/B Ising gas, step 1: summarise the weight search (configs/yb_ising_search.sh). Per weight point (8 seeds):
how runs ended (one species left = mono, with the winner; settled; still both at the cap), median step of the end,
the order parameter m = (Y+G - B-P)/(Y+G+B+P) at steps 1k, 3k and at the end, and the minority half-life: fit
log(minority count) against step over the stretch where the minority is between 50% and 2% of its value at step 1k.
Metastable candidate = both colours alive long (late end or cap), minority decaying slowly (long half-life), and
the end not decided the same way in every seed.
usage: python yb_search.py runs.jsonl [--json out]"""
import json, sys
from collections import defaultdict, Counter
import numpy as np
by = defaultdict(list)
for line in open(sys.argv[1]):
    r = json.loads(line); by[tuple(round(x, 4) for x in r["w"])].append(r)
out = []
for w, rs in sorted(by.items(), key=lambda kv: (kv[0][2], kv[0][0] / kv[0][1])):
    ends, steps, m1, m3, me, hl = Counter(), [], [], [], [], []
    for r in rs:
        tb = r["tau_edges"][1:] if "tau_edges" in r else None
        F = lambda k: np.array([np.nan if v is None else v for v in r[k]], float)   # None = bin after the run stopped
        Y = F("rho_A") + F("rho_G"); B = F("rho_B") + F("rho_P")
        t = np.array(r["tau_edges"][1:]) / r["alpha"]
        n = min(len(Y), len(t)); Y, B, t = Y[:n], B[:n], t[:n]
        ok = np.isfinite(Y + B) & ((Y + B) > 0)
        m = np.where(ok, (Y - B) / np.where(ok, Y + B, 1), np.nan)
        h = next(((k.split("_")[0], r[k]) for k in ("mono_step", "settled_step", "absorbed_step") if r[k] is not None), ("cap", r["n_steps"]))
        win = ""
        if h[0] == "mono":
            win = "Y" if Y[ok][-1] > B[ok][-1] else "B"
        ends[h[0] + win] += 1; steps.append(h[1])
        m1.append(np.interp(1000, t[ok], m[ok])); m3.append(np.interp(3000, t[ok], m[ok]) if t[ok][-1] >= 3000 else m[ok][-1]); me.append(m[ok][-1])
        mino = np.minimum(Y, B); i1 = np.searchsorted(t, 1000)
        if i1 < n and mino[i1] > 0:
            sel = (t >= 1000) & (mino < 0.5 * mino[i1]) & (mino > 0.02 * mino[i1])
            sel |= (t >= 1000) & (mino <= 0.5 * mino[i1]) & (mino > 0)
            if sel.sum() >= 4:
                k = np.polyfit(t[sel], np.log(mino[sel]), 1)[0]
                hl.append(np.log(2) / -k if k < 0 else np.inf)
    o = dict(w=w, ratio=round(w[0] / w[1], 2), wR=w[2], ends=dict(ends), step_med=float(np.median(steps)), m1k=float(np.mean(m1)),
             m3k=float(np.mean(m3)), m_end=float(np.mean(me)), m_end_abs=float(np.mean(np.abs(me))), half_life=float(np.median(hl)) if hl else None)
    out.append(o)
    print(f"wR {w[2]:.1f} Y/B {o['ratio']:.1f}  ends {dict(ends)}  end step med {o['step_med']:6.0f}  m 1k {o['m1k']:+.2f} 3k {o['m3k']:+.2f} end {o['m_end']:+.2f}  "
          f"minority half-life {o['half_life'] if o['half_life'] is None else round(o['half_life'])}")
if "--json" in sys.argv:
    json.dump(out, open(sys.argv[sys.argv.index("--json") + 1], "w"), indent=1)
