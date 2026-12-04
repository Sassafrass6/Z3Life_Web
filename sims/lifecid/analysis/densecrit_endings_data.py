"""How the whole-triangle runs ended, per alpha (dense windows runs/v74/sweep_dense_crit.jsonl plus alpha 0.85 and 1.0
from runs/v74/sweep_all2.jsonl): share frozen/settled, one species left, still mixed at the cap, and the mean end gas
area (phase.active_frac) of the still-mixed runs. usage: python densecrit_endings_data.py out.json"""
import collections, json, sys
import numpy as np
rows = collections.defaultdict(list)
for fn, keep in [("runs/v74/sweep_dense_crit.jsonl", None), ("runs/v74/sweep_all2.jsonl", {0.85, 1.0})]:
    for line in open(fn):
        r = json.loads(line); a = round(r["alpha"], 3)
        if keep and a not in keep: continue
        fro = r["absorbed_step"] is not None or r["settled_step"] is not None
        mono = r["mono_step"] is not None and not fro
        rows[a].append(("froze" if fro else "mono" if mono else "mixed", 0 if fro or mono else float((r.get("phase") or {}).get("active_frac", 0))))
out = {}
for a in sorted(rows):
    R = rows[a]; n = len(R); c = collections.Counter(k for k, _ in R); g = [v for k, v in R if k == "mixed"]
    out[a] = dict(n=n, froze=c["froze"] / n, mono=c["mono"] / n, mixed=c["mixed"] / n, gas_mixed=float(np.mean(g)))
    print(f"{a:.3f} froze {c['froze']/n:.0%} mono {c['mono']/n:.0%} mixed {c['mixed']/n:.0%} gas/mixed run {np.mean(g):.3f}")
json.dump({str(k): v for k, v in out.items()}, open(sys.argv[1], "w"))
