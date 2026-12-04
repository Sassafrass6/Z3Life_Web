"""v7.3 dense map at alpha = 0.58: add the loose-stop rerun (runs/v73/dense058_loose.jsonl) to the dense map data.
The runs still moving at 25000 steps under the strict rule were rerun with --settle-frac 0.001 (stop once at most
0.1% of cells differ between states 100 steps apart). Run after analysis/v73_dense25k.py.
  python analysis/v73_dense_loose.py
Layers (all 5151 points; runs that stopped under the strict rule keep their ending):
  xL_moving   fraction of the 2 seeds still moving at 25000 steps under the loose rule
  xL_quiet    fraction stopped by the loose rule only (a few cells still changing)
  xL_stop     stop step of the loose-rule stoppers (mean over those seeds), else null
Writes runs/v73/still_moving_loose.tsv (same columns as still_moving_25k.tsv).
"""
import json
from collections import defaultdict

import numpy as np

p = "viz/v73dense/v5_sweep.json"
D = json.load(open(p))
key = lambda w: tuple(round(x, 6) for x in w)
idx = {key(w): i for i, w in enumerate(D["points"])}


def moving(r):
    return r["mono_step"] is None and r["settled_step"] is None and r["absorbed_step"] is None


strict = {}
for f in ("runs/v73/dense058.jsonl", "runs/v73/dense058_25k.jsonl"):
    for line in open(f):
        r = json.loads(line)
        strict[(key(r["w"]), r["seed"])] = r
loose = {}
for line in open("runs/v73/dense058_loose.jsonl"):
    r = json.loads(line)
    k = (key(r["w"]), r["seed"])
    assert moving(strict[k]), k
    loose[k] = r

P = defaultdict(list)
rows = []
ends = defaultdict(int)
for k, r in strict.items():
    if k in loose:
        q = loose[k]
        if moving(q):
            e, st = "moving", None
            x = q["final_rho"]
            fam = "".join(f for f, v in zip("ABC", (x[0] + x[5], x[1] + x[4], x[2] + x[3])) if v > 0)
            rows.append((k[0], k[1], x, fam, q["act"][-1]))
        elif q["mono_step"] is not None:
            e, st = "mono", q["mono_step"]
        elif q["settled_step"] is not None:
            e, st = "quiet", q["settled_step"]
        else:
            e, st = "frozen", q["absorbed_step"]
        ends[e] += 1
    else:
        e, st = "stopped", None
    P[k[0]].append((e, st))

n = len(D["points"])
lay = {k: [None] * n for k in ("xL_moving", "xL_quiet", "xL_stop")}
for w, v in P.items():
    i = idx[w]
    m = len(v)
    lay["xL_moving"][i] = sum(e == "moving" for e, _ in v) / m
    lay["xL_quiet"][i] = sum(e == "quiet" for e, _ in v) / m
    st = [s for e, s in v if e == "quiet"]
    lay["xL_stop"][i] = float(np.mean(st)) if st else None
a = str(D["alphas"][0])
for k, v in lay.items():
    D["layers"][k] = {a: v}
json.dump(D, open(p, "w"), separators=(",", ":"))

rows.sort()
with open("runs/v73/still_moving_loose.tsv", "w") as f:
    f.write("w_A\tw_B\tw_C\tseed\tA\tB\tC\tO\tP\tG\tfamilies\tactivity\n")
    for w, s, x, fam, ac in rows:
        f.write("\t".join(f"{v:.2f}" for v in w) + f"\t{s}\t" + "\t".join(f"{v:.4f}" for v in x[:6]) + f"\t{fam}\t{ac:.5f}\n")

print(f"loose rerun {len(loose)} runs: " + ", ".join(f"{k} {v}" for k, v in sorted(ends.items())))
W = np.array([r[0] for r in rows])
ACT = np.array([r[4] for r in rows])
print(f"still moving at 25k (loose rule): {len(rows)} runs at {len(set(r[0] for r in rows))} points; "
      f"both seeds at {sum(1 for v in P.values() if all(e == 'moving' for e, _ in v))} points")
if len(W):
    liq = W[:, 1] > 1 / 3
    for name, sel in (("w_B > 1/3", liq), ("w_B <= 1/3", ~liq)):
        if sel.any():
            a = ACT[sel]
            print(f"  {name}: {sel.sum()} runs, mean w {W[sel].mean(0).round(3)}, activity <1e-3 {(a < 1e-3).sum()}, "
                  f"1e-3..0.01 {((a >= 1e-3) & (a < 0.01)).sum()}, >=0.01 {(a >= 0.01).sum()}")
    fams = defaultdict(int)
    for r in rows:
        fams[r[3]] += 1
    print("  families alive:", dict(fams))
q = [s for v in P.values() for e, s in v if e == "quiet"]
if q:
    print(f"loose-rule stops: median step {np.median(q):.0f}, 10% by {np.percentile(q, 10):.0f}, 90% by {np.percentile(q, 90):.0f}")
