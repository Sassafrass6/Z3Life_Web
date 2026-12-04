"""v7.3 dense map at alpha = 0.58: merge the 25k-step rerun (runs/v73/dense058_25k.jsonl) of the runs that were
still moving at the 4000-step cap into the dense map data (viz/v73dense/v5_sweep.json) as extra layers, and
list the runs still moving at 25000 steps.
Run after analysis/v5_sweep.py has written viz/v73dense/v5_sweep.json.
  python analysis/v73_dense25k.py
Layers (all 5151 points; runs that stopped before 4000 steps keep their original ending):
  x25_moving   fraction of the 2 seeds still moving at 25000 steps
  x25_frozen   fraction frozen or motionless (no change over 100 steps) by 25000 steps
  x25_mono     fraction left with a single species by 25000 steps
  x25_act      final activity (fraction of cells changing per step) of the seeds still moving at 25000, else null
  x25_stop     stop step of the reruns that stopped between 4000 and 25000 (mean over those seeds), else null
Writes runs/v73/still_moving_25k.tsv: w_A, w_B, w_C, seed, final densities A B C O P G, families alive, final activity.
"""
import json
from collections import defaultdict

import numpy as np

p = "viz/v73dense/v5_sweep.json"
D = json.load(open(p))
key = lambda w: tuple(round(x, 6) for x in w)
idx = {key(w): i for i, w in enumerate(D["points"])}


def ending(r):
    if r["mono_step"] is not None:
        return "mono", r["mono_step"]
    if r["settled_step"] is not None:
        return "frozen", r["settled_step"]
    if r["absorbed_step"] is not None:
        return "frozen", r["absorbed_step"]
    return "moving", None


runs = {}
for line in open("runs/v73/dense058.jsonl"):
    r = json.loads(line)
    runs[(key(r["w"]), r["seed"])] = (r, False)
redo = 0
for line in open("runs/v73/dense058_25k.jsonl"):
    r = json.loads(line)
    k = (key(r["w"]), r["seed"])
    assert k in runs and ending(runs[k][0])[0] == "moving", k
    runs[k] = (r, True)
    redo += 1

n = len(D["points"])
P = defaultdict(list)
moving = []
for (w, s), (r, re) in runs.items():
    e, st = ending(r)
    P[w].append((e, st if re else None))
    if e == "moving":
        x = r["final_rho"]
        fam = "".join(f for f, v in zip("ABC", (x[0] + x[5], x[1] + x[4], x[2] + x[3])) if v > 0)
        moving.append((w, s, x, fam, r["act"][-1]))

act_at = defaultdict(list)
for m in moving:
    act_at[m[0]].append(m[4])
lay = {k: [None] * n for k in ("x25_moving", "x25_frozen", "x25_mono", "x25_act", "x25_stop")}
for w, v in P.items():
    i = idx[w]
    m = len(v)
    lay["x25_moving"][i] = sum(e == "moving" for e, _ in v) / m
    lay["x25_frozen"][i] = sum(e == "frozen" for e, _ in v) / m
    lay["x25_mono"][i] = sum(e == "mono" for e, _ in v) / m
    acts = act_at.get(w, [])
    lay["x25_act"][i] = float(np.mean(acts)) if acts else None
    late = [st for e, st in v if st is not None]
    lay["x25_stop"][i] = float(np.mean(late)) if late else None
a = str(D["alphas"][0])
for k, v in lay.items():
    D["layers"][k] = {a: v}
json.dump(D, open(p, "w"), separators=(",", ":"))

moving.sort()
with open("runs/v73/still_moving_25k.tsv", "w") as f:
    f.write("w_A\tw_B\tw_C\tseed\tA\tB\tC\tO\tP\tG\tfamilies\tactivity\n")
    for w, s, x, fam, ac in moving:
        f.write("\t".join(f"{v:.2f}" for v in w) + f"\t{s}\t" + "\t".join(f"{v:.4f}" for v in x[:6]) + f"\t{fam}\t{ac:.5f}\n")

# summary
ends = defaultdict(int)
for (w, s), (r, re) in runs.items():
    if re:
        ends[ending(r)[0]] += 1
print(f"rerun {redo} runs: " + ", ".join(f"{k} {v}" for k, v in sorted(ends.items())))
W = np.array([m[0] for m in moving])
ACT = np.array([m[4] for m in moving])
print(f"still moving at 25k: {len(moving)} runs at {len(set(m[0] for m in moving))} points")
if len(W):
    liq = W[:, 1] > 1 / 3
    print(f"  w_B > 1/3: {liq.sum()} runs; w_B <= 1/3: {(~liq).sum()} runs, mean w {W[~liq].mean(0).round(3) if (~liq).any() else '-'}")
    fams = defaultdict(int)
    for m in moving:
        fams[m[3]] += 1
    for name, sel in (("w_B > 1/3", liq), ("w_B <= 1/3", ~liq)):
        a = ACT[sel]
        print(f"  {name}: final activity < 1e-3 (a few cells flickering) {(a < 1e-3).sum()}, 1e-3 to 0.01 {((a >= 1e-3) & (a < 0.01)).sum()}, >= 0.01 {(a >= 0.01).sum()}")
    print("  families alive:", dict(fams))
both = sum(1 for v in P.values() if all(e == "moving" for e, _ in v))
print(f"points with both seeds moving at 25k: {both}")
st = [s for v in P.values() for e, s in v if s is not None]
if st:
    print(f"reruns that stopped after 4000 steps: median stop {np.median(st):.0f}, 90% by {np.percentile(st, 90):.0f}")
