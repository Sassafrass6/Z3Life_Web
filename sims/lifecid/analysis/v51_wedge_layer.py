"""Add the 15k-step wedge rerun (runs/v51/wedge15k.jsonl) to the dense map data as extra layers.
Run after analysis/v5_sweep.py has written viz/v51dense/v5_sweep.json.
  python analysis/v51_wedge_layer.py
Layers (only at the 70 rerun points, others null):
  w15_crystal  fraction of the 32 runs that crystallised (settled) within 15000 steps
  w15_late     fraction of runs that crystallised after 8000 steps (missed by the 8000-step cap)
  w15_minor    fraction of runs still active at 15000 steps with all three families alive (could still crystallise)
"""
import json
from collections import defaultdict
import numpy as np

p = "viz/v51dense/v5_sweep.json"
D = json.load(open(p))
key = lambda w: tuple(round(x, 6) for x in w)
idx = {key(w): i for i, w in enumerate(D["points"])}
R = defaultdict(list)
for line in open("runs/v51/wedge15k.jsonl"):
    r = json.loads(line)
    st = r["settled_step"] if r["settled_step"] is not None else r["absorbed_step"]
    x = r["final_rho"]
    fam = [x[0] + x[5], x[1] + x[4], x[2] + x[3]]
    R[key(r["w"])].append((st, sum(f > 0 for f in fam)))
a = str(D["alphas"][0])
n = len(D["points"])
lay = {k: [None] * n for k in ("w15_crystal", "w15_late", "w15_minor")}
miss = 0
for w, runs in R.items():
    i = idx.get(w)
    if i is None:
        miss += 1
        continue
    m = len(runs)
    lay["w15_crystal"][i] = sum(s is not None for s, _ in runs) / m
    lay["w15_late"][i] = sum(s is not None and s > 8000 for s, _ in runs) / m
    lay["w15_minor"][i] = sum(s is None and nf == 3 for s, nf in runs) / m
for k, v in lay.items():
    D["layers"][k] = {a: v}
json.dump(D, open(p, "w"), separators=(",", ":"))
print(f"added {len(R) - miss} points ({miss} not on the map)")
