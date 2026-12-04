"""v7.3 dense map at alpha = 0.58: add the 80k-step rerun (runs/v73/dense058_80k.jsonl, loose stop rule) of the runs
still moving at 25000 steps under the loose rule. Run after analysis/v73_dense_loose.py.
Layers (all 5151 points): x80_moving = fraction of the 2 seeds still moving at 80000 steps;
x80_stop = stop step of the reruns that stopped between 25000 and 80000 (mean over those seeds), else null."""
import json
from collections import defaultdict
import numpy as np
p = "viz/v73dense/v5_sweep.json"
D = json.load(open(p))
key = lambda w: tuple(round(x, 6) for x in w)
idx = {key(w): i for i, w in enumerate(D["points"])}
mv, st = defaultdict(int), defaultdict(list)
for line in open("runs/v73/dense058_80k.jsonl"):
    r = json.loads(line)
    s = r["mono_step"] or r["settled_step"] or r["absorbed_step"]
    if s is None:
        mv[key(r["w"])] += 1
    else:
        st[key(r["w"])].append(s)
n = len(D["points"])
lay = {"x80_moving": [0.0] * n, "x80_stop": [None] * n}
for w, c in mv.items():
    lay["x80_moving"][idx[w]] = c / 2
for w, v in st.items():
    lay["x80_stop"][idx[w]] = float(np.mean(v))
a = str(D["alphas"][0])
for k, v in lay.items():
    D["layers"][k] = {a: v}
json.dump(D, open(p, "w"), separators=(",", ":"))
print("moving points", len(mv), "stopping points", len(st))
