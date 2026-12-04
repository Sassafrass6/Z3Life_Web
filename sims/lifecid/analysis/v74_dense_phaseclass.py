"""Add the folded phase-class layers of analysis/interior_map.py to the v7.4 alpha 0.70 dense-map page.
Run after analysis/v74_dense_page.py (which rewrites the page and its data from scratch):
  python analysis/v74_dense_phaseclass.py
-> viz/v74dense/v5_sweep.json gains layers ph_class (modal class over the seeds) and ph_class_agree (its share);
   viz/v74dense/dense070.html gains their definitions and opens with ph_class on the left."""
import collections
import json
import sys
from pathlib import Path

sys.path.insert(0, "analysis")
from interior_map import CLASSES, load  # noqa: E402

OD = Path("viz/v74dense")
D = json.load(open(OD / "v5_sweep.json"))
pts = {tuple(round(x, 2) for x in w): v for w, v in load().items()}
cls, agree = [], []
for w in D["points"]:
    v = pts.get(tuple(round(x, 2) for x in w))
    if not v:
        cls.append(None); agree.append(None); continue
    k, n = collections.Counter(v).most_common(1)[0]
    cls.append(k); agree.append(round(n / len(v), 3))
a = str(D["alphas"][0])
D["layers"]["ph_class"] = {a: cls}
D["layers"]["ph_class_agree"] = {a: agree}
json.dump(D, open(OD / "v5_sweep.json", "w"), separators=(",", ":"))
print("points with a class:", sum(c is not None for c in cls), "of", len(cls), collections.Counter(cls).most_common())

s = (OD / "dense070.html").read_text(encoding="utf-8")
cmap = "{" + ",".join(f'"{k}":"{c}"' for k, (c, _) in CLASSES.items()) + "}"
entry = (' ph_class:["Phase class (mode over seeds)","Final frame of each run folded into one class: a gas alone, a gas caged in '
         'product walls, a gas with open crystal islands, or a crystal named by its products. Each run counts at its latest stage '
         '(16 seeds to 80 000 steps where rerun, else the 2 seeds of the 4000-step map). Runs still moving at 80 000 steps count '
         f'by their last frame.","cat",null,{cmap}],\n'
         ' ph_class_agree:["Phase class: seeds agreeing","Fraction of seeds whose class is the modal one.",[0.3,1]],\n')
anchor = "const LAY={\n"
assert anchor in s
if "ph_class:" not in s:
    s = s.replace(anchor, anchor + entry, 1)
s = s.replace('F=["rho_b","ph_cross"]', 'F=["ph_class","rho_b"]', 1)
(OD / "dense070.html").write_text(s, encoding="utf-8")
