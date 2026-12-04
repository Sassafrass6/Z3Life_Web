"""Check user-chosen boundary segments on the alpha = 0.59 v5.1 map (dense + fill + many-seed runs).
For points along each segment, take the nearest map point and print: settled fraction, dominant family,
product type shares, live density, median settle step, and the vote lines crossed.
  python analysis/v51_cuts_check.py
"""
import json
from collections import defaultdict
import numpy as np

SEGS = {
    "SS1": ((0.66, 0.06, 0.28), (0.59, 0.06, 0.35)),
    "SS2": ((0.33, 0.07, 0.60), (0.29, 0.08, 0.63)),
    "SS3": ((0.07, 0.64, 0.29), (0.07, 0.60, 0.33)),
    "LS1": ((0.58, 0.32, 0.10), (0.62, 0.28, 0.10)),
    "LL1": ((0.50, 0.47, 0.03), (0.47, 0.50, 0.03)),
}
R = defaultdict(list)
for f in ("runs/v51/dense059.jsonl", "runs/v51/fill059.jsonl", "runs/v51/var059.jsonl"):
    for line in open(f):
        r = json.loads(line)
        st = r["settled_step"] if r["settled_step"] is not None else r["absorbed_step"]
        R[tuple(round(x, 4) for x in r["w"])].append((st, np.array(r["final_rho"])))
P = np.array(list(R))


def vote_lines(w):
    out = []
    n = "ABC"
    for i in range(3):
        for j in range(3):
            if i != j:
                for k in (1, 2):
                    if k == 1 and j < i:
                        continue
                    out.append((f"w{n[i]}={'' if k == 1 else '2'}w{n[j]}", w[i] - k * w[j]))
    return out


def summary(p):
    g = R[p]
    sett = np.mean([s is not None for s, _ in g])
    rho = np.mean([x for _, x in g], 0)
    fam = np.array([rho[0] + rho[5], rho[1] + rho[4], rho[2] + rho[3]])
    prod = rho[3:]
    st = [s for s, _ in g if s is not None]
    return sett, "ABC"[fam.argmax()], fam / max(fam.sum(), 1e-9), prod, rho.sum(), (np.median(st) if st else None), len(g)


for name, (a, b) in SEGS.items():
    a, b = np.array(a), np.array(b)
    print(f"\n{name}: {tuple(a)} -> {tuple(b)}  length (euclid) {np.linalg.norm(b - a):.4f}")
    prev = None
    for t in np.linspace(-0.25, 1.25, 31):
        w = a + t * (b - a)
        p = tuple(P[np.abs(P - w).sum(1).argmin()])
        if p == prev:
            continue
        prev = p
        s, dom, fam, prod, live, med, n = summary(p)
        vl = [nm for nm, d in vote_lines(p) if abs(d) < 0.006]
        print(f"  t={t:+.2f} w=({p[0]:.4f},{p[1]:.4f},{p[2]:.4f}) n={n:2d} settled {s:.2f} dom {dom} fam {np.round(fam,2)} prod O,P,G {np.round(prod,3)} live {live:.3f} med_step {med} {' '.join(vl)}")
