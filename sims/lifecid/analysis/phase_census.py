"""Phase census of every classified frame (runs made with lifecid v5sweep --frame-maps).

The block map (8x8 blocks; upper case = active block, lower case = static, letter = dominant live type) is folded
into phases:
  Y gas  = active A        B gas = active B or P       R gas = active C or O
  G solid = static G       other static = static A/B/C/O/P (ash, other crystals)      empty = '.'
  (active G blocks, the eroding faces of G crystal, are kept apart as 'G front')
Per frame and phase: area fraction phi, number of domains (8-connected on the torus), largest domain as a fraction
of the board, and whether a domain spans (touches every block row or every block column).
A phase has "emerged" when phi stays finite as L grows and its largest domain spans; trapped pockets stay finite
in size, so their largest-domain fraction falls like 1/L^2.

usage: python phase_census.py runs.jsonl [more.jsonl ...] [--json out.json]
"""
import json
import sys
from collections import defaultdict

import numpy as np
from scipy import ndimage as nd

PH = ["Y gas", "B gas", "R gas", "G solid", "G front", "other static", "empty"]
FOLD = {"A": 0, "B": 1, "P": 1, "C": 2, "O": 2, "g": 3, "G": 4, "a": 5, "b": 5, "c": 5, "o": 5, "p": 5, ".": 6}
S8 = np.ones((3, 3), int)


def wrap_label(m):
    """8-connected labels on a torus: label the plain grid, then merge labels across the two seams."""
    lab, n = nd.label(m, structure=S8)
    if n == 0:
        return lab, 0
    par = list(range(n + 1))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    nb = m.shape[0]
    for i in range(nb):
        for di in (-1, 0, 1):
            j = (i + di) % nb
            for a, b in ((lab[i, -1], lab[j, 0]), (lab[-1, i], lab[0, j])):
                if a and b:
                    ra, rb = f(a), f(b)
                    if ra != rb:
                        par[max(ra, rb)] = min(ra, rb)
    roots = np.array([f(x) for x in range(n + 1)])
    lab = roots[lab]
    u = np.unique(lab[lab > 0])
    return lab, len(u)


def census(mp):
    nb = int(round(len(mp) ** 0.5))
    a = np.array([FOLD.get(c, 5) for c in mp]).reshape(nb, nb)
    out = {}
    for k, name in enumerate(PH):
        m = a == k
        phi = m.mean()
        if phi == 0:
            out[name] = (0.0, 0, 0.0, False)
            continue
        lab, n = wrap_label(m)
        sizes = np.bincount(lab.ravel())[1:]
        big = sizes.argmax() + 1 if sizes.size else 0
        sizes = sizes[sizes > 0]
        span = False
        if big:
            mb = lab == big
            span = bool(mb.any(1).all() or mb.any(0).all())
        out[name] = (float(phi), int(n), float(sizes.max() / m.size), span)
    return out


def main():
    files = [a for a in sys.argv[1:] if a.endswith(".jsonl")]
    res = []
    for fn in files:
        for line in open(fn):
            r = json.loads(line)
            fr = sorted([f for f in r["frames"] if "map" in f], key=lambda f: f["t"])
            rec = dict(w=r["w"], seed=r["seed"], L=r["L"], n_steps=r["n_steps"],
                       halt=next((r[k] for k in ("mono_step", "settled_step", "absorbed_step") if r[k] is not None), None),
                       frames=[dict(t=f["t"], label=f.get("label"), c=census(f["map"])) for f in fr])
            res.append(rec)
    by = defaultdict(list)
    for r in res:
        by[(tuple(round(x, 4) for x in r["w"]), r["L"])].append(r)
    for (w, L), rs in sorted(by.items()):
        print(f"\nw={w} L={L}: {len(rs)} runs, halted {sum(r['halt'] is not None for r in rs)} (median step "
              f"{np.median([r['halt'] for r in rs if r['halt']]) if any(r['halt'] for r in rs) else '-'})")
        ts = sorted({f["t"] for r in rs for f in r["frames"]})
        for t in ts[::max(1, len(ts) // 12)] + [ts[-1]]:
            row = []
            for name in PH[:5]:
                v = [f["c"][name] for r in rs for f in r["frames"] if f["t"] == t]
                if not v:
                    continue
                phi = np.mean([x[0] for x in v]); lg = np.mean([x[2] for x in v]); sp = np.mean([x[3] for x in v])
                row.append(f"{name.split()[0]}:{phi:5.3f}/{lg:5.3f}/{sp:3.1f}")
            labs = [f["label"] for r in rs for f in r["frames"] if f["t"] == t]
            print(f"  t={t:6d}  " + "  ".join(row) + f"   e.g. {labs[0] if labs else ''}")
    if "--json" in sys.argv:
        json.dump(res, open(sys.argv[sys.argv.index("--json") + 1], "w"))


if __name__ == "__main__":
    main()
