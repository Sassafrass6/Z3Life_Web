"""Data for the hidden-order line page: phase fractions against time and size, both ends of the line.
A run that stopped (frozen, quiet or one species) keeps its last frame for all later times (carry-forward), so
averages are over every run, not only the ones still going.
usage: python hidden_page_data.py out.json D:/TriLife/runs/hidden/ends_L*.jsonl
"""
import json
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, "analysis")
from phase_census import census  # noqa: E402

K = ["Y gas", "B gas", "R gas", "G solid"]
GRID = sorted(set(np.unique(np.round(np.geomspace(1, 20001, 60)).astype(int)).tolist()))
runs = defaultdict(list)
for fn in sys.argv[2:]:
    for line in open(fn):
        r = json.loads(line)
        fr = sorted([f for f in r["frames"] if "map" in f], key=lambda f: f["t"])
        cs = [(f["t"], census(f["map"])) for f in fr]
        end = 1 if r["w"][1] < 0.08 else 2
        halt = next((r[k] for k in ("mono_step", "settled_step", "absorbed_step") if r[k] is not None), None)
        runs[(end, r["L"])].append(dict(cs=cs, halt=halt, w=r["w"]))


def at(cs, t):
    """census of the last frame at or before t (carry-forward)"""
    c = None
    for tt, cc in cs:
        if tt <= t:
            c = cc
        else:
            break
    return c


out = dict(w={1: None, 2: None}, series={}, table=[])
for (end, L), v in sorted(runs.items()):
    out["w"][end] = v[0]["w"]
    ser = {k: [] for k in K}
    ser["four"] = []
    for t in GRID:
        cc = [at(r["cs"], t) for r in v]
        cc = [c for c in cc if c]
        for k in K:
            ser[k].append(round(float(np.mean([c[k][0] for c in cc])), 4))
        ser["four"].append(round(float(np.mean([all(c[k][0] > 0.005 for k in K) for c in cc])), 3))
    out["series"][f"{end}|{L}"] = ser
    em = [any(c["B gas"][0] > 0.05 for t, c in r["cs"] if t >= 100) for r in v]
    tb = [next((t for t, c in r["cs"] if t >= 100 and c["B gas"][0] > 0.01), None) for r in v]
    tb = [t for t in tb if t is not None]
    nuc = [next((c["B gas"][1] for t, c in r["cs"] if t >= 100 and c["B gas"][0] > 0.001), None) for r in v]
    nuc = [n / (L / 8) ** 2 * 1e4 for n in nuc if n is not None]
    late = {k: float(np.mean([np.mean([at(r["cs"], t)[k][0] for t in (5000, 10000, 15000, 20000)]) for r in v])) for k in K}
    four = float(np.mean([np.mean([all(at(r["cs"], t)[k][0] > 0.005 for k in K) for t in GRID if t >= 200]) for r in v]))
    four_end = float(np.mean([all(at(r["cs"], 20001)[k][0] > 0.005 for k in K) for r in v]))
    yb = []
    for r in v:
        c = at(r["cs"], 20001)
        yb.append(c["Y gas"][2] * (L / 8) ** 2)   # largest Y domain in blocks
    yn = [at(r["cs"], 20001)["Y gas"][1] / (L / 8) ** 2 * 1e4 for r in v]
    alive = {k: float(np.mean([at(r["cs"], 20001)[k][0] > 0.001 for r in v])) for k in K}
    out["table"].append(dict(end=end, L=L, runs=len(v), stopped=sum(r["halt"] is not None for r in v),
                             pB=float(np.mean(em)), tB=float(np.median(tb)) if tb else None,
                             nuc=float(np.median(nuc)) if nuc else None, late=late, four=four, four_end=four_end,
                             y_dom=float(np.mean(yn)), y_big=float(np.mean(yb)), alive=alive))
    t = out["table"][-1]
    print(f"end {end} L {L:5d} runs {len(v):3d} stopped {t['stopped']:3d} P(B) {t['pB']:.2f} tB {t['tB']} nuc {t['nuc'] and round(t['nuc'],1)} "
          f"late Y {late['Y gas']:.3f} B {late['B gas']:.3f} R {late['R gas']:.3f} G {late['G solid']:.3f} 4ph {four:.2f} 4ph@end {four_end:.2f} "
          f"Ydom/1e4 {t['y_dom']:.1f} Ybig {t['y_big']:.1f} alive@end {' '.join(f'{k[0]}{x:.2f}' for k, x in alive.items())}")
out["t"] = GRID
json.dump(out, open(sys.argv[1], "w"), separators=(",", ":"))
