"""Size effects at the ends of the hidden-order line, from the phase census of runs/hidden/ends_L*.jsonl.

Per (end, L), over seeds:
  P(B emerges)  fraction of runs whose B gas covers > 5% of the board at some frame from step 100 on
                (after the C gas has turned to G crystal; the random start has B everywhere)
  t_B           first step with B gas > 1% (median over runs where it happens)
  n_B / area    number of separate B-gas domains per 10^4 blocks at the first frame with B > 0.1% (nucleation density)
  phi plateau   mean phase fractions over the frames from step 5000 on (runs still going)
  Y pockets     Y-gas domains per 10^4 blocks and their mean size in blocks over the same frames
                (traps: size independent of L; a phase: largest domain grows with L)
  4-phase       fraction of frames in which Y, B, R gas and G solid each cover > 0.5% of the board
usage: python hidden_size.py D:/TriLife/runs/hidden/ends_L*.jsonl
"""
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, "analysis")
from phase_census import FOLD, census, wrap_label  # noqa: E402
import json


def ydomains(mp):
    nb = int(round(len(mp) ** 0.5))
    a = np.array([FOLD.get(c, 5) for c in mp]).reshape(nb, nb)
    lab, n = wrap_label(a == 0)
    s = np.bincount(lab.ravel())[1:]
    s = s[s > 0]
    return n, (s.mean() if n else 0.0), (s.max() if n else 0), nb * nb


rows = defaultdict(list)
for fn in sys.argv[1:]:
    for line in open(fn):
        r = json.loads(line)
        fr = sorted([f for f in r["frames"] if "map" in f], key=lambda f: f["t"])
        cs = [(f["t"], census(f["map"]), f["map"]) for f in fr]
        end = "end 1 (p_B 0.05)" if r["w"][1] < 0.08 else "end 2 (p_B 0.18)"
        rows[(end, r["L"])].append((r, cs))

print(f"{'':18s}{'L':>5s}{'runs':>5s}{'P(B)':>7s}{'t_B':>7s}{'nB/1e4':>8s}   plateau phi (Y B R G)        Y pockets: n/1e4, mean, max blocks   4-phase frames")
for (end, L), v in sorted(rows.items()):
    em = [any(c["B gas"][0] > 0.05 for t, c, _ in cs if t >= 100) for _, cs in v]
    tb = [next((t for t, c, _ in cs if t >= 100 and c["B gas"][0] > 0.01), None) for _, cs in v]
    tb = [t for t in tb if t is not None]
    nuc = []
    for _, cs in v:
        f = next(((t, c) for t, c, _ in cs if t >= 100 and c["B gas"][0] > 0.001), None)
        if f:
            nuc.append(f[1]["B gas"][1] / (L / 8) ** 2 * 1e4)
    late = [(c, mp) for _, cs in v for t, c, mp in cs if t >= 5000]
    ph = [np.mean([c[k][0] for c, _ in late]) if late else np.nan for k in ("Y gas", "B gas", "R gas", "G solid")]
    yd = [ydomains(mp) for _, mp in late]
    yn = np.mean([d[0] / d[3] * 1e4 for d in yd]) if yd else np.nan
    ym = np.mean([d[1] for d in yd if d[0]]) if any(d[0] for d in yd) else 0
    yx = np.mean([d[2] for d in yd]) if yd else 0
    four = [all(c[k][0] > 0.005 for k in ("Y gas", "B gas", "R gas", "G solid")) for _, cs in v for _, c, _ in cs if _ >= 200] if False else \
           [all(c[k][0] > 0.005 for k in ("Y gas", "B gas", "R gas", "G solid")) for _, cs in v for t, c, _ in cs if t >= 200]
    print(f"{end:18s}{L:5d}{len(v):5d}{np.mean(em):7.2f}{(np.median(tb) if tb else float('nan')):7.0f}"
          f"{(np.median(nuc) if nuc else 0):8.2f}   {' '.join(f'{x:5.3f}' for x in ph)}      {yn:6.1f} {ym:6.1f} {yx:6.1f}        {np.mean(four) if four else 0:.2f}")
