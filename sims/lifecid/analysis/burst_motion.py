"""Gas or oscillators? For every run still active at the end, the burst of full frames over its last ~100 steps
(configs/end2_burst.sh) gives the changed-cell sets C_k between consecutive frames. Two numbers per run:
  spread  R = |union of all C_k| / mean |C_k|   (a moving gas keeps touching new cells: R grows with the number of
            intervals; oscillators flip the same cells again and again: R stays near 1-2)
  repeat  = share of changed cells that change in at least half of the intervals (oscillators: high; gas: low)
plus the changed fraction per interval. usage: python burst_motion.py [dir] [--json out]
"""
import glob, json, re, sys
import numpy as np

D = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else "D:/TriLife/runs/crit/end2_burst"
res = {}
for fn in sorted(glob.glob(f"{D}/a*.jsonl"), key=lambda f: float(re.search(r"a([\d.]+)\.jsonl$", f).group(1))):
    a = re.search(r"a([\d.]+)\.jsonl$", fn).group(1)
    rows = []
    for line in open(fn):
        r = json.loads(line)
        if r["settled_step"] or r["absorbed_step"] or r["mono_step"]:
            continue
        L, s, end = r["L"], r["seed"], r["n_steps"]
        files = sorted(((int(re.search(r"_t(\d+)_", p).group(1)), p) for p in glob.glob(f"{D}/frames_a{a}/*_s{s}_t*_L{L}.bin")))
        files = [(t, p) for t, p in files if t >= end - 120]
        if len(files) < 6:
            continue
        X = [np.fromfile(p, np.uint8).reshape(L, L) & 7 for _, p in files]
        C = [X[k] != X[k + 1] for k in range(len(X) - 1)]
        n = np.array([c.sum() for c in C], float)
        if n.mean() == 0:
            continue
        cnt = np.sum(C, axis=0)
        union = (cnt > 0).sum()
        rows.append(dict(seed=s, changed=float(n.mean() / L**2), spread=float(union / n.mean()),
                         repeat=float((cnt >= len(C) / 2).sum() / max(union, 1)), intervals=len(C),
                         dt=float(np.mean(np.diff([t for t, _ in files])))))
    res[a] = rows
    if rows:
        sp = np.array([x["spread"] for x in rows]); rp = np.array([x["repeat"] for x in rows]); ch = np.array([x["changed"] for x in rows])
        print(f"a {a:<6} active runs {len(rows):2d} | changed per interval {ch.mean():.4f} | spread R median {np.median(sp):5.1f} "
              f"(range {sp.min():.1f}-{sp.max():.1f}) | repeat share median {np.median(rp):.2f} | {rows[0]['intervals']} intervals of ~{rows[0]['dt']:.0f} steps")
    else:
        print(f"a {a:<6} no active runs with a burst")
if "--json" in sys.argv:
    json.dump(res, open(sys.argv[sys.argv.index("--json") + 1], "w"))
