"""v7.3, alpha = 0.58: report of the adaptive 16-seed rerun (seeds 2..17) at the 2478 dense-map points that had a
seed still moving at the 4000-step cap. Stages: runs/v73/seeds_s1.jsonl (cap 25000), seeds_s2.jsonl (80000),
seeds_s3.jsonl (150000); a run's result is its last stage. Loose stop rule (<= 0.1% of cells differ between states
100 steps apart), freezing (no cell can change), or a single species left.
  python analysis/v73_seeds_report.py
Writes
  runs/v73/seeds_halt.tsv         one line per run: w, seed, how it halted, steps to halt (empty if still moving)
  runs/v73/seeds_points.tsv       one line per point: halt-time quantiles and fractions halted by 4k/25k/80k/150k
  viz/v73dense/v5_sweep.json      layers s16_* (null at points outside the rerun)
Steps to halt are censored at the last cap: quantiles count still-moving runs as longer than every halted one, and
are reported as null when the quantile falls on a still-moving run.
"""
import json
from collections import Counter, defaultdict
from pathlib import Path

import sys

import numpy as np

# optional: prefix of the stage files, page data to update, alpha (defaults: the v7.3 alpha = 0.58 run)
PRE = sys.argv[1] if len(sys.argv) > 1 else "runs/v73/seeds_"
PAGE = sys.argv[2] if len(sys.argv) > 2 else "viz/v73dense/v5_sweep.json"
ALPHA = float(sys.argv[3]) if len(sys.argv) > 3 else 0.58

CAPS = [4000, 25000, 80000, 150000]
key = lambda w: tuple(round(x, 6) for x in w)


def halt(r):
    for k, f in (("single", "mono_step"), ("quiet", "settled_step"), ("frozen", "absorbed_step")):
        if r[f] is not None:
            return k, r[f]
    return "moving", None


runs = {}
cap_of = {}
for stage, cap in (("s1", 25000), ("s1b", 25000), ("s2", 80000), ("s3", 150000)):  # s1b: rest of stage 1, run later
    p = Path(f"{PRE}{stage}.jsonl")
    if not p.exists():
        continue
    for line in open(p):
        r = json.loads(line)
        runs[(key(r["w"]), r["seed"])] = r
        cap_of[(key(r["w"]), r["seed"])] = cap

P = defaultdict(list)
RB = defaultdict(list)  # order parameter rho_b (active-block fraction) of each run's final frame
with open(f"{PRE}halt.tsv", "w") as f:
    f.write("w_A\tw_B\tw_C\tseed\thalt\tsteps\ttau\tfamilies\n")
    for (w, s), r in sorted(runs.items()):
        k, st = halt(r)
        x = r["final_rho"]
        fam = "".join(c for c, v in zip("ABC", (x[0] + x[5], x[1] + x[4], x[2] + x[3])) if v > 0) or "-"
        P[w].append((k, st, cap_of[(w, s)], fam))
        ph = r.get("phase") or {}
        RB[w].append(ph.get("active_frac"))
        f.write("\t".join(f"{v:.2f}" for v in w) + f"\t{s}\t{k}\t{'' if st is None else st}\t"
                f"{'' if st is None else round(ALPHA * st, 1)}\t{fam}\n")


def cq(v, q):
    """censored quantile: still-moving runs (None) sort last"""
    a = sorted(v, key=lambda x: (x is None, x or 0))
    x = a[min(len(a) - 1, int(np.floor(q * (len(a) - 1) + 0.5)))]
    return x


rows = []
for w, v in P.items():
    steps = [st for _, st, _, _ in v]
    n = len(v)
    by = [sum(st is not None and st <= c for st in steps) / n for c in CAPS]
    kinds = Counter(k for k, _, _, _ in v)
    fams = Counter(fm for _, _, _, fm in v)
    rows.append(dict(w=w, n=n, med=cq(steps, 0.5), p90=cq(steps, 0.9), mx=max((s for s in steps if s is not None), default=None),
                     h4=by[0], h25=by[1], h80=by[2], h150=by[3], moving=kinds["moving"] / n, single=kinds["single"] / n,
                     quiet=kinds["quiet"] / n, frozen=kinds["frozen"] / n, fam=fams.most_common(1)[0][0],
                     fam_share=fams.most_common(1)[0][1] / n, cap=max(c for _, _, c, _ in v),
                     rho_b=(float(np.mean([x for x in RB[w] if x is not None])) if any(x is not None for x in RB[w]) else None),
                     live=(float(np.mean([x >= 0.02 for x in RB[w] if x is not None])) if any(x is not None for x in RB[w]) else None)))
rows.sort(key=lambda r: r["w"])
with open(f"{PRE}points.tsv", "w") as f:
    f.write("w_A\tw_B\tw_C\tseeds\tmedian_steps\tp90_steps\tmax_halt_steps\thalted_by_4k\tby_25k\tby_80k\tby_150k\t"
            "moving_at_cap\tsingle\tquiet\tfrozen\tmodal_families\tmodal_share\tlast_cap\n")
    for r in rows:
        g = lambda x: "" if x is None else str(x)
        f.write("\t".join(f"{v:.2f}" for v in r["w"]) + f"\t{r['n']}\t{g(r['med'])}\t{g(r['p90'])}\t{g(r['mx'])}\t"
                + "\t".join(f"{r[k]:.3f}" for k in ("h4", "h25", "h80", "h150", "moving", "single", "quiet", "frozen"))
                + f"\t{r['fam']}\t{r['fam_share']:.2f}\t{r['cap']}\n")

# layers on the dense page
p = PAGE
D = json.load(open(p))
idx = {key(w): i for i, w in enumerate(D["points"])}
n = len(D["points"])
names = {"s16_med": "med", "s16_p90": "p90", "s16_h4k": "h4", "s16_h25k": "h25", "s16_h80k": "h80", "s16_moving": "moving",
         "s16_single": "single", "s16_quiet": "quiet", "s16_frozen": "frozen", "s16_famshare": "fam_share", "s16_rho_b": "rho_b", "s16_live": "live"}
lay = {k: [None] * n for k in names}
for r in rows:
    i = idx[r["w"]]
    for k, f in names.items():
        lay[k][i] = r[f]
a = str(D["alphas"][0])
for k, v in lay.items():
    D["layers"][k] = {a: v}
json.dump(D, open(p, "w"), separators=(",", ":"))

# summary
allk = Counter(halt(r)[0] for r in runs.values())
st = np.array([halt(r)[1] for r in runs.values() if halt(r)[1] is not None])
print(f"{len(runs)} runs at {len(P)} points: " + ", ".join(f"{k} {v}" for k, v in allk.most_common()))
for k in ("frozen", "quiet", "single"):
    v = np.array([halt(r)[1] for r in runs.values() if halt(r)[0] == k])
    if len(v):
        print(f"  {k:7s} {len(v):6d} runs, steps to halt: 10% {np.percentile(v, 10):.0f}, median {np.median(v):.0f}, "
              f"90% {np.percentile(v, 90):.0f}, 99% {np.percentile(v, 99):.0f}, max {v.max()}")
edges = [0, 1000, 4000, 10000, 25000, 50000, 80000, 120000, 150001]
h = np.histogram(st, edges)[0]
print("  halted runs by steps:", ", ".join(f"{a}-{b}: {c}" for a, b, c in zip(edges, edges[1:], h)), f"| still moving: {allk['moving']}")
print("  points by fraction of the 16 seeds halted:",
      {c: sum(r[k] == 1 for r in rows) for c, k in (("all by 4k", "h4"), ("all by 25k", "h25"), ("all by 80k", "h80"), ("all by 150k", "h150"))})
slow = sorted([r for r in rows if r["moving"] > 0], key=lambda r: -r["moving"])
print(f"  points with seeds still moving at the last cap: {len(slow)}")
for r in slow[:15]:
    print(f"    w={r['w']}: {r['moving'] * 16:.0f}/16 moving, median halt {r['med']}, modal families {r['fam']}")
