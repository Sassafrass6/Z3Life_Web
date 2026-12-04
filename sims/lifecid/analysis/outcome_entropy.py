"""Outcome uncertainty across seeds on the v7.4 alpha 0.70 dense triangle (step 1 of the chaos programme).

Per grid point w, the final phase class of every run (folded as in interior_map.py; latest stage wins):
  p_k = n_k / n, plug-in entropy H = -sum p log2 p, Miller-Madow H_MM = H + (K_obs - 1) / (2 n ln 2),
  95% bootstrap interval of H (resampling seeds), modal share.
Done twice: all runs, and halted runs only (runs still moving at their last cap are a snapshot, not an outcome).
Seeds mix the starting grid and the update noise, so H measures outcome uncertainty, not chaos by itself.

Boundaries: along each of the three lattice directions, wherever the modal class changes between neighbouring
points (a -> b), fit p_a(x) = 1 / (1 + exp((x - x0) / s)) over a window of +-6 points (binomial weights) ->
centre x0 and width s (grid steps of 0.01). s << 1 means sharper than the grid resolves. Also the distance of x0
to the nearest birth-vote tie line (w_i = w_j or w_i = 2 w_j).

usage: python outcome_entropy.py [--png out.png] [--json out.json]
"""
import collections
import json
import sys

import numpy as np
from scipy.optimize import curve_fit

sys.path.insert(0, "analysis")
from interior_map import CLASSES, STAGES, fold  # noqa: E402

rng = np.random.default_rng(0)


def load():
    last = {}
    for fn in STAGES:
        try:
            fh = open(fn)
        except FileNotFoundError:
            continue
        isd = fn.endswith("dense070.jsonl")
        for line in fh:
            r = json.loads(line)
            if r.get("schedule") or r["L"] != 256:
                continue
            lab = r["phase"]["label"]
            if r.get("caged") and "enclosed" not in lab:
                lab = lab.replace(" with ", " enclosed in ")
            moving = r["mono_step"] is None and r["settled_step"] is None and r["absorbed_step"] is None
            x = r["final_rho"]
            fams = "".join(f for f, v in zip("ABC", (x[0] + x[5], x[1] + x[4], x[2] + x[3])) if v > 0) or "-"
            last[(tuple(round(x, 2) for x in r["w"]), r["seed"], isd)] = (fold(lab), moving, fams)
    pts, dense = collections.defaultdict(list), collections.defaultdict(list)
    for (w, s, isd), v in last.items():
        (dense if isd else pts)[w].append(v)
    for w, v in dense.items():
        if w not in pts:
            pts[w] = v
    return pts


def ent(labels):
    n = len(labels)
    if n == 0:
        return np.nan, np.nan, np.nan, (np.nan, np.nan)
    c = np.array(list(collections.Counter(labels).values()), float)
    p = c / n
    H = -(p * np.log2(p)).sum()
    Hmm = H + (len(c) - 1) / (2 * n * np.log(2))
    lab = np.array(labels)
    bs = []
    for _ in range(200):
        s = lab[rng.integers(0, n, n)]
        q = np.array(list(collections.Counter(s).values()), float) / n
        bs.append(-(q * np.log2(q)).sum())
    return H, Hmm, p.max(), tuple(np.percentile(bs, [2.5, 97.5]))


def tie_dist(w):
    d = []
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            if i < j:
                d.append(abs(w[i] - w[j]) / np.sqrt(2))
            d.append(abs(w[i] - 2 * w[j]) / np.sqrt(5))
    return min(d)


def main():
    pts = load()
    rows = {}
    for w, v in pts.items():
        allc = [c for c, _, _ in v]
        halt = [c for c, m, _ in v if not m]
        famc = [f for _, _, f in v]
        famh = [f for _, m, f in v if not m]
        rows[w] = dict(n=len(v), n_halt=len(halt), mov=sum(m for _, m, _ in v), fam=ent(famc), famh=ent(famh),
                       all=ent(allc), halt=ent(halt), mode=collections.Counter(allc).most_common(1)[0][0],
                       p=collections.Counter(allc))
    W16 = [w for w, r in rows.items() if r["n"] >= 16]
    inter = [w for w in W16 if min(w) > 0]
    print(f"points {len(rows)}; with >=16 seeds {len(W16)} (interior {len(inter)})")
    for key in ("all", "halt", "fam", "famh"):
        H = np.array([rows[w][key][1] for w in inter])
        H = H[np.isfinite(H)]
        print(f"  [{key:4s}] Miller-Madow H over 16-seed interior points: mean {H.mean():.3f} bits, "
              f"H=0 at {np.mean(H < 0.05):.0%}, H>0.5 at {np.mean(H > 0.5):.0%}, H>1 at {np.mean(H > 1):.0%}")
    # how much of the uncertainty is the still-moving snapshots?
    hm = np.array([rows[w]["mov"] / rows[w]["n"] for w in inter])
    Ha = np.array([rows[w]["all"][1] for w in inter])
    print(f"  corr(H_all, moving fraction) = {np.corrcoef(Ha, hm)[0, 1]:.2f}; "
          f"points with H>0.5 and no moving runs: {np.sum((Ha > 0.5) & (hm == 0))}")

    # ---- boundaries along the three lattice directions
    N = 100
    idx = {tuple(int(round(x * N)) for x in w): w for w in rows}
    dirs = [((1, -1, 0)), ((0, 1, -1)), ((1, 0, -1))]
    sig = lambda x, x0, s: 1 / (1 + np.exp((x - x0) / s))
    fits = []
    for d in dirs:
        d = np.array(d)
        seen = set()
        for k in idx:
            k = np.array(k)
            # walk to the start of the line through k along d
            while tuple(k - d) in idx:
                k = k - d
            if tuple(k) in seen:
                continue
            line = []
            while tuple(k) in idx:
                line.append(tuple(k)); seen.add(tuple(k)); k = k + d
            for i in range(len(line) - 1):
                ra, rb = rows[idx[line[i]]], rows[idx[line[i + 1]]]
                a, b = ra["mode"], rb["mode"]
                if a == b:
                    continue
                win = line[max(0, i - 5): i + 7]
                x = np.arange(len(win)) - (min(i, 5) + 0.5)
                pa = np.array([rows[idx[q]]["p"][a] / rows[idx[q]]["n"] for q in win])
                n = np.array([rows[idx[q]]["n"] for q in win])
                try:
                    (x0, s), _ = curve_fit(sig, x, pa, p0=(0, 0.5), sigma=1 / np.sqrt(n), bounds=([-3, 0.02], [3, 10]))
                except Exception:
                    continue
                wc = np.array(line[i]) / N + (0.5 + x0) * d / N
                fits.append(dict(a=a, b=b, s=float(s), x0=float(x0), w=wc.round(4).tolist(), tie=tie_dist(wc),
                                 n_min=int(n.min()), interior=bool(min(idx[line[i]]) > 0 and min(idx[line[i + 1]]) > 0)))
    F = [f for f in fits if f["interior"] and f["n_min"] >= 16]
    s = np.array([f["s"] for f in F])
    print(f"\nboundary crossings (interior, 16 seeds on the window): {len(F)}; width s in grid steps: "
          f"median {np.median(s):.2f}, <0.3 (sharp) {np.mean(s < 0.3):.0%}, >1 {np.mean(s > 1):.0%}, at the 10-step bound (no clean step) {np.mean(s > 9.9):.0%}")
    td = np.array([f["tie"] for f in F])
    print(f"  distance of the boundary to the nearest vote tie: median {np.median(td):.4f}; within 0.005: {np.mean(td < 0.005):.0%}"
          f" (random points: {np.mean([tie_dist(np.array(w)) < 0.005 for w in inter]):.0%})")
    pair = collections.defaultdict(list)
    for f in F:
        pair[tuple(sorted((f["a"], f["b"])))].append(f)
    print("\n  by class pair (crossings, median width, share on a tie):")
    for k, v in sorted(pair.items(), key=lambda kv: -len(kv[1]))[:16]:
        print(f"    {k[0]:14s} | {k[1]:14s} {len(v):4d}  s={np.median([f['s'] for f in v]):.2f}  "
              f"on tie {np.mean([f['tie'] < 0.005 for f in v]):.0%}")

    if "--json" in sys.argv:
        out = dict(points=[[*w, r["n"], r["mov"], r["mode"], *[None if not np.isfinite(x) else round(float(x), 3) for x in
                            (r["all"][1], r["halt"][1], r["all"][3][0], r["all"][3][1])]] for w, r in rows.items()],
                   cols="wA wB wC n moving mode H_MM_all H_MM_halted H_lo H_hi".split(), boundaries=fits)
        json.dump(out, open(sys.argv[sys.argv.index("--json") + 1], "w"))
    if "--png" in sys.argv:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import RegularPolygon
        PA, PB, PC = np.array([0.5, 0.866]), np.array([0, 0.]), np.array([1, 0.])
        P = lambda w: w[0] * PA + w[1] * PB + w[2] * PC
        fig, axs = plt.subplots(1, 3, figsize=(17, 5.6), dpi=150)
        cm = plt.get_cmap("viridis")
        titles = ["Phase-class entropy, all runs (bits)", "Entropy of surviving families, halted runs", "Boundary widths s (grid steps)"]
        for a, key in zip(axs[:2], ("all", "famh")):
            for w, r in rows.items():
                if r["n"] < 16 or min(w) == 0:
                    continue
                h = r[key][1]
                c = "#dddddd" if not np.isfinite(h) else cm(min(h, 2) / 2)
                a.add_patch(RegularPolygon(P(w), 6, radius=0.0059, facecolor=c, edgecolor="none"))
        for w in rows:
            if rows[w]["n"] < 16 and min(w) > 0:
                for a in axs[:2]:
                    a.add_patch(RegularPolygon(P(w), 6, radius=0.0059, facecolor="#f4f4f4", edgecolor="none"))
        for f in F:
            axs[2].plot(*P(np.array(f["w"])), "o", ms=2.2, color=cm(min(f["s"], 3) / 3))
        for a, t in zip(axs, titles):
            a.plot(*np.array([PA, PB, PC, PA]).T, color="#222", lw=0.7)
            a.set_aspect("equal"); a.axis("off"); a.set_title(t, fontsize=11)
            a.text(*PA + [0, 0.03], "A", ha="center"); a.text(*PB - [0.03, 0.02], "B"); a.text(*PC + [0.01, -0.02], "C")
        for a, vmax in zip(axs, (2, 2, 3)):
            sm = plt.cm.ScalarMappable(cmap=cm, norm=plt.Normalize(0, vmax))
            fig.colorbar(sm, ax=a, fraction=0.035, pad=0.01)
        fig.text(0.01, 0.01, "Light grey: points whose two 4000-step seeds both halted (not rerun with 16 seeds). "
                 "Halted-only entropy is blank where every run was still moving.", fontsize=8, color="#555")
        fig.tight_layout()
        fig.savefig(sys.argv[sys.argv.index("--png") + 1])


if __name__ == "__main__":
    main()
