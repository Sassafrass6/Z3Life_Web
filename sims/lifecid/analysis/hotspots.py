"""G hotspot lifetimes against patch size (Griffiths test) at the TriLife point p = (0.05, 0.05, 1).

Input: full frames (one byte per cell, 6 = G) saved every 1000 steps by configs/crit_hotspots_and_life.sh, and the phase block
maps (8x8 blocks, upper case = active) stored with the same frames in the jsonl.
Per frame: G patches = 8-connected components of the G cells dilated by DIL cells (so a striped labyrinth crystal counts as one
patch); a patch is HOT when an active block lies within HALO cells of it. Patches are followed from frame to frame by overlap of
their G cells. Starting at T0 (after the bulk gas has died), every hot patch is followed until the last frame at which it is hot
(death) or the end of the run (censored).
Output: hot and cold patch counts by size at T0, survival of hot patches against time by size class, and the fit of the mean
lifetime (Kaplan-Meier restricted mean) against size: exponential growth tau ~ exp(s / s0) is the Griffiths signature.
usage: python hotspots.py <runs dir> [T0] [--json out]
"""
import glob
import json
import re
import sys
from collections import defaultdict

import numpy as np
from scipy import ndimage as nd

D = sys.argv[1]
T0 = int(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else 20000
OUT = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else None
DIL, HALO, B = 3, 16, 8
E8 = np.ones((3, 3), bool)


def patches(x, act):
    """labels of G patches (on the torus via padding-free wrap trick: label, then merge labels across the edges)"""
    g = x == 6
    gd = nd.binary_dilation(g, E8, iterations=DIL)
    lab, n = nd.label(gd, E8)
    # merge labels touching across the periodic edges
    par = list(range(n + 1))

    def f(i):
        while par[i] != i:
            par[i] = par[par[i]]
            i = par[i]
        return i
    for a, b in ((lab[0], lab[-1]), (lab[:, 0], lab[:, -1])):
        for u, v in zip(a, b):
            if u and v:
                par[f(u)] = f(v)
    lab = np.array([f(i) for i in range(n + 1)])[lab] if n else lab
    ids = [i for i in np.unique(lab) if i]
    sizes = nd.sum(g, lab, ids) if ids else []
    near = nd.binary_dilation(act, E8, iterations=HALO // 2) if act.any() else act
    hot = nd.maximum(near, lab, ids) if ids else []
    return lab, {i: (int(s), bool(h)) for i, s, h in zip(ids, sizes, hot)}, g


def active_cells(mp, L):
    nb = L // B
    a = np.array([c.isupper() for c in mp], bool).reshape(nb, nb)
    return np.kron(a, np.ones((B, B), bool))


recs = []          # one per hot patch at T0: alpha, seed, size, death (last hot step), censored
cold = []          # sizes of cold patches at T0
for fn in sorted(glob.glob(f"{D}/a*.jsonl")):
    alpha = float(re.search(r"a([\d.]+)\.jsonl$", fn).group(1))
    fdir = f"{D}/frames_a{alpha:.3f}"
    for line in open(fn):
        r = json.loads(line)
        L, seed = r["L"], r["seed"]
        maps = {f["t"]: f["map"] for f in r["frames"] if "map" in f}
        files = {int(re.search(r"_t(\d+)_", p).group(1)): p for p in glob.glob(f"{fdir}/*_s{seed}_t*_L{L}.bin")}
        ts = sorted(t for t in files if t >= T0 and t in maps)
        if not ts or ts[0] > T0 + 1000:
            continue                                   # run stopped before T0: nothing to follow
        frames = {}
        for t in ts:
            x = np.fromfile(files[t], np.uint8).reshape(L, L) & 7
            frames[t] = patches(x, active_cells(maps[t], L))
        lab0, info0, _ = frames[ts[0]]
        cold += [s for s, h in info0.values() if not h and s > 0]
        for pid, (s, h) in info0.items():
            if not h or s == 0:
                continue
            mask = (lab0 == pid)
            last = ts[0]
            for t in ts[1:]:
                lab, info, g = frames[t]
                ov = lab[mask & g]
                ov = ov[ov > 0]
                if not len(ov):
                    break                               # the G patch is gone
                nid = np.bincount(ov).argmax()
                if info[nid][1]:
                    last = t
                mask = lab == nid
            end = ts[-1]
            recs.append(dict(alpha=alpha, seed=seed, size=s, death=last, censored=(last == end and end >= 39000), end=end))
        print(f"a {alpha} seed {seed}: {sum(h for _, h in info0.values())} hot / {len(info0)} patches at t = {ts[0]}", flush=True)

recs_a = defaultdict(list)
for x in recs:
    recs_a[x["alpha"]].append(x)
edges = [1, 30, 100, 300, 1000, 3000, 10 ** 7]
summary = {}
for a, rs in sorted(recs_a.items()):
    print(f"\nalpha {a}: {len(rs)} hot patches at T0 = {T0}, {sum(x['censored'] for x in rs)} still hot at 40,000 steps")
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sub = [x for x in rs if lo <= x["size"] < hi]
        nc = sum(1 for s in cold if lo <= s < hi)
        if not sub:
            continue
        life = np.array([x["death"] - T0 for x in sub], float)
        cens = np.array([x["censored"] for x in sub])
        # restricted mean lifetime (Kaplan-Meier, horizon 40000 - T0) and the share still hot at the end
        tt = np.unique(life[~cens]); S = 1.0; km = []
        for t in tt:
            at = (life >= t).sum(); dd = ((life == t) & ~cens).sum(); S *= 1 - dd / at; km.append((t, S))
        grid = np.linspace(0, 40000 - T0, 201); Sg = np.ones_like(grid)
        for t, s in km:
            Sg[grid >= t] = s
        rmean = float((np.trapezoid if hasattr(np, 'trapezoid') else np.trapz)(Sg, grid))
        row = dict(lo=lo, hi=hi, n_hot=len(sub), n_cold=nc, still_hot=float(cens.mean()), rmean=rmean, mean_size=float(np.mean([x["size"] for x in sub])))
        rows.append(row)
        print(f"  size {lo:>5}-{hi:<8} hot {len(sub):4d} cold {nc:4d}  P(hot) {len(sub)/(len(sub)+nc):.2f}  still hot at end {row['still_hot']:.2f}  "
              f"restricted mean lifetime {rmean:7.0f} steps (horizon {40000 - T0})")
    summary[a] = rows
    s = np.array([r["mean_size"] for r in rows]); m = np.array([r["rmean"] for r in rows])
    ok = (m > 0) & (m < 0.95 * (40000 - T0))
    if ok.sum() >= 3:
        k = np.polyfit(s[ok], np.log(m[ok]), 1)[0]; kp = np.polyfit(np.log(s[ok]), np.log(m[ok]), 1)[0]
        print(f"  ln(lifetime) vs size slope {k:.2e}/cell (s0 = {1/k if k > 0 else float('inf'):.0f} cells); log-log slope {kp:.2f}")
if OUT:
    json.dump(dict(T0=T0, recs=recs, cold=cold, summary={str(k): v for k, v in summary.items()}), open(OUT, "w"))
