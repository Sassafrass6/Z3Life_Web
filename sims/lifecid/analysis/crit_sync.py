"""Synchronous (alpha = 1) criticality tests 1-3 on runs/crit/sync (configs/crit_sync.sh).

1. Transient length per run:
   T_exact  = first step at which the board repeats itself 60 steps later (settled_step - 60; exact periodic state,
              periods dividing 60), None if never within the cap;
   T_quiet  = last settle check at which d (cells differing from 60 steps earlier) changed, if d is constant for at
              least the last 20 checks (a periodic ash plus freely moving gliders: d = ~10 per glider); else censored.
   Reported per config and L: median, quartiles, censored share; slope of log median T vs log L (critical: power
   law T ~ L^z; frozen: flat; disordered/chaotic: censored at the cap).
2. Activity: changed cells per cell and step every 10 steps (act_series), seed mean per L; local slopes
   d log a / d log t, and a collapse test a(t) L^(d) against t / L^z.
3. Final structure (full final frames): sizes of 8-connected clusters of live cells (all types, and per type),
   pooled per L; complementary distribution P(S >= s) and its tail slope; radial correlation function of the
   occupancy field; plus block-map phase census of the final frame.
usage: python crit_sync.py [D:/TriLife/runs/crit/sync] [--json out.json]
"""
import glob
import json
import os
import re
import sys
from collections import defaultdict

import numpy as np
from scipy import ndimage as nd

D = sys.argv[1] if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else "D:/TriLife/runs/crit/sync"
OUT = sys.argv[sys.argv.index("--json") + 1] if "--json" in sys.argv else None
CAP = 50000
EIGHT = np.ones((3, 3), int)
TYPES = ["A", "B", "C", "O", "P", "G"]

res = {"T": {}, "act": {}, "clusters": {}, "corr": {}, "ends": {}}
runs = defaultdict(list)
for fn in sorted(glob.glob(f"{D}/*_L*.jsonl")):
    name, L = re.search(r"([A-Za-z]+)_L(\d+)\.jsonl$", fn).groups()
    for line in open(fn):
        runs[(name, int(L))].append(json.loads(line))


def transient(r):
    te = r["settled_step"] - 60 if r["settled_step"] is not None else r.get("absorbed_step")   # periodic, or frozen (alpha < 1)
    sd = r.get("settle_d") or []
    tq = None
    if te is not None:
        tq = te
    elif len(sd) >= 21:
        d = [x[1] for x in sd]
        k = len(d) - 1
        while k > 0 and d[k - 1] == d[-1]:
            k -= 1
        if len(d) - k >= 20:
            tq = sd[k][0] - 60
    return te, tq


def corr(x):
    """radial occupancy correlation C(r) = <s(0)s(r)> - rho^2, normalised by rho(1-rho)"""
    a = (x > 0).astype(float)
    rho = a.mean()
    if rho in (0, 1):
        return None
    f = np.fft.rfft2(a - rho)
    c = np.fft.irfft2(f * np.conj(f), s=a.shape) / a.size / (rho * (1 - rho))
    L = a.shape[0]
    yy, xx = np.indices(a.shape)
    rr = np.hypot(np.minimum(yy, L - yy), np.minimum(xx, L - xx)).astype(int)
    rmax = L // 2
    m = rr < rmax
    return (np.bincount(rr[m], c[m], rmax) / np.maximum(np.bincount(rr[m], minlength=rmax), 1)).tolist()


def tail_slope(sizes, smin=10):
    """MLE (continuous) power-law exponent tau for P(S) ~ S^-tau, S >= smin"""
    s = np.asarray([v for v in sizes if v >= smin], float)
    if len(s) < 30:
        return None, len(s)
    return 1 + len(s) / np.log(s / (smin - 0.5)).sum(), len(s)


for (name, L), v in sorted(runs.items(), key=lambda k: (k[0][0], k[0][1])):
    key = f"{name}|{L}"
    tt = [transient(r) for r in v]
    te = [a for a, b in tt]
    tq = [b for a, b in tt]
    ok_e = [x for x in te if x is not None]
    ok_q = [x for x in tq if x is not None]
    ends = defaultdict(int)
    for r in v:
        lab = r["phase"]["label"] if isinstance(r.get("phase"), dict) else str(r.get("phase"))
        ends[lab] += 1
    res["ends"][key] = dict(sorted(ends.items(), key=lambda kv: -kv[1]))
    q = lambda z: [float(np.percentile(z, p)) for p in (25, 50, 75)] if z else None
    res["T"][key] = dict(n=len(v), exact=len(ok_e), quiet=len(ok_q), T_exact_q=q(ok_e), T_quiet_q=q(ok_q),
                         T_quiet_all_median=float(np.median([x if x is not None else np.inf for x in tq])))
    # activity series (changed cells per cell and step), carried as 0 after an exact stop
    n_pts = CAP // 10
    A = np.zeros((len(v), n_pts))
    for i, r in enumerate(v):
        ch = np.array(r["act_series"]["changed"], float) / L**2
        A[i, :len(ch)] = ch[:n_pts]
        if r["settled_step"] is not None and len(ch) < n_pts:   # exact period: carry the last level forward
            A[i, len(ch):] = ch[-6:].mean() if len(ch) else 0
    res["act"][key] = A.mean(0)[::1].round(6).tolist()
    # final frames
    sizes_all, sizes_t, cs = [], defaultdict(list), []
    fdir = f"{D}/final_{name}_L{L}"
    for fn in glob.glob(f"{fdir}/*.bin"):
        x = np.fromfile(fn, np.uint8).reshape(L, L)
        lab, n = nd.label(x > 0, EIGHT)
        if n:
            sizes_all += np.bincount(lab.ravel())[1:].tolist()
        for k, t in enumerate(TYPES, 1):
            lab, n = nd.label(x == k, EIGHT)
            if n:
                sizes_t[t] += np.bincount(lab.ravel())[1:].tolist()
        c = corr(x)
        if c:
            cs.append(c)
    tau_all = tail_slope(sizes_all)
    res["clusters"][key] = dict(n_frames=len(cs), n=len(sizes_all), max=int(max(sizes_all)) if sizes_all else 0,
                                mean=float(np.mean(sizes_all)) if sizes_all else 0, tau10=tau_all[0],
                                hist=np.bincount(np.minimum(np.log2(np.maximum(sizes_all, 1)).astype(int), 30), minlength=31).tolist() if sizes_all else [],
                                per_type={t: dict(n=len(s), max=int(max(s)), tau10=tail_slope(s)[0]) for t, s in sizes_t.items() if s})
    if cs:
        res["corr"][key] = np.mean(cs, 0).round(5).tolist()
    T = res["T"][key]
    cl = res["clusters"][key]
    a = res["act"][key]
    print(f"{name:5s} L {L:5d} n {len(v):3d} | exact {T['exact']:3d} quiet {T['quiet']:3d}  T_quiet q25/50/75 {T['T_quiet_q'] and [round(z) for z in T['T_quiet_q']]} "
          f"| act@100 {a[10]:.4f} @1000 {a[100]:.4f} @10k {a[1000]:.5f} @50k {a[-1]:.5f} | clusters max {cl['max']} tau(s>=10) {cl['tau10'] and round(cl['tau10'], 2)} "
          f"| ends {', '.join(f'{k} {n}' for k, n in list(res['ends'][key].items())[:3])}")

# scaling of the transient with L
print("\nlog-log slope of median T_quiet against L (censored runs count as infinite):")
for name in sorted({k[0] for k in runs}):
    Ls = sorted(L for (n, L) in runs if n == name)
    med = [res["T"][f"{name}|{L}"]["T_quiet_all_median"] for L in Ls]
    ok = [(L, m) for L, m in zip(Ls, med) if np.isfinite(m)]
    sl = np.polyfit(np.log([a for a, b in ok]), np.log([b for a, b in ok]), 1)[0] if len(ok) >= 3 else None
    print(f"  {name:5s} medians {[round(m) if np.isfinite(m) else 'cens' for m in med]}  z ~ {sl and round(sl, 2)}")
if OUT:
    json.dump(res, open(OUT, "w"), separators=(",", ":"))
