"""Compare critical points along the Domany-Kinzel critical line.

Three DP-class points and the compact-DP endpoint, all started from a
Bernoulli(1/2) row:
  * density rho(t): decays as t^-0.159 for DP, stays ~1/2 for compact DP
  * CID(t) and CID of the shuffled row: does CID see ordering that the
    density (the usual order parameter) misses?
  * space-time CID: a 256 x 256 window of the (t, x) diagram, flattened
    along a Hilbert curve, compared with the mean CID of its rows and with
    the same window shuffled.
Output: critical_line.npz
"""
from __future__ import annotations

import time
from multiprocessing import Pool

import numpy as np

from cid import bernoulli_reference, cid, cid_shuffled, hilbert_flatten
from dk import BOND_DP_PC, SITE_DP_PC, run, step

POINTS = {
    # name: (p1, p2)
    "DP, p2 = 0": (0.80948, 0.0),        # literature value ~0.8095; checked by rho(t)
    "site DP": (SITE_DP_PC, SITE_DP_PC),
    "bond DP": (BOND_DP_PC, BOND_DP_PC * (2 - BOND_DP_PC)),
    "compact DP": (0.5, 1.0),
}
L = 2 ** 15
T = 30_000
SEEDS = 3
TIMES = np.unique(np.round(np.geomspace(1, T, 45)).astype(int))
ST_STARTS = [100, 1000, 10_000]  # space-time windows start here
ST_N = 256


def job(args):
    name, seed = args
    p1, p2 = POINTS[name]
    rng = np.random.default_rng(seed)
    srng = np.random.default_rng(seed + 99)
    out = {"rho": [], "cid": [], "cid_shuf": []}

    def cb(t, s):
        x = s.astype(np.int8)
        out["rho"].append(x.mean())
        out["cid"].append(cid(x))
        out["cid_shuf"].append(cid_shuffled(x, srng) if x.any() else out["cid"][-1])

    run(L, p1, p2, T, TIMES, rng, callback=cb)

    # space-time windows from a separate run of width ST_N (periodic)
    st = {"st_cid": [], "st_rowmean": [], "st_shuf": []}
    rng2 = np.random.default_rng(seed + 7)
    s = rng2.random(ST_N) < 0.5
    t = 0
    for t0 in ST_STARTS:
        while t < t0:
            s = step(s, p1, p2, rng2)
            t += 1
        rows = []
        for _ in range(ST_N):
            rows.append(s.copy())
            s = step(s, p1, p2, rng2)
            t += 1
        w = np.array(rows, dtype=np.int8)
        if w.any():
            st["st_cid"].append(cid(hilbert_flatten(w)))
            st["st_rowmean"].append(np.mean([cid(r) for r in w]) if w.any() else 0.0)
            st["st_shuf"].append(cid(srng.permutation(w.ravel())))
        else:
            for k in st:
                st[k].append(np.nan)
    return name, seed, {**{k: np.array(v) for k, v in out.items()},
                        **{k: np.array(v) for k, v in st.items()}}


def main():
    bernoulli_reference(L)
    bernoulli_reference(ST_N)
    bernoulli_reference(ST_N * ST_N)
    jobs = [(n, 300 + s) for n in POINTS for s in range(SEEDS)]
    res = {}
    t0 = time.time()
    with Pool(2) as pool:
        for k, (name, seed, out) in enumerate(pool.imap_unordered(job, jobs), 1):
            res.setdefault(name, []).append(out)
            print(f"[{time.time() - t0:6.0f}s] {k}/{len(jobs)} {name}", flush=True)
    save = {"times": TIMES, "st_starts": np.array(ST_STARTS), "names": np.array(list(POINTS))}
    for i, name in enumerate(POINTS):
        for key in res[name][0]:
            save[f"{i}_{key}"] = np.array([r[key] for r in res[name]])
    np.savez("critical_line.npz", **save)
    print("saved critical_line.npz")


if __name__ == "__main__":
    main()
