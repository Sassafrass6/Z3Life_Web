"""Does the 'order beyond density' track the DP correlation length?

For steady-state rows above p_c, at several system sizes L, compute
  CID(x)                 the configuration as is
  CID(site-shuffled x)   same density, no correlations
  CID(block-shuffled x)  blocks of length b kept intact, permuted
The block-shuffled CID falls from the site-shuffled value (b = 1) to the
original value (b -> L) once b exceeds the range of the correlations, so the
block size where half the gap has been recovered defines a CID length scale
l_CID.  If CID sees the critical correlations, l_CID ~ (p - p_c)^(-nu_perp),
nu_perp = 1.097 for 1+1D DP.
Output: excess_order.npz
"""
from __future__ import annotations

import argparse
import time
from multiprocessing import Pool

import numpy as np

from cid import bernoulli_reference, block_shuffle, cid
from dk import SITE_DP_PC, step


def job(args):
    p, L, seed, n_snap = args
    dp = p - SITE_DP_PC
    tau_est = 0.3 * dp ** -1.734
    rng = np.random.default_rng(seed)
    srng = np.random.default_rng(seed + 1)
    s = np.ones(L, dtype=bool)
    for _ in range(int(20 * tau_est) + 200):
        s = step(s, p, p, rng)
    bs = 2 ** np.arange(0, int(np.log2(L)) - 2)  # 1 .. L/8
    out_c, out_b, out_rho = [], [], []
    for _ in range(n_snap):
        x = s.astype(np.int8)
        out_rho.append(x.mean())
        out_c.append(cid(x))
        out_b.append([cid(block_shuffle(x, int(b), srng)) for b in bs])
        for _ in range(max(1, int(2 * tau_est))):
            s = step(s, p, p, rng)
    return p, L, seed, bs, np.array(out_rho), np.array(out_c), np.array(out_b)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--Ls", default="4096,8192,16384,32768")
    ap.add_argument("--snaps", type=int, default=4)
    ap.add_argument("--seeds", type=int, default=2)
    ap.add_argument("--procs", type=int, default=2)
    a = ap.parse_args()
    Ls = [int(v) for v in a.Ls.split(",")]
    deltas = np.geomspace(0.006, 0.2, 10)
    ps = SITE_DP_PC + deltas
    for L in Ls:
        bernoulli_reference(L)
    jobs = [(p, L, 5000 + 10 * i + s, a.snaps)
            for i, p in enumerate(ps) for L in Ls for s in range(a.seeds)]
    jobs.sort(key=lambda j: (j[0], -j[1]))
    res = {}
    t0 = time.time()
    with Pool(a.procs) as pool:
        for n, (p, L, seed, bs, r, c, b) in enumerate(pool.imap_unordered(job, jobs), 1):
            res.setdefault((L, round(p, 7)), []).append((r, c, b, bs))
            print(f"[{time.time() - t0:6.0f}s] {n}/{len(jobs)} L={L} p={p:.5f}", flush=True)
    save = {"ps": ps, "Ls": np.array(Ls)}
    for (L, p), runs in res.items():
        i = int(np.argmin(abs(ps - p)))
        key = f"L{L}_i{i}"
        save[key + "_rho"] = np.concatenate([r[0] for r in runs])
        save[key + "_cid"] = np.concatenate([r[1] for r in runs])
        save[key + "_block"] = np.concatenate([r[2] for r in runs])
        save[key + "_bs"] = runs[0][3]
    np.savez("excess_order.npz", **save)
    print("saved excess_order.npz")


if __name__ == "__main__":
    main()
