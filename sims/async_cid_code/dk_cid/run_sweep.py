"""Sweep the site-DP line (p1 = p2 = p) of the Domany-Kinzel automaton.

For each p and seed, start from a Bernoulli(rho0) row and record, at
log-spaced times:  density rho(t), CID(t), and CID of the shuffled row.
Results go to sweep_results.npz.

Usage:
  python run_sweep.py --side below --rho0 0.5 --out below.npz
  python run_sweep.py --side above --rho0 1.0 --out above.npz
Other options: --L 32768 --tmax 80000 --seeds 4 --procs 2
"""
from __future__ import annotations

import argparse
import time
from multiprocessing import Pool

import numpy as np

from cid import bernoulli_reference, cid, cid_shuffled
from dk import SITE_DP_PC, run


def p_grid(side="both"):
    deltas = np.geomspace(0.006, 0.1, 9)
    far = np.array([0.15, 0.2, 0.25])
    below = SITE_DP_PC - np.concatenate((deltas, far[:1]))
    above = SITE_DP_PC + np.concatenate((deltas, far))
    parts = {"below": [below], "above": [above], "both": [below, above]}[side]
    return np.sort(np.concatenate(parts))


def one_run(args):
    p, seed, L, tmax, times, rho0 = args
    rng = np.random.default_rng(seed)
    shuf_rng = np.random.default_rng(seed + 10**6)
    out = {"rho": [], "cid": [], "cid_shuf": []}

    def cb(t, s):
        x = s.astype(np.int8)
        out["rho"].append(x.mean())
        if x.any():
            out["cid"].append(cid(x))
            out["cid_shuf"].append(cid_shuffled(x, shuf_rng))
        else:
            out["cid"].append(cid(x))
            out["cid_shuf"].append(out["cid"][-1])

    run(L, p, p, tmax, times, rng, rho0=rho0, callback=cb)
    return p, seed, {k: np.array(v) for k, v in out.items()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L", type=int, default=2**15)
    ap.add_argument("--tmax", type=int, default=80_000)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--procs", type=int, default=2)
    ap.add_argument("--out", default="sweep_results.npz")
    ap.add_argument("--side", choices=["both", "above", "below"], default="both")
    ap.add_argument("--rho0", type=float, default=0.5,
                    help="initial density (1.0 = fully occupied, standard for p > p_c)")
    a = ap.parse_args()

    times = np.unique(np.round(np.geomspace(1, a.tmax, 60)).astype(int))
    times = np.concatenate(([0], times))
    ps = p_grid(a.side)
    bernoulli_reference(a.L)  # warm the cache before forking

    jobs = [(p, 1000 * i + s, a.L, a.tmax, times, a.rho0)
            for i, p in enumerate(ps) for s in range(a.seeds)]
    # longest jobs (near p_c, above) first for better load balance
    jobs.sort(key=lambda j: (j[0] < SITE_DP_PC, abs(j[0] - SITE_DP_PC)))

    t0 = time.time()
    shape = (len(ps), a.seeds, len(times))
    res = {k: np.full(shape, np.nan) for k in ("rho", "cid", "cid_shuf")}
    with Pool(a.procs) as pool:
        for n_done, (p, seed, out) in enumerate(pool.imap_unordered(one_run, jobs), 1):
            i = int(np.argmin(abs(ps - p)))
            for k in res:
                res[k][i, seed % 1000] = out[k]
            print(f"[{time.time() - t0:7.1f}s] {n_done}/{len(jobs)}  p={p:.5f}", flush=True)

    np.savez(a.out, ps=ps, times=times, L=a.L, pc=SITE_DP_PC, rho0=a.rho0, **res)
    print("saved", a.out)


if __name__ == "__main__":
    main()
