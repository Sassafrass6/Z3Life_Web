"""Active-phase relaxation time from steady-state fluctuations.

Above p_c the relaxation from a prepared row is too small to fit well, so
instead: equilibrate, then record density and CID as long time series and
measure how fast their fluctuations decorrelate.  The autocorrelation time
should diverge as tau ~ (p - p_c)^(-nu_par).

Run length and sampling interval are scaled with an a priori guess
tau_est = 0.3 * dp^-1.734 so every p gets ~6000 samples spanning ~400 tau_est.
Output: autocorr.npz
"""
from __future__ import annotations

import argparse
import time
from multiprocessing import Pool

import numpy as np

from cid import bernoulli_reference, cid
from dk import SITE_DP_PC, step


def job(args):
    p, seed, L, n_samp = args
    dp = p - SITE_DP_PC
    tau_est = 0.3 * dp ** -1.734
    dt = max(1, int(round(tau_est / 15)))
    burn = int(20 * tau_est) + 200
    rng = np.random.default_rng(seed)
    s = np.ones(L, dtype=bool)
    for _ in range(burn):
        s = step(s, p, p, rng)
    rho = np.empty(n_samp)
    c = np.empty(n_samp)
    for k in range(n_samp):
        x = s.astype(np.int8)
        rho[k] = x.mean()
        c[k] = cid(x)
        for _ in range(dt):
            s = step(s, p, p, rng)
        if not s.any():
            rho[k + 1:] = np.nan
            c[k + 1:] = np.nan
            break
    return p, seed, dt, rho, c


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--L", type=int, default=4096)
    ap.add_argument("--samples", type=int, default=6000)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--procs", type=int, default=2)
    a = ap.parse_args()
    deltas = np.geomspace(0.006, 0.1, 9)
    ps = SITE_DP_PC + deltas
    bernoulli_reference(a.L)
    jobs = [(p, 7000 + 100 * i + s, a.L, a.samples)
            for i, p in enumerate(ps) for s in range(a.seeds)]
    jobs.sort(key=lambda j: j[0])  # slowest (closest to p_c) first
    rho = np.full((len(ps), a.seeds, a.samples), np.nan)
    c = np.full_like(rho, np.nan)
    dts = np.zeros(len(ps), dtype=int)
    t0 = time.time()
    with Pool(a.procs) as pool:
        for n, (p, seed, dt, r, cc) in enumerate(pool.imap_unordered(job, jobs), 1):
            i = int(np.argmin(abs(ps - p)))
            rho[i, seed % 100] = r
            c[i, seed % 100] = cc
            dts[i] = dt
            print(f"[{time.time() - t0:6.0f}s] {n}/{len(jobs)} p={p:.5f}", flush=True)
    np.savez("autocorr.npz", ps=ps, dts=dts, rho=rho, cid=c, L=a.L, pc=SITE_DP_PC)
    print("saved autocorr.npz")


if __name__ == "__main__":
    main()
