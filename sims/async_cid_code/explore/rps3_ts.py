"""rps3 runs that keep full time series, for fluctuation (susceptibility / 'heat capacity') and
autocorrelation analysis.

Same rule, grid, initial condition and seeding as rps3.py. The run goes to tau = T_EFF; the
measurement window is the second half (tau 500-1000). Saved per run in rps3_ts/<tag>.npz:
  t        step index of each sample (every step in the window)
  rho      (n, 3) species densities A, B, C
  act      (n, 4) activity of A, B, C (flips into/out of species) and total flip fraction
  t_cid    step index of the CID samples (every DT_CID in tau, i.e. ~100 samples)
  cid      (m,) CID of the 4-state configuration (1 = random);  cid_shuf (m,) site-shuffled
plus alpha, w, seed. A summary line (time averages, same keys as rps3.py) is appended to
rps3_dense.jsonl so fig_rps3_paths.py can plot it.
Usage: python rps3_ts.py <alpha> <seed>
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from rps3 import INIT, L, T_EFF, cid4, paths, propose

OUT = Path("rps3_ts")
DT_CID = 5.0          # tau between CID samples


def run(args):
    alpha, w, seed = args
    w = np.array(w, float)
    p = w / w.max()
    rng = np.random.default_rng([int(round(alpha * 1e4)), *[int(round(x * 1e4)) for x in w], seed, 3])
    s = rng.choice(4, size=(L, L), p=INIT).astype(np.int8)
    fresh_c = np.zeros((L, L), bool)
    n_steps = int(np.ceil(T_EFF / alpha))
    t0 = n_steps // 2
    every = max(1, int(round(DT_CID / alpha)))
    ts, rho, act, tc, cid, cids = [], [], [], [], [], []
    for t in range(1, n_steps + 1):
        prop = propose(s, fresh_c, p, rng)
        new = np.where(rng.random(s.shape) < alpha, prop, s).astype(np.int8)
        fresh_c = (new == 3) & (s != 3)
        if t > t0:
            ch = new != s
            ts.append(t)
            rho.append([(new == v).mean() for v in (1, 2, 3)])
            act.append([(ch & ((s == v) | (new == v))).mean() for v in (1, 2, 3)] + [ch.mean()])
            if (t - t0) % every == 0:
                k, ks = cid4(new, rng)
                tc.append(t), cid.append(k), cids.append(ks)
        s = new
    tag = f"a{alpha:.3f}_w{w[0]:.4f}_{w[1]:.4f}_{w[2]:.4f}_s{seed}"
    rho, act, cid, cids = map(np.array, (rho, act, cid, cids))
    np.savez_compressed(OUT / f"{tag}.npz", t=np.array(ts), rho=rho.astype(np.float32),
                        act=act.astype(np.float32), t_cid=np.array(tc), cid=cid, cid_shuf=cids,
                        alpha=alpha, w=w, seed=seed)
    m_r, m_a = rho.mean(0), act.mean(0)
    return {"alpha": alpha, "w": [round(x, 4) for x in w.tolist()], "seed": seed,
            "dA": m_r[0], "dB": m_r[1], "dC": m_r[2], "actA": m_a[0], "actB": m_a[1], "actC": m_a[2],
            "act": m_a[3], "alive": [int((s == v).any()) for v in (1, 2, 3)],
            "cid": float(cid.mean()), "cid_shuf": float(cids.mean()), "R": float((cid / cids).mean()),
            "file": f"{tag}.npz"}


if __name__ == "__main__":
    alpha, seed = float(sys.argv[1]), int(sys.argv[2])
    OUT.mkdir(exist_ok=True)
    jobs = [(alpha, list(w), seed) for w in paths()]
    with Pool(2) as pool, open("rps3_dense.jsonl", "a") as fh:
        for r in pool.imap_unordered(run, jobs):
            fh.write(json.dumps(r, default=float) + "\n")
            fh.flush()
