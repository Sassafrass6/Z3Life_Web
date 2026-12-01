"""Steady-state fluctuations in the active phase, L = 256 (survives near alpha_c).

Per alpha, after burn-in:
  rho_a every step                      -> autocorrelation time of the order parameter
  CID of a 128 x 128 window every DT    -> autocorrelation time of CID (window keeps it affordable)
  every 1000 steps: radially averaged structure factor of the activity field
  a(x) = [cell would change], and of the occupation field -> correlation lengths
DT is scaled with the relaxation time measured in the sweep.
Output: async_fluct256.jsonl
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "coarsen"))
from cid import bernoulli_reference, cid, hilbert_flatten  # noqa: E402
from run_structure import measure, shells  # noqa: E402
from asynclife import life_rule  # noqa: E402

L, BURN, N_STEPS = 256, 20_000, 200_000
TAU_SWEEP = {0.86: 180, 0.87: 208, 0.88: 234, 0.89: 321, 0.895: 372, 0.90: 435, 0.903: 565, 0.906: 860}


def Sk_of(x, sh):
    return measure(np.where(x, 1, -1).astype(np.int8), sh)[0]


def job(alpha):
    rng = np.random.default_rng(int(alpha * 1e5))
    sh = shells(L)
    dt = max(10, int(TAU_SWEEP[alpha] / 8))
    s = rng.random((L, L)) < 0.35
    for _ in range(BURN):
        new = life_rule(s)
        s = np.where(rng.random(s.shape) < alpha, new, s)
    rho_a, cids, Sa, So = [], [], [], []
    t0 = time.time()
    died = False
    for t in range(1, N_STEPS + 1):
        new = life_rule(s)
        act = new != s
        a = act.mean()
        rho_a.append(float(a))
        if a == 0:
            died = True
            break
        if t % dt == 0:
            cids.append(cid(hilbert_flatten(s[:128, :128].astype(np.int8))))
        if t % 1000 == 0:
            Sa.append(Sk_of(act, sh)); So.append(Sk_of(s, sh))
        s = np.where(rng.random(s.shape) < alpha, new, s)
    return {"alpha": alpha, "L": L, "dt_cid": dt, "died": died, "rho_a": rho_a, "cid": cids,
            "Sk_active": np.mean(Sa, axis=0).tolist() if Sa else None,
            "Sk_occ": np.mean(So, axis=0).tolist() if So else None, "seconds": time.time() - t0}


if __name__ == "__main__":
    bernoulli_reference(128 * 128)
    with Pool(2) as p:
        for r in p.imap_unordered(job, sorted(TAU_SWEEP, reverse=True)):
            with open("async_fluct256.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            print(f"alpha={r['alpha']} died={r['died']} n_cid={len(r['cid'])} dt={r['dt_cid']} "
                  f"mean rho_a={np.mean(r['rho_a']):.4f} ({r['seconds']:.0f}s)", flush=True)
