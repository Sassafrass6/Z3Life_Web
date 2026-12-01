"""Fine alpha sweeps around the transitions found by scan_rules.py.

Time is measured in updates per cell (alpha x steps); every run lasts
T_EFF = 10,000 updates per cell, so low-alpha runs are not handicapped by a
slower clock. L = 128 and 256, 3 runs each. Records active fraction, density,
CID, site-shuffled CID, S(k) and C(r) at log-spaced times.
Output: refine_rules.jsonl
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
from async_rules import RHO0, RULES_ASYNC, make_async  # noqa: E402

T_EFF = 10_000
GRIDS = {
    "HighLife": [0.93, 0.94, 0.945, 0.95, 0.955, 0.96, 0.965, 0.97, 0.98],
    "Seeds": [0.30, 0.32, 0.34, 0.35, 0.36, 0.37, 0.38, 0.40, 0.42],
    "2x2": [0.18, 0.20, 0.21, 0.22, 0.23, 0.24, 0.25, 0.27, 0.30],
    "Day & Night": [0.28, 0.30, 0.32, 0.34, 0.35, 0.36, 0.38, 0.40, 0.45],
}
SIZES = {256: 3, 128: 3}
TEFF_TIMES = np.unique(np.round(np.geomspace(1, T_EFF, 16)).astype(int))


def C(x):
    return cid(hilbert_flatten(np.asarray(x, dtype=np.int8)))


def job(args):
    name, alpha, L, seed = args
    rng = np.random.default_rng(sum(map(ord, name)) * 100_003 + int(alpha * 1e4) * 31 + L * 7 + seed)
    srng = np.random.default_rng(seed + 11)
    step = make_async(RULES_ASYNC[name])
    sh = shells(L)
    n_steps = int(np.ceil(T_EFF / alpha))
    step_times = {max(1, int(round(te / alpha))): int(te) for te in TEFF_TIMES}
    s = rng.random((L, L)) < RHO0.get(name, 0.35)
    rec = {k: [] for k in ("t_eff", "rho_a", "rho", "cid", "cid_site", "Sk", "Cr")}
    absorbed = None

    def record(te, s, a):
        rec["t_eff"].append(te); rec["rho_a"].append(a); rec["rho"].append(float(s.mean()))
        c = C(s); rec["cid"].append(c)
        mixed = 0 < s.sum() < s.size
        rec["cid_site"].append(C(srng.permutation(s.ravel()).reshape(L, L)) if mixed else c)
        if mixed:
            Sk, Cr = measure(np.where(s, 1, -1).astype(np.int8), sh)
        else:
            Sk = Cr = np.zeros(L // 2 + 1)
        rec["Sk"].append(np.asarray(Sk).tolist()); rec["Cr"].append(np.asarray(Cr).tolist())

    t0 = time.time()
    for t in range(1, n_steps + 1):
        s, a = step(s, alpha, rng)
        if t in step_times:
            record(step_times[t], s, a)
        if a == 0:
            absorbed = t * alpha
            for st, te in sorted(step_times.items()):
                if st > t:
                    record(te, s, 0.0)
            break
    return {"rule": name, "alpha": alpha, "L": L, "seed": seed, "absorbed_at_teff": absorbed,
            "frozen_mixed": bool(absorbed is not None and 0.02 < s.mean() < 0.98),
            "seconds": time.time() - t0, **rec}


if __name__ == "__main__":
    for L in SIZES:
        bernoulli_reference(L * L)
    jobs = [(n, a, L, s) for n, g in GRIDS.items() for a in g for L in SIZES for s in range(SIZES[L])]
    jobs.sort(key=lambda j: -(j[2] ** 2 / j[1]))  # longest first
    t0 = time.time()
    with Pool(2) as p:
        for k, r in enumerate(p.imap_unordered(job, jobs), 1):
            with open("refine_rules.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            if k % 10 == 0 or k == len(jobs):
                print(f"[{time.time() - t0:6.0f}s] {k}/{len(jobs)}", flush=True)
