"""Asynchronous Life across the transition, with every metric.

Part A (sweep): alpha grid x L in {128 (4 runs), 256 (3), 512 (1)}, random
soup at density 0.35, up to T_MAX steps or absorption. At log-spaced times:
  active fraction rho_a (order parameter), density, CID, site-shuffled CID,
  radially averaged S(k) and C(r).
If the run is absorbed: composition / arrangement / constellation split of
the frozen debris (object-, constellation-shuffled nulls, as for Life ash).

Part B (fluctuations): L = 128, alpha in the active phase; after burn-in,
rho_a every step and CID every DT_CID steps, for steady-state
autocorrelation times.
Outputs async_sweep.jsonl and async_fluct.jsonl (one JSON line per run).
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "life"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "coarsen"))
from cid import bernoulli_reference, cid, hilbert_flatten  # noqa: E402
import life  # noqa: E402  (objects, object_shuffle, site_shuffle; Life rule for interaction checks)
from run_structure import measure, shells  # noqa: E402
from asynclife import step  # noqa: E402

ALPHAS = [0.80, 0.84, 0.86, 0.87, 0.88, 0.89, 0.895, 0.90, 0.903, 0.906, 0.909, 0.912,
          0.915, 0.918, 0.922, 0.93, 0.94, 0.96, 0.98]
SIZES = {512: 1, 256: 3, 128: 4}
T_MAX = 40_000
TIMES = np.unique(np.round(np.geomspace(1, T_MAX, 22)).astype(int))
FLUCT_ALPHAS = [0.86, 0.88, 0.89, 0.895, 0.90, 0.903]
FL_L, FL_BURN, FL_N, DT_CID = 128, 20_000, 2500, 40


def C(x):
    return cid(hilbert_flatten(np.asarray(x, dtype=np.int8)))


def sweep_job(args):
    alpha, L, seed = args
    rng = np.random.default_rng(1_000_003 * seed + 7919 * L + int(alpha * 1e4))
    srng = np.random.default_rng(seed + 99)
    sh = shells(L)
    s = rng.random((L, L)) < 0.35
    rec = {k: [] for k in ("t", "rho_a", "rho", "cid", "cid_site", "Sk", "Cr")}
    absorbed_at = None
    t0 = time.time()

    def record(t, s, a):
        rec["t"].append(int(t)); rec["rho_a"].append(float(a)); rec["rho"].append(float(s.mean()))
        c = C(s)
        rec["cid"].append(c)
        rec["cid_site"].append(C(life.site_shuffle(s, srng)) if s.any() else c)
        if s.any() and not s.all():
            Sk, Cr = measure(np.where(s, 1, -1).astype(np.int8), sh)
        else:
            Sk, Cr = np.zeros(L // 2 + 1), np.zeros(L // 2 + 1)
        rec["Sk"].append(Sk.tolist()); rec["Cr"].append(Cr.tolist())

    tset = set(TIMES.tolist())
    for t in range(1, T_MAX + 1):
        s, a = step(s, alpha, rng)  # a = active fraction of the state before this step
        if t in tset:
            record(t, s, (life_active(s)))
        if a == 0:
            absorbed_at = t
            for tt in sorted(x for x in tset if x > t):
                record(tt, s, 0.0)
            break
    res = {"alpha": alpha, "L": L, "seed": seed, "absorbed_at": absorbed_at, **rec}
    if absorbed_at is not None and s.sum() > 50:
        objs = life.objects(s)
        if len(objs) >= 10:
            res["n_objects"] = len(objs)
            res["census"] = life.census(objs)
            res["cid_obj"] = [C(life.object_shuffle(s, srng)[0]) for _ in range(2)]
            res["cid_const"] = [C(life.object_shuffle(s, srng, merge=2)[0]) for _ in range(2)]
    res["seconds"] = time.time() - t0
    return res


def life_active(s):
    from asynclife import life_rule
    return float((life_rule(s) != s).mean())


def fluct_job(args):
    alpha, seed = args
    rng = np.random.default_rng(424242 + seed + int(alpha * 1e4))
    s = rng.random((FL_L, FL_L)) < 0.35
    for _ in range(FL_BURN):
        s, a = step(s, alpha, rng)
    rho_a, cids = [], []
    died = False
    for k in range(FL_N):
        cids.append(C(s))
        for _ in range(DT_CID):
            s, a = step(s, alpha, rng)
            rho_a.append(a)
        if a == 0:
            died = True
            break
    return {"alpha": alpha, "seed": seed, "L": FL_L, "dt_cid": DT_CID, "rho_a": rho_a, "cid": cids, "died": died}


def main():
    for L in SIZES:
        bernoulli_reference(L * L)
    done = set()
    if os.path.exists("async_sweep.jsonl"):
        for line in open("async_sweep.jsonl"):
            r = json.loads(line); done.add((r["alpha"], r["L"], r["seed"]))
    jobs = [(a, L, s) for L in sorted(SIZES, reverse=True) for a in ALPHAS for s in range(SIZES[L])]
    jobs = [j for j in jobs if j not in done]
    # put near-critical, large-L jobs first
    jobs.sort(key=lambda j: (-j[1], abs(j[0] - 0.911)))
    t0 = time.time()
    with Pool(2) as pool:
        for n, r in enumerate(pool.imap_unordered(sweep_job, jobs), 1):
            with open("async_sweep.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            print(f"[{time.time() - t0:6.0f}s] A {n}/{len(jobs)} alpha={r['alpha']:.3f} L={r['L']} "
                  f"absorbed={r['absorbed_at']} rho_a(end)={r['rho_a'][-1]:.4f} ({r['seconds']:.0f}s)", flush=True)
        fjobs = [(a, 0) for a in FLUCT_ALPHAS]
        for n, r in enumerate(pool.imap_unordered(fluct_job, fjobs), 1):
            with open("async_fluct.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            print(f"[{time.time() - t0:6.0f}s] B {n}/{len(fjobs)} alpha={r['alpha']:.3f} died={r['died']}", flush=True)
    print("done")


if __name__ == "__main__":
    main()
