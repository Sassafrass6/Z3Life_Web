"""Game of Life soups on a 512 x 512 torus: CID during evolution and of the ash.

Part A  time series at a few initial densities: density, CID, site-shuffled CID
Part B  scan of initial density: final ash vs site- and object-shuffled nulls,
        object census, pair distribution of object centres (real vs null)
Outputs life_timeseries.npz, life_scan.json, life_pairs.npz
"""
from __future__ import annotations

import json
import sys
import time
from multiprocessing import Pool

import numpy as np

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
from cid import bernoulli_reference, cid, hilbert_flatten  # noqa: E402
from life import (census, center_pair_hist, object_shuffle, objects,  # noqa: E402
                  run_until_settled, site_shuffle)

N = 512
T_MAX = 30_000
TIMES = np.unique(np.round(np.geomspace(1, T_MAX, 28)).astype(int))
TIMES = np.concatenate(([0], TIMES))
BINS = np.arange(0, 41, 1.0)


def C(x):
    return cid(hilbert_flatten(np.asarray(x, dtype=np.int8)))


def series_job(args):
    rho0, seed = args
    rng = np.random.default_rng(seed)
    srng = np.random.default_rng(seed + 1)
    out = {"rho": [], "cid": [], "cid_site": []}

    def cb(t, s):
        out["rho"].append(s.mean())
        c = C(s)
        out["cid"].append(c)
        out["cid_site"].append(C(site_shuffle(s, srng)) if s.any() else c)

    s0 = rng.random((N, N)) < rho0
    _, t_end, ok = run_until_settled(s0, T_MAX, callback=cb, measure_times=TIMES)
    return rho0, seed, t_end, ok, {k: np.array(v) for k, v in out.items()}


def scan_job(args):
    rho0, seed = args
    rng = np.random.default_rng(seed)
    srng = np.random.default_rng(seed + 1)
    s0 = rng.random((N, N)) < rho0
    s, t_end, ok = run_until_settled(s0, T_MAX)
    res = {"rho0": rho0, "seed": seed, "t_end": t_end, "settled": ok,
           "density": float(s.mean())}
    if s.sum() < 50:
        res.update(cid=C(s), empty=True)
        return res, None
    objs = objects(s)
    res["n_objects"] = len(objs)
    res["census"] = census(objs)
    res["cid"] = C(s)
    res["cid_site"] = [C(site_shuffle(s, srng)) for _ in range(2)]
    obj_c, fails, lost = [], [], []
    pair_null = np.zeros(len(BINS) - 1)
    for k in range(4):
        b, f = object_shuffle(s, srng)
        obj_c.append(C(b))
        fails.append(f)
        lost.append(int(s.sum() - b.sum()))
        if k == 0:
            pair_null = center_pair_hist(objects(b), b.shape, BINS)
    res["cid_obj"] = obj_c
    res["obj_place_failures"] = fails
    res["obj_cells_lost"] = lost
    pair_real = center_pair_hist(objs, s.shape, BINS)
    return res, (pair_real, pair_null)


def main():
    bernoulli_reference(N * N)
    t0 = time.time()
    with Pool(2) as pool:
        # ---- Part B: scan
        rhos = [0.03, 0.05, 0.08, 0.12, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]
        jobs = [(r, 100 * i + s) for i, r in enumerate(rhos) for s in range(3)]
        scan, pairs = [], {}
        for n, (res, pr) in enumerate(pool.imap_unordered(scan_job, jobs), 1):
            scan.append(res)
            if pr is not None:
                pairs[f"{res['rho0']}_{res['seed']}_real"] = pr[0]
                pairs[f"{res['rho0']}_{res['seed']}_null"] = pr[1]
            print(f"[{time.time() - t0:6.0f}s] scan {n}/{len(jobs)} rho0={res['rho0']} "
                  f"settled={res['settled']} t={res['t_end']} dens={res['density']:.4f}", flush=True)
        scan.sort(key=lambda r: (r["rho0"], r["seed"]))
        with open("life_scan.json", "w") as f:
            json.dump(scan, f, indent=1, default=float)
        np.savez("life_pairs.npz", bins=BINS, **pairs)

        # ---- Part A: time series
        jobs = [(r, 9000 + 10 * i + s) for i, r in enumerate([0.15, 0.35, 0.6]) for s in range(2)]
        ts = {}
        for n, (r, seed, t_end, ok, out) in enumerate(pool.imap_unordered(series_job, jobs), 1):
            for k, v in out.items():
                ts[f"{r}_{seed}_{k}"] = v
            ts[f"{r}_{seed}_tend"] = t_end
            print(f"[{time.time() - t0:6.0f}s] series {n}/{len(jobs)} rho0={r} t_end={t_end}", flush=True)
        np.savez("life_timeseries.npz", times=TIMES, **ts)
    print("done")


if __name__ == "__main__":
    main()
