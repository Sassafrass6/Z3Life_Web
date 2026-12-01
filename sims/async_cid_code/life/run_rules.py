"""Life-like rules at several grid sizes: CID, order length, and (for sparse
settled debris) composition vs arrangement.

For each rule and L in {128, 256, 512, 1024}, from a random soup:
  * density, CID and site-shuffled CID at log-spaced times (series)
  * at the end (settled, or t_max): tile-shuffle curve CID(b) for
    b = 1 (site shuffle), 2, 4, ..., L/8  -> order length l_half
  * if the end state is settled sparse debris: object- and
    constellation-shuffled nulls
One JSON line per run is appended to rules_results.jsonl.
"""
from __future__ import annotations

import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
from cid import bernoulli_reference, cid, hilbert_flatten  # noqa: E402
import life  # noqa: E402
from rules import RHO0, RULES, make_step, tile_shuffle  # noqa: E402

T_MAX = 30_000
SEEDS = {128: 6, 256: 4, 512: 2, 1024: 1}
TIMES = np.unique(np.round(np.geomspace(1, T_MAX, 10)).astype(int))
OUT = "rules_results.jsonl"


def C(x):
    return cid(hilbert_flatten(np.asarray(x, dtype=np.int8)))


def job(args):
    name, L, seed = args
    rule = RULES[name]
    step = make_step(rule)
    life.step = step  # object_shuffle's interaction check uses step_open, but
    # run_until_settled uses life.step: point it at this rule
    rng = np.random.default_rng(seed)
    srng = np.random.default_rng(seed + 1)
    ser = {"t": [], "rho": [], "cid": [], "cid_site": []}

    def cb(t, s):
        ser["t"].append(int(t))
        ser["rho"].append(float(s.mean()))
        c = C(s)
        ser["cid"].append(c)
        ser["cid_site"].append(C(life.site_shuffle(s, srng)) if s.any() else c)

    t0 = time.time()
    s0 = rng.random((L, L)) < RHO0.get(name, 0.35)
    s, t_end, settled = life.run_until_settled(s0, T_MAX, callback=cb, measure_times=TIMES)
    res = {"rule": name, "bs": rule, "L": L, "seed": seed, "t_end": t_end, "settled": settled,
           "density": float(s.mean()), "series": ser}
    if s.sum() > 20 and not s.all():
        res["cid"] = C(s)
        bs = [b for b in 2 ** np.arange(1, int(np.log2(L)) - 2)]
        res["tile_b"] = [1] + [int(b) for b in bs]
        res["tile_cid"] = [C(life.site_shuffle(s, srng))] + [C(tile_shuffle(s, int(b), srng)) for b in bs]
        if settled and s.mean() < 0.1:
            objs = life.objects(s)
            if len(objs) >= 20 and max(o[0].size for o in objs) < 2000:
                res["n_objects"] = len(objs)
                res["census"] = life.census(objs)
                res["cid_obj"] = [C(_birth_safe_shuffle(s, srng, 0)) for _ in range(2)]
                res["cid_const"] = [C(_birth_safe_shuffle(s, srng, 2)) for _ in range(2)]
    res["seconds"] = time.time() - t0
    return res


def _birth_safe_shuffle(s, rng, merge):
    """object_shuffle with the interaction check run under the current rule."""
    B, S = _BS
    def step_open(x):
        p = np.pad(x, 1).astype(np.int8)
        n = (p[:-2, :-2] + p[:-2, 1:-1] + p[:-2, 2:] + p[1:-1, :-2] + p[1:-1, 2:]
             + p[2:, :-2] + p[2:, 1:-1] + p[2:, 2:])
        return np.where(x, S[n], B[n])
    life.step_open = step_open
    return life.object_shuffle(s, rng, merge=merge)[0]


_BS = None


def init_worker():
    pass


def run_job(args):
    global _BS
    from rules import parse
    _BS = parse(RULES[args[0]])
    return job(args)


def main():
    done = set()
    if os.path.exists(OUT):
        for line in open(OUT):
            r = json.loads(line)
            done.add((r["rule"], r["L"], r["seed"]))
    for L in SEEDS:
        bernoulli_reference(L * L)
    jobs = [(name, L, 1000 * L + s) for L in sorted(SEEDS, reverse=True)
            for name in RULES for s in range(SEEDS[L])]
    jobs = [j for j in jobs if j not in done]
    t0 = time.time()
    with Pool(2) as pool:
        for n, r in enumerate(pool.imap_unordered(run_job, jobs), 1):
            with open(OUT, "a") as f:
                f.write(json.dumps(r) + "\n")
            print(f"[{time.time() - t0:6.0f}s] {n}/{len(jobs)} {r['rule']:12s} L={r['L']:4d} "
                  f"settled={r['settled']} t={r['t_end']} dens={r['density']:.3f} "
                  f"({r['seconds']:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
