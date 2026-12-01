"""Context models (and the other estimators) on the alpha-asynchronous Life-like rules.

Re-runs the original simulations with their original seeds (L = 256) and, at each
recorded time, codes the frame with every static estimator, a site-shuffled copy,
and the space-time model st9 (next frame given this frame's 3x3 neighbourhoods).
The stored LZ77 CID is recomputed as a reproduction check.

  Life:                async_sweep (run_async.sweep_job), seed 0, 19 alphas, 40,000 steps
  HighLife, 2x2, D&N:  refine_rules.job, seed 0 on GRIDS; refine_extra alphas with seed 3
  Morley, Maze, Anneal: scan_rules.job, 13 alphas, 20,000 steps

Exact check: given the previous frame, a cell changes with probability alpha iff the
rule would change it, so the true space-time entropy rate is chi * h2(alpha).
Output: async_rules_compare.jsonl
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "asynclife"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "compress"))
from compressors import STATIC, all_static, bernoulli_ref, h2, st  # noqa: E402
from async_rules import RHO0, RULES_ASYNC, make_async  # noqa: E402
from rules import make_step  # noqa: E402
import refine_rules as RR  # noqa: E402
import refine_extra as RE  # noqa: E402

L = 256
OUT = "async_rules_compare.jsonl"
LIFE_ALPHAS = [0.80, 0.84, 0.86, 0.87, 0.88, 0.89, 0.895, 0.90, 0.903, 0.906, 0.909, 0.912,
               0.915, 0.918, 0.922, 0.93, 0.94, 0.96, 0.98]
LIFE_TIMES = np.unique(np.round(np.geomspace(1, 40_000, 22)).astype(int))
SCAN_ALPHAS = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 0.98, 1.0]
SCAN_TIMES = np.unique(np.round(np.geomspace(1, 20_000, 14)).astype(int))


def setup(kind, rule, alpha, seed):
    """Return rng, initial state, n_steps, {step: t_eff}, matching the original job exactly."""
    if kind == "life":
        rng = np.random.default_rng(1_000_003 * seed + 7919 * L + int(alpha * 1e4))
        s = rng.random((L, L)) < 0.35
        return rng, s, 40_000, {int(t): int(t) * alpha for t in LIFE_TIMES}
    if kind == "refine":
        rng = np.random.default_rng(sum(map(ord, rule)) * 100_003 + int(alpha * 1e4) * 31 + L * 7 + seed)
        s = rng.random((L, L)) < RHO0.get(rule, 0.35)
        n = int(np.ceil(RR.T_EFF / alpha))
        return rng, s, n, {max(1, int(round(te / alpha))): int(te) for te in RR.TEFF_TIMES}
    rng = np.random.default_rng(sum(map(ord, rule)) * 1000 + int(round(alpha * 1000)))
    s = rng.random((L, L)) < RHO0.get(rule, 0.35)
    return rng, s, 20_000, {int(t): int(t) * alpha for t in SCAN_TIMES}


def kt_regret(prev):
    """Upper bound on KT learning cost (bits/cell) for the 3x3 context model: sum over used contexts of
    1/2 log2 n_c + 1. st9 - regret is then a lower-side estimate of the entropy rate."""
    p = prev.astype(np.int64)
    ctx = np.zeros_like(p)
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            ctx = ctx * 2 + np.roll(np.roll(p, dr, 0), dc, 1)
    n = np.bincount(ctx.ravel(), minlength=512)
    n = n[n > 0]
    return float((0.5 * np.log2(n) + 1).sum() / p.size)


def job(args):
    kind, rule, alpha, seed = args
    rng, s, n_steps, times = setup(kind, rule, alpha, seed)
    step = make_async(RULES_ASYNC[rule])
    f = make_step(RULES_ASYNC[rule])
    srng = np.random.default_rng(12345 + seed)
    recs, pending = [], None
    t0 = time.time()
    for t in range(1, n_steps + 1):
        s, a = step(s, alpha, rng)
        if pending is not None:
            prev = pending.pop("_prev")
            pending["st9"] = st(prev, s.astype(np.uint8))
            pending["st9_regret"] = kt_regret(prev)
            pending["st9c4"] = st(pending.pop("_prev2"), s.astype(np.uint8), extra_causal=4)
            recs.append(pending); pending = None
        if t in times:
            x = s.astype(np.uint8)
            chi = float((f(s) != s).mean())
            r = {"t": t, "t_eff": times[t], "rho": float(x.mean()), "chi": chi,
                 "K": all_static(x), "st_exact": chi * float(h2(alpha))}
            if 0 < x.sum() < x.size:
                r["K_shuf"] = all_static(srng.permutation(x.ravel()).reshape(L, L))
            if chi > 0 and t < n_steps:
                r["_prev"] = x; r["_prev2"] = x; pending = r
            else:
                recs.append(r)
        if a == 0:  # absorbed: nothing changes any more
            break
    if pending is not None:
        pending.pop("_prev"); pending.pop("_prev2"); recs.append(pending)
    if a == 0:  # record the frozen configuration itself
        x = s.astype(np.uint8)
        r = {"t": t, "t_eff": t * alpha, "rho": float(x.mean()), "chi": 0.0, "final": True,
             "K": all_static(x), "st_exact": 0.0}
        if 0 < x.sum() < x.size:
            r["K_shuf"] = all_static(srng.permutation(x.ravel()).reshape(L, L))
        recs.append(r)
    return {"kind": kind, "rule": rule, "alpha": alpha, "seed": seed, "L": L,
            "absorbed_at": t if a == 0 else None, "rho_end": float(s.mean()),
            "seconds": time.time() - t0, "frames": recs}


def jobs():
    J = [("life", "Life", a, sd) for sd in (0, 1, 2) for a in LIFE_ALPHAS]
    for rule, grid in RR.GRIDS.items():
        if rule == "Seeds":
            continue  # done at L = 512 in run_compare.py
        J += [("refine", rule, a, 0) for a in grid]
        if rule in RE.EXTRA:
            J += [("refine", rule, a, 3) for a in RE.EXTRA[rule][0] if a not in grid]
    J += [("scan", r, a, 0) for r in ("Morley", "Maze", "Anneal") for a in SCAN_ALPHAS]
    return J


if __name__ == "__main__":
    for name in STATIC:
        bernoulli_ref(name, (L, L))
    done = set()
    if os.path.exists(OUT):
        done = {(r["kind"], r["rule"], r["alpha"], r["seed"]) for r in map(json.loads, open(OUT))}
    J = [j for j in jobs() if j not in done]
    t0 = time.time()
    with Pool(2) as p:
        for k, r in enumerate(p.imap_unordered(job, J), 1):
            with open(OUT, "a") as fh:
                fh.write(json.dumps(r) + "\n")
            print(f"[{time.time() - t0:5.0f}s] {k}/{len(J)} {r['rule']:12s} a={r['alpha']:.3f} "
                  f"frames={len(r['frames'])} absorbed={r['absorbed_at']} ({r['seconds']:.0f}s)", flush=True)
