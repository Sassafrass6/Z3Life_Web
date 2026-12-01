"""Run the four coarsening models; record wall density and CID vs time.

Sizes: every model at L = 512 (2 runs) and 1024 (1 run); Kawasaki also at
L = 256 (2 runs) because it coarsens slowly and is the costliest.
Also measures the thermal background (wall density and CID of an
equilibrated single domain at the same T) for the two Ising models.
Appends one JSON line per run to coarsen_results.jsonl.
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
from cid import bernoulli_reference, cid, hilbert_flatten  # noqa: E402
from models import Anneal, Glauber, Kawasaki, Voter, wall_density  # noqa: E402

T_ISING = 1.2
T_MAX = {"glauber": 5000, "voter": 5000, "anneal": 5000, "kawasaki": 20000}
MCS_PER_SWEEP = {"glauber": 1, "voter": 1, "anneal": 1, "kawasaki": 2}
RUNS = [(m, L, s) for m in ["glauber", "voter", "anneal", "kawasaki"]
        for L, ns in [(512, 2), (1024, 1)] for s in range(ns)] + [("kawasaki", 256, s) for s in range(2)]
OUT = "coarsen_results.jsonl"


def C(s):
    return cid(hilbert_flatten((s > 0).astype(np.int8)))


def make(model, L, rng):
    return {"glauber": lambda: Glauber(L, T_ISING, rng), "kawasaki": lambda: Kawasaki(L, T_ISING, rng),
            "voter": lambda: Voter(L, rng), "anneal": lambda: Anneal()}[model]()


def job(args):
    model, L, seed = args
    rng = np.random.default_rng(10_000 * L + 100 * seed + hash(model) % 97)
    srng = np.random.default_rng(seed + 5)
    dyn = make(model, L, rng)
    mps = MCS_PER_SWEEP[model]
    n_sweeps = T_MAX[model] // mps
    times = sorted(set(np.unique(np.round(np.geomspace(1, n_sweeps, 24)).astype(int)).tolist()))
    s = np.where(rng.random((L, L)) < 0.5, 1, -1).astype(np.int8)
    if model == "kawasaki":  # exactly zero magnetization
        s = np.ones((L, L), np.int8)
        s.ravel()[rng.permutation(L * L)[: L * L // 2]] = -1
    rec = {"t": [], "walls": [], "cid": [], "cid_site": [], "rho": []}
    t0 = time.time()
    k = 0
    for k in range(1, n_sweeps + 1):
        s = dyn.sweep(s)
        if k in times:
            x = (s > 0).astype(np.int8)
            rec["t"].append(k * mps)
            rec["walls"].append(wall_density(s))
            rec["rho"].append(float(x.mean()))
            rec["cid"].append(cid(hilbert_flatten(x)))
            rec["cid_site"].append(cid(hilbert_flatten(srng.permutation(x.ravel()).reshape(L, L))))
    return {"model": model, "L": L, "seed": seed, **rec, "seconds": time.time() - t0}


def background(L):
    """Equilibrated single domain at T_ISING: thermal wall density and CID."""
    rng = np.random.default_rng(L)
    g = Glauber(L, T_ISING, rng)
    s = np.ones((L, L), np.int8)
    w, c = [], []
    for k in range(400):
        s = g.sweep(s)
        if k >= 100 and k % 50 == 0:
            w.append(wall_density(s))
            c.append(C(s))
    return {"model": "background", "L": L, "walls": float(np.mean(w)), "cid": float(np.mean(c))}


def main():
    done = set()
    if os.path.exists(OUT):
        for line in open(OUT):
            r = json.loads(line)
            done.add((r["model"], r["L"], r.get("seed", -1)))
    for L in (256, 512, 1024):
        bernoulli_reference(L * L)
    t0 = time.time()
    jobs = [r for r in RUNS if r not in done]
    jobs.sort(key=lambda r: -(r[1] ** 2 * T_MAX[r[0]] / MCS_PER_SWEEP[r[0]]))  # longest first
    with Pool(2) as pool:
        bg = [L for L in (256, 512, 1024) if ("background", L, -1) not in done]
        for r in pool.imap_unordered(background, bg):
            with open(OUT, "a") as f:
                f.write(json.dumps(r) + "\n")
            print(f"background L={r['L']}: walls {r['walls']:.5f} cid {r['cid']:.5f}", flush=True)
        for n, r in enumerate(pool.imap_unordered(job, jobs), 1):
            with open(OUT, "a") as f:
                f.write(json.dumps(r) + "\n")
            print(f"[{time.time() - t0:6.0f}s] {n}/{len(jobs)} {r['model']:8s} L={r['L']} "
                  f"walls(end)={r['walls'][-1]:.4f} cid(end)={r['cid'][-1]:.4f} ({r['seconds']:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
