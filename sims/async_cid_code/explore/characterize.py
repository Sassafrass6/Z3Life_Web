"""Characterize the first-order Life-Seeds switch (variant 'free').

A. Fine interface velocity: alpha 0.64-0.74 (step 0.01), strip heights Ly = 128 and 256, 4 seeds.
B. Hysteresis branches with CID: L = 256, alpha 0.40-1.00 (step 0.02), Life-rich and Seeds-rich
   starts, 2000 updates per cell. At the end: densities and activities per species, and the
   LZ77 (CID) and ctx12 code lengths of the occupancy field (either species live) with their
   site-shuffled ratios R.
Output: char_front.jsonl, char_branch.jsonl
"""
import json
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

import competition as C

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "compress"))
from compressors import all_static  # noqa: E402


def front_fine(args):
    alpha, ly, seed = args
    C.FRONT_LY = ly
    r = C.front_job(("free", alpha, seed))
    r["Ly"] = ly
    return r


def branch(args):
    alpha, init, seed = args
    rng = C.seed_rng("branch", round(alpha, 3), init, seed)
    rule = C.make_rule("free")
    L = 256
    s = rng.choice(3, size=(L, L), p=C.INITS[init]).astype(np.int8)
    n_steps = int(np.ceil(C.BULK_T / alpha))
    for t in range(1, n_steps + 1):
        s = np.where(rng.random(s.shape) < alpha, rule(s), s).astype(np.int8)
    p = rule(s)
    ch = p != s
    occ = (s > 0).astype(np.uint8)
    srng = np.random.default_rng(seed + 7)
    K = all_static(occ)
    Ks = all_static(srng.permutation(occ.ravel()).reshape(L, L)) if 0 < occ.sum() < occ.size else None
    return {"alpha": alpha, "init": init, "seed": seed,
            "dL": float((s == 1).mean()), "dS": float((s == 2).mean()),
            "chiL": float((ch & ((s == 1) | (p == 1))).mean()), "chiS": float((ch & ((s == 2) | (p == 2))).mean()),
            "K_lz77": K["lz77"], "K_ctx12": K["ctx12"],
            "R_lz77": K["lz77"] / Ks["lz77"] if Ks else None, "R_ctx12": K["ctx12"] / Ks["ctx12"] if Ks else None}


if __name__ == "__main__":
    t0 = time.time()
    with Pool(2) as p:
        if "A" in sys.argv[1:]:
            jobs = [(round(a, 3), ly, sd) for ly in (128, 256) for a in np.arange(0.64, 0.7401, 0.01) for sd in range(4)]
            with open("char_front.jsonl", "w") as fh:
                for r in p.imap_unordered(front_fine, jobs):
                    fh.write(json.dumps(r) + "\n")
            print(f"A done {time.time() - t0:.0f}s", flush=True)
        if "B" in sys.argv[1:]:
            jobs = [(round(a, 3), init, 0) for a in np.arange(0.40, 1.0001, 0.02) for init in ("life_rich", "seeds_rich")]
            with open("char_branch.jsonl", "w") as fh:
                for r in p.imap_unordered(branch, jobs):
                    fh.write(json.dumps(r) + "\n")
            print(f"B done {time.time() - t0:.0f}s", flush=True)
