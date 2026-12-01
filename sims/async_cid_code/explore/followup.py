"""Follow-ups to screen.py.

A. lifeseeds, fine alpha grid 0.60-0.80, L = 128 and 256, two initial compositions
   (Life-rich 0.30/0.05 and Seeds-rich 0.05/0.30) to test for hysteresis, with activity per species.
B. ladder: three species, Life (1), Seeds (2), Brian's Brain (3 = on, 4 = dying), each counting only
   its own (firing) neighbours; an empty cell eligible for more than one birth stays empty.
   Coarse alpha grid 0.05-1.0.
Output: followup.jsonl
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np

from screen import nb, rule_lifeseeds

T_EFF = 2000


def rule_ladder(s):
    nl, ns, nbr = nb(s == 1), nb(s == 2), nb(s == 3)
    e = s == 0
    bl, bs, bb = e & (nl == 3), e & (ns == 2), e & (nbr == 2)
    k = bl.astype(int) + bs + bb
    out = np.zeros_like(s)
    out[(s == 1) & ((nl == 2) | (nl == 3))] = 1
    out[bl & (k == 1)] = 1
    out[bs & (k == 1)] = 2
    out[bb & (k == 1)] = 3
    out[s == 3] = 4
    return out


def species_of(x):
    return np.where(x >= 3, 3, x)


def job(args):
    model, alpha, L, init, seed = args
    rule = rule_lifeseeds if model == "lifeseeds" else rule_ladder
    rng = np.random.default_rng(int(alpha * 1e4) * 7919 + L * 31 + seed * 101 + sum(map(ord, model + init)))
    if model == "lifeseeds":
        p = {"life_rich": [0.65, 0.30, 0.05], "seeds_rich": [0.65, 0.05, 0.30]}[init]
        s = rng.choice(3, size=(L, L), p=p).astype(np.int8)
    else:
        s = rng.choice(5, size=(L, L), p=[0.45, 0.2, 0.15, 0.1, 0.1]).astype(np.int8)
    n_steps = int(np.ceil(T_EFF / alpha))
    sample = set(np.linspace(int(0.75 * n_steps), n_steps, 25).astype(int).tolist())
    acc, absorbed = [], None
    for t in range(1, n_steps + 1):
        prop = rule(s)
        s = np.where(rng.random(s.shape) < alpha, prop, s).astype(np.int8)
        if t in sample:
            prop = rule(s)
            ch = prop != s
            sp, spp = species_of(s), species_of(prop)
            row = {"chi": float(ch.mean())}
            for v, name in [(1, "L"), (2, "S"), (3, "B")]:
                row[f"d{name}"] = float((sp == v).mean())
                row[f"chi{name}"] = float((ch & ((sp == v) | (spp == v))).mean())
            acc.append(row)
        if t % 50 == 0 and not (rule(s) != s).any():
            absorbed = t * alpha
            break
    mean = {k: float(np.mean([r[k] for r in acc])) for k in acc[0]} if acc else {}
    return {"model": model, "alpha": alpha, "L": L, "init": init, "seed": seed, "absorbed_teff": absorbed, **mean}


if __name__ == "__main__":
    jobs = []
    if "A" in sys.argv[1:] or len(sys.argv) == 1:
        jobs += [("lifeseeds", round(a, 2), L, init, 0) for L in (128, 256) for init in ("life_rich", "seeds_rich")
                 for a in np.arange(0.60, 0.8001, 0.02)]
    if "B" in sys.argv[1:] or len(sys.argv) == 1:
        jobs += [("ladder", round(a, 2), 128, "mixed", 0) for a in np.arange(0.05, 1.0001, 0.05)]
    t0 = time.time()
    with Pool(2) as p, open("followup.jsonl", "a") as fh:
        for k, r in enumerate(p.imap_unordered(job, jobs), 1):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            if k % 10 == 0:
                print(f"[{time.time() - t0:5.0f}s] {k}/{len(jobs)}", flush=True)
