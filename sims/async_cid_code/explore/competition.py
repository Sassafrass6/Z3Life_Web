"""Life-Seeds competition under alpha-asynchronous updating, with optional mutual inhibition.

States: 0 empty, 1 Life species, 2 Seeds species. Life cells follow B3/S23 counting only Life
neighbours; Seeds cells follow B2/S counting only Seeds neighbours. An empty cell eligible for both
births stays empty. Variants (none depends on alpha):
  free      no further interaction (space competition only)
  inhibS    a Seeds birth also needs zero Life neighbours
  inhibL    a Life birth also needs zero Seeds neighbours
  inhib2    both
Experiments:
  front     Strip Lx x Ly; left half Life soup (d = 0.35), right half Seeds soup (d = 0.30). The
            Life region's width W (columns where Life outnumbers Seeds) is tracked; interface
            velocity v = (dW/dtau) / 2 (two interfaces), positive when Life invades.
  bulk      L x L, three initial conditions (life_rich, seeds_rich, mixed), late-time densities
            and activities per species.
Usage: python competition.py front|bulk [variant ...]   -> front.jsonl / bulk.jsonl
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np

SHIFTS = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
VARIANTS = ("free", "inhibS", "inhibL", "inhib2")


def nb(x):
    x = x.astype(np.int8)
    return sum(np.roll(np.roll(x, a, 0), b, 1) for a, b in SHIFTS)


def make_rule(variant):
    def rule(s):
        nl, ns = nb(s == 1), nb(s == 2)
        e = s == 0
        bl = e & (nl == 3)
        bs = e & (ns == 2)
        if variant in ("inhibL", "inhib2"):
            bl &= ns == 0
        if variant in ("inhibS", "inhib2"):
            bs &= nl == 0
        out = np.zeros_like(s)
        out[(s == 1) & ((nl == 2) | (nl == 3))] = 1
        out[bl & ~bs] = 1
        out[bs & ~bl] = 2
        return out
    return rule


def seed_rng(*parts):
    return np.random.default_rng(abs(hash(tuple(str(p) for p in parts))) % (2 ** 32) if False else
                                 sum((i + 1) * sum(map(ord, str(p))) * 7919 for i, p in enumerate(parts)))


# ---------------- front ----------------
FRONT_LX, FRONT_LY, FRONT_TMAX = 512, 128, 1500


def front_job(args):
    variant, alpha, seed = args
    rng = seed_rng("front", variant, round(alpha, 3), seed)
    rule = make_rule(variant)
    s = np.zeros((FRONT_LY, FRONT_LX), np.int8)
    h = FRONT_LX // 2
    s[:, :h] = (rng.random((FRONT_LY, h)) < 0.35).astype(np.int8)
    s[:, h:] = 2 * (rng.random((FRONT_LY, FRONT_LX - h)) < 0.30).astype(np.int8)
    n_steps = int(np.ceil(FRONT_TMAX / alpha))
    every = max(1, int(round(5 / alpha)))
    ts, ws, dls, dss = [], [], [], []
    for t in range(1, n_steps + 1):
        s = np.where(rng.random(s.shape) < alpha, rule(s), s).astype(np.int8)
        if t % every == 0:
            cl, cs = (s == 1).sum(0), (s == 2).sum(0)
            ts.append(t * alpha); ws.append(int((cl > cs).sum()))
            dls.append(float((s == 1).mean())); dss.append(float((s == 2).mean()))
            if ws[-1] in (0, FRONT_LX) or (dss[-1] == 0 and t * alpha > 50):
                break
    ts, ws = np.array(ts), np.array(ws, float)
    m = (ts >= 30) & (ws > 0.08 * FRONT_LX) & (ws < 0.92 * FRONT_LX)
    v = float(np.polyfit(ts[m], ws[m], 1)[0] / 2) if m.sum() >= 5 else np.nan
    return {"variant": variant, "alpha": alpha, "seed": seed, "v": v, "n_fit": int(m.sum()),
            "t_end": float(ts[-1]), "W_end": float(ws[-1]), "dL_end": dls[-1], "dS_end": dss[-1],
            "t": ts[::4].tolist(), "W": ws[::4].tolist()}


# ---------------- bulk ----------------
BULK_L, BULK_T = 128, 2000
INITS = {"life_rich": [0.65, 0.30, 0.05], "seeds_rich": [0.65, 0.05, 0.30], "mixed": [0.6, 0.2, 0.2]}


def bulk_job(args):
    variant, alpha, init, seed, L = args
    rng = seed_rng("bulk", variant, round(alpha, 3), init, seed, L)
    rule = make_rule(variant)
    s = rng.choice(3, size=(L, L), p=INITS[init]).astype(np.int8)
    n_steps = int(np.ceil(BULK_T / alpha))
    sample = set(np.linspace(int(0.75 * n_steps), n_steps, 25).astype(int).tolist())
    acc = []
    for t in range(1, n_steps + 1):
        s = np.where(rng.random(s.shape) < alpha, rule(s), s).astype(np.int8)
        if t in sample:
            p = rule(s)
            ch = p != s
            acc.append({"dL": float((s == 1).mean()), "dS": float((s == 2).mean()),
                        "chiL": float((ch & ((s == 1) | (p == 1))).mean()),
                        "chiS": float((ch & ((s == 2) | (p == 2))).mean())})
        if t % 100 == 0 and not (rule(s) != s).any():
            break
    mean = {k: float(np.mean([r[k] for r in acc])) for k in acc[0]} if acc else \
        {"dL": float((s == 1).mean()), "dS": float((s == 2).mean()), "chiL": 0.0, "chiS": 0.0}
    return {"variant": variant, "alpha": alpha, "init": init, "seed": seed, "L": L, **mean}


if __name__ == "__main__":
    exp = sys.argv[1]
    variants = sys.argv[2:] or list(VARIANTS)
    if exp == "front":
        jobs = [(v, round(a, 3), sd) for v in variants for a in np.arange(0.40, 0.9001, 0.02) for sd in (0, 1)]
        fn, out = front_job, "front.jsonl"
    else:
        jobs = [(v, round(a, 3), init, 0, BULK_L) for v in variants for a in np.arange(0.40, 1.0001, 0.02)
                for init in INITS]
        fn, out = bulk_job, "bulk.jsonl"
    t0 = time.time()
    with Pool(2) as p, open(out, "a") as fh:
        for k, r in enumerate(p.imap_unordered(fn, jobs), 1):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            if k % 20 == 0:
                print(f"[{time.time() - t0:5.0f}s] {k}/{len(jobs)}", flush=True)
