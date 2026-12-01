"""Quick screen for alpha-asynchronous Life-like models with several order parameters.
None of the rules depends on alpha; alpha only sets the per-step update probability.

Models (states are small integers):
  life        B3/S23. Extra observable: stripe order psi (labyrinth).
  immig       Immigration: 0 dead, 1 red, 2 blue. Live/dead exactly as Life; a newborn takes the
              majority colour of its 3 parents; survivors keep their colour.
  immig_conv  As immig, but a survivor switches to the strict-majority colour of its live neighbours.
  lifeseeds   0 empty, 1 Life species (B3/S23 counting only Life neighbours), 2 Seeds species (B2/S
              counting only Seeds neighbours). An empty cell eligible for both births stays empty.
  brain       Brian's Brain: 0 off, 1 on, 2 dying. off -> on with exactly 2 on-neighbours;
              on -> dying; dying -> off.
Observables, averaged over the last quarter of the run: densities, activity chi (fraction of cells
the rule would change), and model-specific orders (stripe psi, colour segregation phi).
Output: screen.jsonl
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np

L = 128
T_EFF = 2000
ALPHAS = [round(x, 2) for x in np.arange(0.05, 1.0001, 0.05)]
SHIFTS = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def nb(x):
    x = x.astype(np.int8)
    return sum(np.roll(np.roll(x, a, 0), b, 1) for a, b in SHIFTS)


def rule_life(s):
    n = nb(s == 1)
    return (((s == 0) & (n == 3)) | ((s == 1) & ((n == 2) | (n == 3)))).astype(np.int8)


def rule_immig(s, convert=False):
    live = s > 0
    n = nb(live)
    nr = nb(s == 1)
    nbl = n - nr
    born = (~live) & (n == 3)
    surv = live & ((n == 2) | (n == 3))
    out = np.where(born, np.where(nr >= 2, 1, 2), np.where(surv, s, 0)).astype(np.int8)
    if convert:
        flip_to_r = surv & (s == 2) & (nr > nbl)
        flip_to_b = surv & (s == 1) & (nbl > nr)
        out[flip_to_r] = 1
        out[flip_to_b] = 2
    return out


def rule_lifeseeds(s):
    nl, ns = nb(s == 1), nb(s == 2)
    bl, bs = (s == 0) & (nl == 3), (s == 0) & (ns == 2)
    out = np.zeros_like(s)
    out[(s == 1) & ((nl == 2) | (nl == 3))] = 1
    out[bl & ~bs] = 1
    out[bs & ~bl] = 2
    return out


def rule_brain(s):
    n = nb(s == 1)
    out = np.zeros_like(s)
    out[(s == 0) & (n == 2)] = 1
    out[s == 1] = 2
    return out


def stripe_order(s):
    """Excess probability that a live cell sits in a period-2 stripe (same state along one axis,
    opposite state across it), over a site-shuffled copy of the same density."""
    x = (s > 0)

    def frac(y):
        up, dn = np.roll(y, 1, 0), np.roll(y, -1, 0)
        lf, rt = np.roll(y, 1, 1), np.roll(y, -1, 1)
        vert = (up == y) & (dn == y) & (lf != y) & (rt != y)
        horz = (lf == y) & (rt == y) & (up != y) & (dn != y)
        return float((vert | horz).mean())
    rng = np.random.default_rng(0)
    return frac(x) - frac(rng.permutation(x.ravel()).reshape(x.shape))


def colour_order(s):
    """Colour segregation among adjacent live cells: (P_same - P_same,random) / (1 - P_same,random)."""
    r, b = s == 1, s == 2
    same = diff = 0
    for a, c in [(0, 1), (1, 0), (1, 1), (1, -1)]:
        r2, b2 = np.roll(np.roll(r, a, 0), c, 1), np.roll(np.roll(b, a, 0), c, 1)
        same += (r & r2).sum() + (b & b2).sum()
        diff += (r & b2).sum() + (b & r2).sum()
    if same + diff == 0:
        return np.nan
    pr = r.sum() / max(1, (r | b).sum())
    base = pr ** 2 + (1 - pr) ** 2
    return float(((same / (same + diff)) - base) / (1 - base)) if base < 1 else np.nan


MODELS = {
    "life": (rule_life, {0: 0.65, 1: 0.35}),
    "immig": (lambda s: rule_immig(s), {0: 0.65, 1: 0.175, 2: 0.175}),
    "immig_conv": (lambda s: rule_immig(s, convert=True), {0: 0.65, 1: 0.175, 2: 0.175}),
    "lifeseeds": (rule_lifeseeds, {0: 0.5, 1: 0.3, 2: 0.2}),
    "brain": (rule_brain, {0: 0.6, 1: 0.2, 2: 0.2}),
}


def job(args):
    model, alpha, seed = args
    rule, init = MODELS[model]
    rng = np.random.default_rng(hash((model, alpha, seed)) % (2 ** 32) if False else
                                (sum(map(ord, model)) * 1_000_003 + int(round(alpha * 1e4)) * 101 + seed))
    s = rng.choice(list(init), size=(L, L), p=list(init.values())).astype(np.int8)
    n_steps = int(np.ceil(T_EFF / alpha))
    sample = set(np.linspace(int(0.75 * n_steps), n_steps, 25).astype(int).tolist())
    acc = []
    absorbed = None
    t0 = time.time()
    for t in range(1, n_steps + 1):
        prop = rule(s)
        upd = rng.random(s.shape) < alpha
        s = np.where(upd, prop, s).astype(np.int8)
        if t in sample or t == n_steps:
            prop = rule(s)
            chi = float((prop != s).mean())
            row = {"chi": chi}
            for v in range(1, 3):
                row[f"d{v}"] = float((s == v).mean())
            if model == "life":
                row["psi"] = stripe_order(s)
            if model.startswith("immig"):
                row["phi"] = colour_order(s)
            acc.append(row)
        if t % 50 == 0 and not (rule(s) != s).any():
            absorbed = t * alpha
            break
    keys = acc[0].keys() if acc else []
    mean = {k: float(np.nanmean([r[k] for r in acc])) if acc else 0.0 for k in keys}
    return {"model": model, "alpha": alpha, "seed": seed, "absorbed_teff": absorbed, "L": L,
            "seconds": round(time.time() - t0, 1), **mean}


if __name__ == "__main__":
    models = sys.argv[1:] or list(MODELS)
    jobs = [(m, a, 0) for m in models for a in ALPHAS]
    t0 = time.time()
    with Pool(2) as p, open("screen.jsonl", "a") as fh:
        for k, r in enumerate(p.imap_unordered(job, jobs), 1):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            if k % 10 == 0:
                print(f"[{time.time() - t0:5.0f}s] {k}/{len(jobs)}", flush=True)
