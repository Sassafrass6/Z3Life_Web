"""Coordination-order rock-paper-scissors with Life bodies, on a triangle of birth weights.

States: 0 empty, 1 A, 2 B, 3 C. Each species has a Life body (B3/S23 counting only its own kind).
Cyclic attacks, which need different numbers of coordinated updates (applied when the prey cell
is updated; an attack overrides survival):
  A eats B (one update):   a B cell with >= 3 A neighbours becomes A.
  B eats C (two updates):  a C cell with >= 3 B neighbours dies; the gap must then be refilled by
                           an ordinary B birth.
  C eats A (pincer):       an A cell becomes C if, along one of the four axes through it, both
                           opposite neighbours became C in the previous step.
Births: an empty cell with exactly 3 neighbours of species X is eligible for X. Each eligible
birth passes with probability p_X = w_X / max(w), where (w_A, w_B, w_C) is a point of the
triangle (barycentric, sum 1). If more than one passes, the cell stays empty.
  centre (1/3, 1/3, 1/3): every birth at full rate; vertex A: only A is born; edge AB: never C.
Updating: alpha-asynchronous with a fixed synchrony rate alpha (not part of the rule).

Per-species activity actX = fraction of cells per step that flip into or out of species X
(frozen debris has actX = 0).
Usage: python rps.py <alpha> [n_div]   -> rps_a<alpha>.jsonl, one line per triangle point
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np

SHIFTS = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]
AXES = [((-1, 0), (1, 0)), ((0, -1), (0, 1)), ((-1, -1), (1, 1)), ((-1, 1), (1, -1))]
L, T_EFF = 128, 1000
INIT = [0.4, 0.2, 0.2, 0.2]


def roll(x, a, b):
    return np.roll(np.roll(x, a, 0), b, 1)


def nb(x):
    x = x.astype(np.int8)
    return sum(roll(x, a, b) for a, b in SHIFTS)


def propose(s, fresh_c, p, rng):
    """Proposed next state of every cell (applied only where the cell is updated)."""
    nA, nB, nC = nb(s == 1), nb(s == 2), nb(s == 3)
    out = np.zeros_like(s)
    # Life bodies: survival among own kind
    out[(s == 1) & ((nA == 2) | (nA == 3))] = 1
    out[(s == 2) & ((nB == 2) | (nB == 3))] = 2
    out[(s == 3) & ((nC == 2) | (nC == 3))] = 3
    # attacks override survival
    out[(s == 2) & (nA >= 3)] = 1                    # A eats B
    out[(s == 3) & (nB >= 3)] = 0                    # B kills C (gap refilled by a B birth later)
    pincer = np.zeros_like(s, dtype=bool)
    for (a1, b1), (a2, b2) in AXES:
        pincer |= roll(fresh_c, -a1, -b1) & roll(fresh_c, -a2, -b2)
    out[(s == 1) & pincer] = 3                       # C eats A
    # gated births
    e = s == 0
    passed = []
    for v, n in ((1, nA), (2, nB), (3, nC)):
        passed.append(e & (n == 3) & (rng.random(s.shape) < p[v - 1]))
    k = passed[0].astype(np.int8) + passed[1] + passed[2]
    for v in (1, 2, 3):
        out[passed[v - 1] & (k == 1)] = v
    return out


def run(args):
    alpha, w, seed = args
    w = np.array(w, float)
    p = w / w.max()
    rng = np.random.default_rng(int(alpha * 1e4) * 1_000_003 + int(round(w[0] * 1000)) * 7919
                                + int(round(w[1] * 1000)) * 101 + seed)
    s = rng.choice(4, size=(L, L), p=INIT).astype(np.int8)
    fresh_c = np.zeros((L, L), bool)
    n_steps = int(np.ceil(T_EFF / alpha))
    sample = set(np.linspace(int(0.75 * n_steps), n_steps, 25).astype(int).tolist())
    acc = []
    t0 = time.time()
    for t in range(1, n_steps + 1):
        prop = propose(s, fresh_c, p, rng)
        upd = rng.random(s.shape) < alpha
        new = np.where(upd, prop, s).astype(np.int8)
        s_prev = s
        fresh_c = (new == 3) & (s != 3)
        changed = new != s
        s = new
        if t in sample:
            old = np.where(changed, s_prev, s)
            acc.append([float((s == v).mean()) for v in (1, 2, 3)] + [float(changed.mean())]
                       + [float((changed & ((old == v) | (s == v))).mean()) for v in (1, 2, 3)])
        if not s.any():
            break
    a = np.array(acc) if acc else np.zeros((1, 7))
    m = a.mean(0)
    return {"alpha": alpha, "w": w.tolist(), "seed": seed, "dA": m[0], "dB": m[1], "dC": m[2],
            "flip": m[3], "actA": m[4], "actB": m[5], "actC": m[6], "final": [float((s == v).mean()) for v in (1, 2, 3)],
            "seconds": round(time.time() - t0, 1)}


def triangle(n):
    return [(i / n, j / n, (n - i - j) / n) for i in range(n + 1) for j in range(n + 1 - i)]


if __name__ == "__main__":
    alpha = float(sys.argv[1])
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    jobs = [(alpha, w, 0) for w in triangle(n)]
    out = f"rps_a{alpha}.jsonl"
    t0 = time.time()
    with Pool(2) as pool, open(out, "w") as fh:
        for k, r in enumerate(pool.imap_unordered(run, jobs), 1):
            fh.write(json.dumps(r) + "\n"); fh.flush()
            if k % 11 == 0:
                print(f"[{time.time() - t0:5.0f}s] {k}/{len(jobs)}", flush=True)
