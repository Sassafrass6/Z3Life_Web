"""Coordination-order rock-paper-scissors, version 2: colour-blind Life body, triangle sets newborn types.

States: 0 empty, 1 A, 2 B, 3 C. Live/dead dynamics are colour-blind Life (B3/S23 counting all
live cells): an empty cell with exactly 3 live neighbours is born; a live cell with 2 or 3 live
neighbours survives and keeps its type. A newborn's type is drawn from the triangle point
(w_A, w_B, w_C): vertex A -> every newborn is A; edge AB -> A or B; centre -> equal mix.
Cyclic attacks with different coordination orders override survival (applied on the prey's update):
  A converts B (one update):  a B cell with >= 3 A neighbours becomes A.
  B kills C (two updates):    a C cell with >= 3 B neighbours dies; the gap is refilled by a
                              later birth, whose type is drawn from w.
  C converts A (pincer):      an A cell becomes C if, along one of the four axes through it, both
                              opposite neighbours became C in the previous step.
Updating: alpha-asynchronous with a fixed synchrony rate alpha (not part of the rule).
Per-species activity actX = fraction of cells per step that flip into or out of X.
Usage: python rps2.py <alpha> [n_div]   -> rps2_a<alpha>.jsonl
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np

from rps import AXES, nb, roll, triangle

L, T_EFF = 128, 1000
INIT = [0.4, 0.2, 0.2, 0.2]


def propose(s, fresh_c, w, rng):
    live = s > 0
    n = nb(live)
    nA, nB = nb(s == 1), nb(s == 2)
    out = np.where(live & ((n == 2) | (n == 3)), s, 0).astype(np.int8)
    born = (~live) & (n == 3)
    out[born] = rng.choice(np.array([1, 2, 3], np.int8), size=int(born.sum()), p=w)
    out[(s == 2) & (nA >= 3)] = 1
    out[(s == 3) & (nB >= 3)] = 0
    pincer = np.zeros_like(live)
    for (a1, b1), (a2, b2) in AXES:
        pincer |= roll(fresh_c, -a1, -b1) & roll(fresh_c, -a2, -b2)
    out[(s == 1) & pincer] = 3
    return out


def run(args):
    alpha, w, seed = args
    w = np.array(w, float)
    rng = np.random.default_rng(int(alpha * 1e4) * 1_000_003 + int(round(w[0] * 1000)) * 7919
                                + int(round(w[1] * 1000)) * 101 + seed + 17)
    s = rng.choice(4, size=(L, L), p=INIT).astype(np.int8)
    fresh_c = np.zeros((L, L), bool)
    n_steps = int(np.ceil(T_EFF / alpha))
    sample = set(np.linspace(int(0.75 * n_steps), n_steps, 25).astype(int).tolist())
    acc = []
    for t in range(1, n_steps + 1):
        prop = propose(s, fresh_c, w, rng)
        new = np.where(rng.random(s.shape) < alpha, prop, s).astype(np.int8)
        fresh_c = (new == 3) & (s != 3)
        if t in sample:
            ch = new != s
            acc.append([float((new == v).mean()) for v in (1, 2, 3)]
                       + [float((ch & ((s == v) | (new == v))).mean()) for v in (1, 2, 3)])
        s = new
        if not s.any():
            break
    m = np.array(acc).mean(0) if acc else np.zeros(6)
    return {"alpha": alpha, "w": w.tolist(), "seed": seed, "dA": m[0], "dB": m[1], "dC": m[2],
            "actA": m[3], "actB": m[4], "actC": m[5]}


if __name__ == "__main__":
    alpha = float(sys.argv[1])
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    with Pool(2) as pool, open(f"rps2_a{alpha}.jsonl", "w") as fh:
        for r in pool.imap_unordered(run, [(alpha, w, 0) for w in triangle(n)]):
            fh.write(json.dumps(r) + "\n")
