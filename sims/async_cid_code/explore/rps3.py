"""Coordination-order rock-paper-scissors, version 3: inherited species, triangle weights the attacks.

States: 0 empty, 1 A, 2 B, 3 C.
Body: colour-blind Life (B3/S23 on all live cells). A survivor keeps its species.
Births: an empty cell with exactly 3 live neighbours is born with the MAJORITY species of those three
        parents (2 or 3 of one kind); a 1-1-1 tie picks one of the three at random. Newborns can only
        be of a species already present nearby, so extinction of a species is absorbing.
Attacks (cyclic, different coordination orders), applied on the prey's update, each succeeding with
probability p_X = w_X / max(w) where (w_A, w_B, w_C) is the triangle point:
  A converts B (one update):  a B cell with >= 3 A neighbours becomes A          (prob p_A)
  B kills C (two updates):    a C cell with >= 3 B neighbours dies; the gap is
                              refilled later by inherited birth                  (prob p_B)
  C converts A (pincer):      an A cell becomes C if, along one of the four axes,
                              both opposite neighbours became C in the previous step (prob p_C)
Updating: alpha-asynchronous (each cell applies its proposal with probability alpha).

Measured over the last quarter of the run (tau = alpha * t up to T_EFF): species densities,
per-species activity, survival, and the CID of the 4-state configuration (LZ77 on the Hilbert scan,
normalised by a uniform 4-symbol random sequence, so 1 = incompressible), plus R = K / K(site shuffle).
Usage: python rps3.py <alpha> [seed]   -> rps3_paths.jsonl (appends)
"""
import json
import sys
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
from cid import cid_raw, hilbert_flatten  # noqa: E402

from rps import AXES, nb, roll  # noqa: E402

L, T_EFF = 128, 1000
INIT = [0.6, 0.4 / 3, 0.4 / 3, 0.4 / 3]
N_SAMPLES = 10


@lru_cache(maxsize=None)
def cid_ref(n):
    rng = np.random.default_rng(7)
    return float(np.mean([cid_raw(rng.integers(0, 4, n).astype(np.int8)) for _ in range(3)]))


def cid4(s, rng):
    x = hilbert_flatten(s.astype(np.uint8)).astype(np.int8)
    k = cid_raw(x) / cid_ref(x.size)
    ks = cid_raw(rng.permutation(x)) / cid_ref(x.size)
    return k, ks


def propose(s, fresh_c, p, rng):
    live = s > 0
    n = nb(live)
    nA, nB, nC = nb(s == 1), nb(s == 2), nb(s == 3)
    out = np.where(live & ((n == 2) | (n == 3)), s, 0).astype(np.int8)
    born = (~live) & (n == 3)
    child = np.zeros_like(s)
    child[nA >= 2] = 1
    child[nB >= 2] = 2
    child[nC >= 2] = 3
    tie = born & (child == 0)
    child[tie] = rng.integers(1, 4, int(tie.sum()))
    out[born] = child[born]
    u = rng.random(s.shape)
    out[(s == 2) & (nA >= 3) & (u < p[0])] = 1
    out[(s == 3) & (nB >= 3) & (u < p[1])] = 0
    pincer = np.zeros_like(live)
    for (a1, b1), (a2, b2) in AXES:
        pincer |= roll(fresh_c, -a1, -b1) & roll(fresh_c, -a2, -b2)
    out[(s == 1) & pincer & (u < p[2])] = 3
    return out


def run(args):
    alpha, w, seed = args
    w = np.array(w, float)
    p = w / w.max()
    rng = np.random.default_rng([int(round(alpha * 1e4)), *[int(round(x * 1e4)) for x in w], seed, 3])
    s = rng.choice(4, size=(L, L), p=INIT).astype(np.int8)
    fresh_c = np.zeros((L, L), bool)
    n_steps = int(np.ceil(T_EFF / alpha))
    sample = set(np.linspace(int(0.75 * n_steps), n_steps, N_SAMPLES).astype(int).tolist())
    acc, cids = [], []
    for t in range(1, n_steps + 1):
        prop = propose(s, fresh_c, p, rng)
        new = np.where(rng.random(s.shape) < alpha, prop, s).astype(np.int8)
        fresh_c = (new == 3) & (s != 3)
        if t in sample:
            ch = new != s
            acc.append([float((new == v).mean()) for v in (1, 2, 3)]
                       + [float((ch & ((s == v) | (new == v))).mean()) for v in (1, 2, 3)]
                       + [float(ch.mean())])
            cids.append(cid4(new, rng))
        s = new
    m = np.array(acc).mean(0)
    c = np.array(cids)
    return {"alpha": alpha, "w": [round(x, 4) for x in w.tolist()], "seed": seed,
            "dA": m[0], "dB": m[1], "dC": m[2], "actA": m[3], "actB": m[4], "actC": m[5], "act": m[6],
            "alive": [int((s == v).any()) for v in (1, 2, 3)],
            "cid": float(c[:, 0].mean()), "cid_shuf": float(c[:, 1].mean()),
            "R": float((c[:, 0] / np.maximum(c[:, 1], 1e-12)).mean())}


def paths(n_med=12, n_edge=10):
    """Points on the three medians (vertex -> centre -> opposite midpoint) and the three edges."""
    pts = {}

    def add(w, tag):
        key = tuple(round(x, 4) for x in w)
        pts.setdefault(key, set()).add(tag)

    for k, name in enumerate("ABC"):
        for i in range(n_med + 1):
            t = i / n_med
            w = [t / 2] * 3
            w[k] = 1 - t
            add(w, f"med{name}")
    for (a, b), name in zip([(0, 1), (1, 2), (2, 0)], ["AB", "BC", "CA"]):
        for i in range(n_edge + 1):
            t = i / n_edge
            w = [0.0] * 3
            w[a], w[b] = 1 - t, t
            add(w, f"edge{name}")
    return pts


if __name__ == "__main__":
    alpha = float(sys.argv[1])
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    jobs = [(alpha, list(w), seed) for w in paths()]
    with Pool(2) as pool, open("rps3_paths.jsonl", "a") as fh:
        for r in pool.imap_unordered(run, jobs):
            fh.write(json.dumps(r) + "\n")
            fh.flush()
