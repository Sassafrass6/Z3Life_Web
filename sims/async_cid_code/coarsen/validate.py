"""Sublattice-parallel models vs plain random-sequential versions (L = 64).

Wall density at a few times, averaged over 6 runs, must agree within noise.
"""
import math
import numpy as np
from models import Glauber, Kawasaki, Voter, wall_density

L, T = 64, 1.2
NB = [(1, 0), (-1, 0), (0, 1), (0, -1)]


def h(s, i, j):
    return s[(i + 1) % L, j] + s[i - 1, j] + s[i, (j + 1) % L] + s[i, j - 1]


def seq_glauber(s, rng):
    for _ in range(L * L):
        i, j = rng.integers(L), rng.integers(L)
        dE = 2 * s[i, j] * h(s, i, j)
        if rng.random() < 1 / (1 + math.exp(dE / T)):
            s[i, j] = -s[i, j]
    return s


def seq_voter(s, rng):
    for _ in range(L * L):
        i, j = rng.integers(L), rng.integers(L)
        di, dj = NB[rng.integers(4)]
        s[i, j] = s[(i + di) % L, (j + dj) % L]
    return s


def seq_kawasaki(s, rng):  # L^2 attempts = 1 MCS
    for _ in range(L * L):
        i, j = rng.integers(L), rng.integers(L)
        di, dj = NB[rng.integers(2) * 2]  # (1,0) or (0,1)
        k, l = (i + di) % L, (j + dj) % L
        if s[i, j] == s[k, l]:
            continue
        hi = h(s, i, j) - s[k, l]
        hj = h(s, k, l) - s[i, j]
        dE = (s[i, j] - s[k, l]) * (hi - hj)
        if rng.random() < 1 / (1 + math.exp(dE / T)):
            s[i, j], s[k, l] = s[k, l], s[i, j]
    return s


def run(kind, parallel, checks, nrun=6):
    out = []
    for seed in range(nrun):
        rng = np.random.default_rng(seed)
        s = np.ones((L, L), np.int64)
        s.ravel()[rng.permutation(L * L)[: L * L // 2]] = -1
        if parallel:
            s = s.astype(np.int8)
            dyn = {"glauber": Glauber(L, T, rng), "voter": Voter(L, rng), "kawasaki": Kawasaki(L, T, rng)}[kind]
        mcs_per = 2 if (parallel and kind == "kawasaki") else 1
        row, t = [], 0
        while t < max(checks):
            s = dyn.sweep(s) if parallel else {"glauber": seq_glauber, "voter": seq_voter, "kawasaki": seq_kawasaki}[kind](s, rng)
            t += mcs_per
            if t in checks:
                row.append(wall_density(s))
        out.append(row)
    out = np.array(out)
    return out.mean(0), out.std(0) / np.sqrt(nrun)


for kind, checks in [("glauber", (4, 20, 60)), ("voter", (4, 20, 60)), ("kawasaki", (4, 20, 60))]:
    for par in (False, True):
        m, e = run(kind, par, checks)
        print(f"{kind:9s} {'parallel  ' if par else 'sequential'} walls at t={checks}: "
              + "  ".join(f"{a:.4f}±{b:.4f}" for a, b in zip(m, e)), flush=True)
