"""Coarsening runs that record the structure factor S(k) and pair correlation C(r).

Same models, temperatures and sizes as run_coarsen.py (L = 1024 x1, 512 x2;
Kawasaki also 256 x2), without CID. At each log-spaced time:
  walls    fraction of unlike nearest-neighbour bonds
  S(k)     |FFT(s - <s>)|^2 / N, radially averaged in shells of width 2*pi/L
  C(r)     normalized pair correlation (C(0) = 1), radially averaged in
           unit shells, from the inverse FFT of S
For the Ising models, the S(k) of an equilibrated single domain (thermal
background) is recorded too and later subtracted.
Output: structure_results.npz (one entry set per run).
"""
import time
from multiprocessing import Pool

import numpy as np

from models import Anneal, Glauber, Kawasaki, Voter, wall_density

T_ISING = 1.2
T_MAX = {"glauber": 5000, "voter": 5000, "anneal": 5000, "kawasaki": 20000}
MCS_PER_SWEEP = {"glauber": 1, "voter": 1, "anneal": 1, "kawasaki": 2}
RUNS = [(m, L, s) for m in ["kawasaki", "glauber", "voter", "anneal"]
        for L, ns in [(1024, 1), (512, 2)] for s in range(ns)] + [("kawasaki", 256, s) for s in range(2)]


def shells(L):
    f = np.fft.fftfreq(L) * L
    kx, ky = np.meshgrid(f, f, indexing="ij")
    kn = np.sqrt(kx ** 2 + ky ** 2)
    kidx = np.rint(kn).astype(int)
    kcount = np.bincount(kidx.ravel())
    x = np.minimum(np.arange(L), L - np.arange(L))
    rx, ry = np.meshgrid(x, x, indexing="ij")
    ridx = np.rint(np.sqrt(rx ** 2 + ry ** 2)).astype(int)
    rcount = np.bincount(ridx.ravel())
    nk = L // 2
    return kidx, kcount, ridx, rcount, nk


def measure(s, sh):
    kidx, kcount, ridx, rcount, nk = sh
    x = s.astype(np.float64)
    x -= x.mean()
    F = np.fft.fft2(x)
    P = (np.abs(F) ** 2) / x.size
    Sk = np.bincount(kidx.ravel(), P.ravel()) / np.maximum(kcount, 1)
    G = np.fft.ifft2(P).real  # sum_x x(x)x(x+r) / N  (circular)
    G /= G[0, 0]
    Cr = np.bincount(ridx.ravel(), G.ravel()) / np.maximum(rcount, 1)
    return Sk[: nk + 1], Cr[: nk + 1]


def make(model, L, rng):
    return {"glauber": lambda: Glauber(L, T_ISING, rng), "kawasaki": lambda: Kawasaki(L, T_ISING, rng),
            "voter": lambda: Voter(L, rng), "anneal": lambda: Anneal()}[model]()


def job(args):
    model, L, seed = args
    rng = np.random.default_rng(77_000 * L + 100 * seed + sum(map(ord, model)))
    sh = shells(L)
    dyn = make(model, L, rng)
    mps = MCS_PER_SWEEP[model]
    n_sweeps = T_MAX[model] // mps
    times = sorted(set(np.unique(np.round(np.geomspace(1, n_sweeps, 24)).astype(int)).tolist()))
    s = np.ones((L, L), np.int8)
    s.ravel()[rng.permutation(L * L)[: L * L // 2]] = -1
    out = {"t": [], "walls": [], "Sk": [], "Cr": [], "m": []}
    t0 = time.time()
    for k in range(1, n_sweeps + 1):
        s = dyn.sweep(s)
        if k in times:
            Sk, Cr = measure(s, sh)
            out["t"].append(k * mps)
            out["walls"].append(wall_density(s))
            out["Sk"].append(Sk)
            out["Cr"].append(Cr)
            out["m"].append(float(s.mean()))
    return model, L, seed, {k: np.array(v) for k, v in out.items()}, time.time() - t0


def background(L):
    rng = np.random.default_rng(L + 1)
    g = Glauber(L, T_ISING, rng)
    s = np.ones((L, L), np.int8)
    sh = shells(L)
    Sks, ws = [], []
    for k in range(400):
        s = g.sweep(s)
        if k >= 100 and k % 25 == 0:
            Sks.append(measure(s, sh)[0])
            ws.append(wall_density(s))
    return L, np.mean(Sks, axis=0), float(np.mean(ws))


def main():
    save = {}
    t0 = time.time()
    with Pool(2) as pool:
        for L, Sk, w in pool.imap_unordered(background, [256, 512, 1024]):
            save[f"bg_{L}_Sk"] = Sk
            save[f"bg_{L}_walls"] = w
        for model, L, seed, out, sec in pool.imap_unordered(job, RUNS):
            for k, v in out.items():
                save[f"{model}_{L}_{seed}_{k}"] = v
            print(f"[{time.time() - t0:6.0f}s] {model:8s} L={L} seed={seed} ({sec:.0f}s)", flush=True)
            np.savez_compressed("structure_results.npz", **save)
    print("done")


if __name__ == "__main__":
    main()
