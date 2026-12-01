"""Locate alpha_c: active fraction rho_a(t) from a random soup (density 0.35)
at L = 512 for alphas near the transition. At alpha_c, rho_a(t) is a pure
power law; its local slope -d ln rho_a / d ln t is flat at late times."""
import json
from multiprocessing import Pool
import numpy as np
from asynclife import step

L, T = 512, 40000
ALPHAS = [0.900, 0.903, 0.906, 0.909, 0.912, 0.915]
EDGES = np.unique(np.round(np.geomspace(1, T, 40)).astype(int))


def job(args):
    alpha, seed = args
    rng = np.random.default_rng(seed)
    s = rng.random((L, L)) < 0.35
    acc = np.zeros(len(EDGES) - 1); cnt = np.zeros(len(EDGES) - 1)
    for t in range(1, T + 1):
        s, a = step(s, alpha, rng)
        b = np.searchsorted(EDGES, t, side="right") - 1
        if 0 <= b < len(acc):
            acc[b] += a; cnt[b] += 1
        if a == 0:
            break
    return alpha, seed, (acc / np.maximum(cnt, 1)).tolist(), t


if __name__ == "__main__":
    jobs = [(a, s) for a in ALPHAS for s in range(2)]
    with Pool(2) as p:
        res = p.map(job, jobs)
    tm = np.sqrt(EDGES[1:] * EDGES[:-1])
    out = {"t": tm.tolist(), "runs": res}
    json.dump(out, open("alpha_c_scan.json", "w"))
    for a in ALPHAS:
        r = np.mean([x[2] for x in res if x[0] == a], axis=0)
        ends = [x[3] for x in res if x[0] == a]
        lt, lr = np.log(tm), np.log(np.maximum(r, 1e-9))
        loc = -(lr[2:] - lr[:-2]) / (lt[2:] - lt[:-2])
        sel = (tm[1:-1] > 200) & (r[1:-1] > 0)
        print(f"alpha={a:.3f} rho_a(t~1e2,1e3,1e4,3e4)= " +
              " ".join(f"{np.interp(np.log(x), lt, r):.4f}" for x in (1e2, 1e3, 1e4, 3e4)) +
              f" | local exponent t>200: " + " ".join(f"{v:.2f}" for v in loc[sel][::3]) + f" | ended {ends}")
