"""Spreading of an active patch's lineage inside a recorded RPS2 movie (every = 1 step).

  python analysis/activity_lineage.py D:/TriLife/runs/movies/<name>.json [--seeds 200] [--max-lag 800] [--out r.json]

Seed: one active patch at a random frame (connected active cells, 8-connected, periodic). Its lineage
S_{k+1} = (active cells at t+k+1) within one cell (Moore) of S_k. For each lag k: survival of the lineage,
mean number of cells, and R2(k) = mean squared distance of lineage cells from the seed centre (unwrapped
on the torus by following the lineage's centre step by step). Averaged over seeds (R2 over surviving
lineages, weighted by cells). Local slope of R2: 2 = ballistic, 1 = diffusive. Times in updates per cell.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy import ndimage

sys.path.insert(0, str(Path(__file__).resolve().parent))
from movie_analysis import active, load, periodic_label  # noqa: E402


def dilate_periodic(m):
    out = m.copy()
    for dr in (-1, 0, 1):
        for dc in (-1, 0, 1):
            if dr or dc:
                out |= np.roll(m, (dr, dc), (0, 1))
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("meta")
    p.add_argument("--seeds", type=int, default=200)
    p.add_argument("--max-lag", type=int, default=800)
    p.add_argument("--min-size", type=int, default=3)
    p.add_argument("--out")
    a = p.parse_args()
    h, X = load(a.meta)
    T, L = X.shape[0], h["L"]
    dt = h["every_steps"] * h["alpha_eff"]
    assert h["every_steps"] == 1, "lineages need every frame"
    K = min(a.max_lag, T - 2)
    rng = np.random.default_rng(1)
    acts = {}

    def act(t):
        if t not in acts:
            acts[t] = active(X[t])
            if len(acts) > K + 50:
                acts.pop(min(acts))
        return acts[t]
    starts = np.sort(rng.integers(0, T - 1 - K, a.seeds))
    surv = np.zeros(K + 1)
    ncell = np.zeros(K + 1)
    r2w = np.zeros(K + 1)
    r2n = np.zeros(K + 1)
    used = 0
    yy, xx = np.meshgrid(np.arange(L), np.arange(L), indexing="ij")
    for t0 in starts:
        a0 = act(t0)
        lab, n = periodic_label(a0)
        if n == 0:
            continue
        sizes = np.bincount(lab.ravel())[1:]
        cand = np.nonzero(sizes >= a.min_size)[0] + 1
        if len(cand) == 0:
            continue
        S = lab == rng.choice(cand)
        used += 1
        # centre of the seed (circular mean) and running unwrapped offset
        def centre(m):
            r, c = np.nonzero(m)
            th = 2 * np.pi / L
            return np.array([np.angle(np.exp(1j * th * r).mean()) / th % L, np.angle(np.exp(1j * th * c).mean()) / th % L])
        c_prev = centre(S)
        origin = c_prev.copy()
        shift = np.zeros(2)  # unwrapped displacement of the lineage centre from the origin
        for k in range(K + 1):
            if k:
                S = dilate_periodic(S) & act(t0 + k)
                if not S.any():
                    break
                c = centre(S)
                d = (c - c_prev + L / 2) % L - L / 2
                shift += d
                c_prev = c
            r, cidx = np.nonzero(S)
            # positions relative to the current centre, plus the centre's unwrapped shift from the origin
            dr = (r - c_prev[0] + L / 2) % L - L / 2 + shift[0]
            dc = (cidx - c_prev[1] + L / 2) % L - L / 2 + shift[1]
            surv[k] += 1
            ncell[k] += len(r)
            r2w[k] += (dr ** 2 + dc ** 2).sum()
            r2n[k] += len(r)
    lag = np.arange(K + 1) * dt
    R2 = np.where(r2n > 0, r2w / np.maximum(r2n, 1), np.nan)
    P = surv / max(used, 1)
    slope = np.full(K + 1, np.nan)
    ks = np.unique(np.round(np.geomspace(1, K, 40)).astype(int))
    lr = np.log(lag[ks]); lR = np.log(R2[ks] - R2[0] if R2[0] < R2[ks].min() else R2[ks])
    for i in range(2, len(ks) - 2):
        if P[ks[i + 2]] * used >= 10:
            slope[ks[i]] = np.polyfit(lr[i - 2:i + 3], lR[i - 2:i + 3], 1)[0]
    show = [k for k in (1, 2, 5, 10, 20, 50, 100, 200, 400, 800) if k <= K]
    print(f"{Path(a.meta).stem}: {used} seed patches, dt = {dt:.3f}")
    print("  lag (upd/cell)    " + " ".join(f"{lag[k]:7.1f}" for k in show))
    print("  lineage survival  " + " ".join(f"{P[k]:7.3f}" for k in show))
    print("  cells (survivors) " + " ".join(f"{ncell[k] / max(surv[k], 1):7.1f}" for k in show))
    print("  R2 (cells^2)      " + " ".join(f"{R2[k]:7.1f}" for k in show))
    print("  local slope       " + " ".join(f"{slope[k]:7.2f}" for k in show))
    if a.out:
        Path(a.out).write_text(json.dumps({"meta": h, "lag": lag.tolist(), "P": P.tolist(), "cells": (ncell / np.maximum(surv, 1)).tolist(),
                                           "R2": [None if not np.isfinite(x) else float(x) for x in R2],
                                           "slope": [None if not np.isfinite(x) else float(x) for x in slope], "seeds": used}))


if __name__ == "__main__":
    main()
