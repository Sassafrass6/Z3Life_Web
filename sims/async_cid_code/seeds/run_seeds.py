"""All Seeds experiments, run in sequence (results appended as JSON lines).

A  decay.jsonl   L = 512, random start (density 0.5), alpha near alpha_c,
                 up to T_EFF_A updates per cell; rho_a and density every step
                 (log-binned), CID + site-shuffled CID at log times (runs 0, 1)
B  (same file)   L = 512, alpha above alpha_c, for steady-state values
C  spread.jsonl  spreading from a 4 x 4 random patch on an unbounded plane:
                 survival, live-cell count N, mean squared spread R^2 at
                 integer t_eff up to T_EFF_SPREAD
D  fluct.jsonl   L = 256 steady state: rho_a every step, CID of a 128^2
                 window every DT_CID steps
"""
import json
import sys
import time
from multiprocessing import Pool

import numpy as np

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
from cid import bernoulli_reference, cid, hilbert_flatten  # noqa: E402
from seeds import spread, step  # noqa: E402

L_A = 512
T_EFF_A = 15_000
ALPHA_DECAY = [0.389, 0.390, 0.391, 0.3915, 0.392, 0.3925, 0.393, 0.394, 0.396]
ALPHA_STEADY = [0.398, 0.40, 0.405, 0.41, 0.42, 0.44]
EDGES = np.unique(np.round(np.geomspace(1, T_EFF_A, 60)).astype(int))
CID_TIMES = np.unique(np.round(np.geomspace(1, T_EFF_A, 15)).astype(int))

ALPHA_SPREAD = [0.390, 0.391, 0.392, 0.393, 0.394]
N_SPREAD, T_EFF_SPREAD = 3000, 3000

ALPHA_FLUCT = [0.396, 0.40, 0.405, 0.41, 0.42, 0.44]
L_F, BURN_EFF, RUN_EFF, DT_CID = 256, 5000, 40_000, 50


def C(x):
    return cid(hilbert_flatten(np.asarray(x, dtype=np.int8)))


def decay_job(args):
    alpha, seed, with_cid = args
    rng = np.random.default_rng(int(alpha * 1e5) * 101 + seed)
    srng = np.random.default_rng(seed + 3)
    s = rng.random((L_A, L_A)) < 0.5
    n_steps = int(np.ceil(T_EFF_A / alpha))
    acc_a = np.zeros(len(EDGES) - 1); acc_r = np.zeros(len(EDGES) - 1); cnt = np.zeros(len(EDGES) - 1)
    cid_rec = {"t": [], "cid": [], "cid_site": [], "rho": []}
    cid_steps = {max(1, int(round(te / alpha))): int(te) for te in CID_TIMES}
    absorbed = None
    t0 = time.time()
    for t in range(1, n_steps + 1):
        s, a = step(s, alpha, rng)
        te = t * alpha
        b = np.searchsorted(EDGES, te, side="right") - 1
        if 0 <= b < len(cnt):
            acc_a[b] += a; acc_r[b] += s.mean(); cnt[b] += 1
        if with_cid and t in cid_steps:
            cid_rec["t"].append(cid_steps[t]); cid_rec["rho"].append(float(s.mean()))
            c = C(s); cid_rec["cid"].append(c)
            cid_rec["cid_site"].append(C(srng.permutation(s.ravel()).reshape(s.shape)) if s.any() else c)
        if a == 0:
            absorbed = te
            break
    with np.errstate(invalid="ignore"):
        rho_a = np.where(cnt > 0, acc_a / np.maximum(cnt, 1), 0.0)
        rho = np.where(cnt > 0, acc_r / np.maximum(cnt, 1), 0.0)
    return {"alpha": alpha, "seed": seed, "L": L_A, "absorbed_at": absorbed, "rho_a": rho_a.tolist(),
            "rho": rho.tolist(), "cid": cid_rec, "seconds": time.time() - t0}


def spread_job(args):
    alpha, chunk = args
    out = []
    for k in range(chunk * 250, (chunk + 1) * 250):
        cp, died = spread(alpha, np.random.default_rng(10_000_000 + int(alpha * 1e4) * 10_000 + k), T_EFF_SPREAD)
        out.append({"died": died, "cp": {int(t): v for t, v in cp.items()}})
    T = T_EFF_SPREAD
    surv = np.zeros(T + 1); N = np.zeros(T + 1); R2 = np.zeros(T + 1); nR = np.zeros(T + 1)
    for o in out:
        for t, (n, r2) in o["cp"].items():
            if t <= T:
                surv[t] += 1; N[t] += n; R2[t] += r2 * n; nR[t] += n
    return {"alpha": alpha, "chunk": chunk, "runs": len(out), "surv": surv.tolist(), "N_sum": N.tolist(),
            "R2_weighted_sum": R2.tolist(), "N_for_R2": nR.tolist()}


def fluct_job(alpha):
    rng = np.random.default_rng(int(alpha * 1e5) + 77)
    s = rng.random((L_F, L_F)) < 0.5
    for _ in range(int(BURN_EFF / alpha)):
        s, _a = step(s, alpha, rng)
    rho_a, cids = [], []
    died = False
    for t in range(1, int(RUN_EFF / alpha) + 1):
        s, a = step(s, alpha, rng)
        rho_a.append(a)
        if t % DT_CID == 0:
            cids.append(C(s[:128, :128]))
        if a == 0:
            died = True
            break
    return {"alpha": alpha, "L": L_F, "dt_steps": DT_CID, "died": died, "rho_a": rho_a, "cid": cids}


def main():
    bernoulli_reference(L_A * L_A); bernoulli_reference(128 * 128)
    t0 = time.time()
    with Pool(2) as pool:
        jobs = [(a, s, s < 2) for a in ALPHA_DECAY for s in range(3)] + [(a, s, True) for a in ALPHA_STEADY for s in range(2)]
        for k, r in enumerate(pool.imap_unordered(decay_job, jobs), 1):
            with open("decay.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            print(f"[{time.time() - t0:6.0f}s] A/B {k}/{len(jobs)} α={r['alpha']} absorbed={r['absorbed_at']} ({r['seconds']:.0f}s)", flush=True)
        sjobs = [(a, c) for a in ALPHA_SPREAD for c in range(N_SPREAD // 250)]
        for k, r in enumerate(pool.imap_unordered(spread_job, sjobs), 1):
            with open("spread.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            if k % 10 == 0:
                print(f"[{time.time() - t0:6.0f}s] C {k}/{len(sjobs)}", flush=True)
        for k, r in enumerate(pool.imap_unordered(fluct_job, ALPHA_FLUCT), 1):
            with open("fluct.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            print(f"[{time.time() - t0:6.0f}s] D {k}/{len(ALPHA_FLUCT)} α={r['alpha']} died={r['died']}", flush=True)
    print("done")


if __name__ == "__main__":
    main()
