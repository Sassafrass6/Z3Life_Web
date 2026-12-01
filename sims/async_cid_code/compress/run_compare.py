"""Apply every estimator to the regenerated snapshots. Output compare.json."""
import json
import sys
from multiprocessing import Pool

import numpy as np

from compressors import STATIC, all_static, bernoulli_ref, h2, st

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "seeds"))
from seeds import nb  # noqa: E402


def unpack(d, key, shape):
    n = int(np.prod(shape))
    return np.unpackbits(d[key])[:n].reshape(shape)


def chi_of(s):
    s = s.astype(bool)
    return float((s | ((~s) & (nb(s) == 2))).mean())


def seeds_job(args):
    a, i, want_shuffle = args
    d = np.load("snapshots_seeds.npz"); L = int(d["L"]); n = int(d[f"a{a}_n"])
    fr = unpack(d, f"a{a}_frames", (n, L, L))[i]
    nx = unpack(d, f"a{a}_next", (n, L, L))[i]
    rec = {"alpha": a, "i": i, "t": int(d[f"a{a}_t"][i]), "rho": float(fr.mean()), "chi": chi_of(fr)}
    if fr.any():
        rec["K"] = all_static(fr)
        if want_shuffle:
            sh = np.random.default_rng(i).permutation(fr.ravel()).reshape(fr.shape)
            rec["K_shuf"] = all_static(sh)
        rec["st9"] = st(fr, nx)
        rec["st9c4"] = st(fr, nx, extra_causal=4)
        rec["st_pred"] = rec["chi"] * float(h2(a))
    return rec


def eca_job(rule):
    d = np.load("snapshots_eca.npz")
    get = lambda k: unpack(d, k, tuple(d[k + "_shape"]))  # noqa: E731
    row, row2, win = get(f"r{rule}_row4000"), get(f"r{rule}_row4001"), get(f"r{rule}_window")
    rec = {"rule": rule, "row": all_static(row), "window": all_static(win),
           "row_st": st(row, row2)}
    # window space-time: each row coded from the previous row
    rec["window_st"] = float(np.mean([st(win[k], win[k + 1]) for k in range(win.shape[0] - 1)]))
    rec["row_shuf"] = all_static(np.random.default_rng(1).permutation(row))
    return rec


if __name__ == "__main__":
    d = np.load("snapshots_seeds.npz")
    alphas = [0.391, 0.395, 0.398, 0.40, 0.41, 0.42, 0.44]
    jobs = []
    for a in alphas:
        n = int(d[f"a{a}_n"])
        for i in range(n):
            jobs.append((a, i, i >= n - 3 or a == 0.395))
    # warm Bernoulli references in the parent (cached per process anyway)
    for name in STATIC:
        bernoulli_ref(name, (512, 512)); bernoulli_ref(name, (256, 256)); bernoulli_ref(name, (2 ** 15,))
    with Pool(2) as p:
        eca = p.map(eca_job, [30, 90, 110, 184, 54])
        print("eca done", flush=True)
        seeds = []
        for k, r in enumerate(p.imap_unordered(seeds_job, jobs), 1):
            seeds.append(r)
            if k % 10 == 0:
                print(f"seeds {k}/{len(jobs)}", flush=True)
    json.dump({"eca": eca, "seeds": seeds}, open("compare.json", "w"), default=float)
    print("done")
