"""Is the drift of CID ratios with grid size physical or an estimator effect?

Settle one 1024 x 1024 board, then compute CID ratios on the whole board and
on its 512^2, 256^2 and 128^2 sub-blocks (same physics, shorter sequences).
If sub-block values reproduce the values measured on genuinely smaller boards,
the drift comes from sequence length (LZ77 statistics), not from the grid.
For Life also: the arrangement gap (object-shuffled minus actual), cut the
same way from one full-board object shuffle.
Output: subsample_check.json
"""
import json
import sys

import numpy as np

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
from cid import cid, hilbert_flatten  # noqa: E402
import life  # noqa: E402
from rules import RULES, make_step, parse  # noqa: E402


def C(x):
    return cid(hilbert_flatten(np.asarray(x, dtype=np.int8)))


def blocks(a, b):
    L = a.shape[0]
    return [a[i:i + b, j:j + b] for i in range(0, L, b) for j in range(0, L, b)]


def set_rule(name):
    life.step = make_step(RULES[name])
    B, S = parse(RULES[name])

    def step_open(x):
        p = np.pad(x, 1).astype(np.int8)
        n = (p[:-2, :-2] + p[:-2, 1:-1] + p[:-2, 2:] + p[1:-1, :-2] + p[1:-1, 2:]
             + p[2:, :-2] + p[2:, 1:-1] + p[2:, 2:])
        return np.where(x, S[n], B[n])
    life.step_open = step_open


out = {}
for name, rho0, with_obj in [("Maze", 0.35, False), ("Life", 0.35, True)]:
    set_rule(name)
    rng = np.random.default_rng(2024)
    s, t, ok = life.run_until_settled(rng.random((1024, 1024)) < rho0, 30000)
    site = life.site_shuffle(s, rng)
    obj = life.object_shuffle(s, rng)[0] if with_obj else None
    res = {"settled": ok, "t": t}
    for b in [1024, 512, 256, 128]:
        bs_a, bs_s = blocks(s, b), blocks(site, b)
        k = min(len(bs_a), 16)  # cap the number of sub-blocks per size
        idx = rng.choice(len(bs_a), k, replace=False)
        R = [C(bs_a[i]) / C(bs_s[i]) for i in idx]
        row = {"R_mean": float(np.mean(R)), "R_se": float(np.std(R, ddof=1) / np.sqrt(k)) if k > 1 else None,
               "n_blocks": int(k)}
        if with_obj:
            bs_o = blocks(obj, b)
            gap = [C(bs_o[i]) - C(bs_a[i]) for i in idx]
            row["arr_mean"] = float(np.mean(gap))
            row["arr_se"] = float(np.std(gap, ddof=1) / np.sqrt(k)) if k > 1 else None
        res[b] = row
        print(name, b, row, flush=True)
    out[name] = res
json.dump(out, open("subsample_check.json", "w"), indent=1)
