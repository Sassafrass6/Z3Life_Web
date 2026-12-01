"""Is the ash's arrangement order just short-range constellations (traffic lights etc.)?

For settled rho0 = 0.35 soups, compare CID(ash) with object-shuffled nulls
that move constellations of nearby objects as one unit (merge = 0, 1, 2, 3).
Also counts blinkers that belong to traffic lights.
"""
import itertools, json, sys
from multiprocessing import Pool
import numpy as np
from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
from cid import bernoulli_reference, cid, hilbert_flatten
from life import NAMES, canonical, object_shuffle, objects, run_until_settled

MERGES = [0, 1, 2, 3]

def C(x):
    return cid(hilbert_flatten(x.astype(np.int8)))

def traffic_light_fraction(s):
    obs = objects(s)
    bl = np.array([(r + sh.shape[0] / 2, c + sh.shape[1] / 2) for sh, (r, c) in obs
                   if NAMES.get(canonical(sh)) == "blinker"])
    n = s.shape[0]
    d = np.abs(bl[:, None, :] - bl[None, :, :]); d = np.minimum(d, n - d)
    dist = np.hypot(d[..., 0], d[..., 1])
    near = (np.abs(dist - 4.24) < 0.05).sum(1)
    opp = (np.abs(dist - 6.0) < 0.05).sum(1)
    return float(np.mean((near >= 2) & (opp >= 1))), len(bl)

def job(seed):
    rng = np.random.default_rng(seed)
    s, t, ok = run_until_settled(rng.random((512, 512)) < 0.35, 30000)
    out = {"seed": seed, "ash": C(s), "n_units": {}, "null": {}}
    for m in MERGES:
        out["n_units"][m] = len(objects(s, m))
        out["null"][m] = [C(object_shuffle(s, rng, merge=m)[0]) for _ in range(3)]
    out["traffic_light_blinker_fraction"], out["n_blinkers"] = traffic_light_fraction(s)
    return out

if __name__ == "__main__":
    bernoulli_reference(512 * 512)
    with Pool(2) as p:
        res = p.map(job, range(500, 506))
    json.dump(res, open("constellations.json", "w"), indent=1)
    for m in MERGES:
        gaps = np.array([np.mean(r["null"][m]) - r["ash"] for r in res])
        print(f"merge={m}: units/soup {np.mean([r['n_units'][m] for r in res]):7.0f}   "
              f"arrangement gap {gaps.mean():.5f} +- {gaps.std(ddof=1)/np.sqrt(len(gaps)):.5f}")
    print("fraction of blinkers in traffic lights:",
          round(np.mean([r["traffic_light_blinker_fraction"] for r in res]), 3))
