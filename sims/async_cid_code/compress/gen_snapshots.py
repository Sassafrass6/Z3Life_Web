"""Regenerate configurations with the original seeds and save them bit-packed.

ECA: exactly as eca_cid.py (one rng, rules in order 30, 90, 110, 184, 54):
     the row at t = 4000 and t = 4001, and the 256 x 256 space-time window
     (rows 1000-1255, sites 0-255).
Seeds: exactly as run_seeds.decay_job (seed 0, L = 512): frames at the 15
     CID times and the frame one step later.
Output: snapshots_eca.npz, snapshots_seeds.npz
"""
import sys
import numpy as np

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "seeds"))
import run_seeds as RS  # noqa: E402
from seeds import step  # noqa: E402


def eca_step(s, rule):
    idx = (4 * np.roll(s, 1) + 2 * s + np.roll(s, -1)).astype(np.int64)
    return ((rule >> idx) & 1).astype(np.int8)


def gen_eca():
    rng = np.random.default_rng(1)
    L = 2 ** 15
    out = {}
    for rule in [30, 90, 110, 184, 54]:
        s = (rng.random(L) < 0.5).astype(np.int8)
        win = []
        for t in range(4002):
            if t == 4000:
                out[f"r{rule}_row4000"] = s.copy()
            if t == 4001:
                out[f"r{rule}_row4001"] = s.copy()
            if 1000 <= t < 1256:
                win.append(s[:256].copy())
            s = eca_step(s, rule)
        out[f"r{rule}_window"] = np.array(win)
    np.savez_compressed("snapshots_eca.npz", **{k: np.packbits(v.astype(np.uint8)) for k, v in out.items()},
                        **{k + "_shape": np.array(v.shape) for k, v in out.items()})
    print("ECA saved")


def gen_seeds(alphas=(0.391, 0.395, 0.398, 0.40, 0.41, 0.42, 0.44), seed=0):
    out = {}
    for alpha in alphas:
        rng = np.random.default_rng(int(alpha * 1e5) * 101 + seed)  # as decay_job
        s = rng.random((RS.L_A, RS.L_A)) < 0.5
        cid_steps = {max(1, int(round(te / alpha))): int(te) for te in RS.CID_TIMES}
        frames, nexts, tes, chis = [], [], [], []
        n_steps = int(np.ceil(RS.T_EFF_A / alpha))
        pending = None
        for t in range(1, n_steps + 1):
            prev = s
            s, a = step(s, alpha, rng)
            if pending is not None:
                nexts.append(s.copy()); pending = None
            if t in cid_steps:
                frames.append(s.copy()); tes.append(cid_steps[t]); pending = True
                # chi of the frame just saved (activity before the next step)
            if a == 0:
                break
        if pending is not None:
            nexts.append(s.copy())
        key = f"a{alpha}"
        out[key + "_frames"] = np.packbits(np.array(frames, dtype=np.uint8))
        out[key + "_next"] = np.packbits(np.array(nexts, dtype=np.uint8))
        out[key + "_t"] = np.array(tes)
        out[key + "_n"] = np.array(len(frames))
        print(f"alpha={alpha}: {len(frames)} frames, last t_eff={tes[-1] if tes else None}", flush=True)
    out["L"] = np.array(RS.L_A)
    np.savez_compressed("snapshots_seeds.npz", **out)


if __name__ == "__main__":
    gen_eca()
    gen_seeds()
