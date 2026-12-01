"""Re-run selected alpha-asynchronous runs of 2x2, Day & Night and Life with their original seeds
(L = 256, 10^4 updates per cell) and store frames for figures.

  2x2, Day & Night: seeding of asynclife/refine_rules.py, checked against refine_rules.jsonl.
  HighLife: α = 0.30 and 0.90 use the seeding of asynclife/scan_rules.py (checked against
        scan_rules.jsonl), the runs near α_c that of refine_rules.py. Two seeds at α = 0.96 show
        the coin flip at the transition: one survives, one freezes.
  Life: seeding of asynclife/run_async.py (sweep_job, initial density 0.35). alpha = 0.80 and 0.94
        are runs of the stored sweep and are checked against async_sweep.jsonl; the low-alpha
        labyrinth runs (0.10-0.70) use the same seeding formula but were not part of the sweep.

Usage: python simulate_frames.py [rule ...]     (default: all; e.g. python simulate_frames.py Life)

For each run it saves:
  frames   configurations at FRAME_TEFF (updates per cell)
  active   cells the rule would change (unstable cells) at the same times
  flips    per-cell flip counts over the last WINDOW_TEFF updates per cell (where activity lives)
  t_eff, chi, rho   activity and density at ~80 log-spaced times
  movie    frames at ~60 log-spaced times for the animations (128 x 128 corner crop)
The trajectory is identical to the stored run: rho at the refine_rules record times is
checked against refine_rules.jsonl.

Output: frames_2x2.npz, frames_daynight.npz        (run from this directory)
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "asynclife"))
sys.path.insert(0, str(ROOT / "life"))
import refine_rules as RR  # noqa: E402
from async_rules import RHO0, RULES_ASYNC, make_async  # noqa: E402
from rules import make_step  # noqa: E402

L = 256
FRAME_TEFF = [10, 100, 1000, 10_000]
WINDOW_TEFF = 200
RUNS = {
    "2x2": [(0.20, 0), (0.235, 3), (0.245, 3), (0.255, 3), (0.30, 0)],
    "Day & Night": [(0.28, 0), (0.30, 1), (0.32, 2), (0.34, 2), (0.40, 0)],
    "Life": [(0.10, 0), (0.30, 0), (0.50, 0), (0.70, 0), (0.80, 0), (0.94, 0)],
    # seed None = coarse-scan seeding (scan_rules.py)
    "HighLife": [(0.30, None), (0.90, None), (0.94, 0), (0.96, 0), (0.96, 1), (0.98, 1)],
}
OUT = {"2x2": "frames_2x2.npz", "Day & Night": "frames_daynight.npz", "Life": "frames_life.npz",
       "HighLife": "frames_highlife.npz"}
FRAMES_FOR = {"HighLife": [10, 100, 1000, 5000, 10_000]}  # absorption near alpha_c happens at tau ~ 6000-10^4


def run_key(rule, alpha, seed):
    """npz key prefix; the seed is added only when one alpha appears twice for a rule."""
    dup = sum(a == alpha for a, _ in RUNS[rule]) > 1
    return f"a{alpha}" + (f"s{seed}" if dup else "")


def run(args):
    rule, alpha, seed = args
    if seed is None:
        # identical seeding and initial state to scan_rules.job (records by step)
        rng = np.random.default_rng(sum(map(ord, rule)) * 1000 + int(round(alpha * 1000)))
        s = rng.random((L, L)) < RHO0.get(rule, 0.35)
        check_steps = {}
        for line in open(ROOT / "asynclife" / "scan_rules.jsonl"):
            r = json.loads(line)
            if r["rule"] == rule and r["alpha"] == alpha:
                check_steps = {int(t): int(t) for t in r["t"]}
    elif rule == "Life":
        # identical seeding and initial state to run_async.sweep_job
        rng = np.random.default_rng(1_000_003 * seed + 7919 * L + int(alpha * 1e4))
        s = rng.random((L, L)) < 0.35
        check_steps = {int(t): int(t) for t in np.unique(np.round(np.geomspace(1, 40_000, 22)).astype(int))}
    else:
        # identical seeding and initial state to refine_rules.job
        rng = np.random.default_rng(sum(map(ord, rule)) * 100_003 + int(alpha * 1e4) * 31 + L * 7 + seed)
        s = rng.random((L, L)) < RHO0.get(rule, 0.35)
        check_steps = {max(1, int(round(te / alpha))): int(te) for te in RR.TEFF_TIMES}
    step = make_async(RULES_ASYNC[rule])
    f = make_step(RULES_ASYNC[rule])
    n_steps = int(np.ceil(RR.T_EFF / alpha))
    frame_steps = {max(1, int(round(te / alpha))): te for te in FRAMES_FOR.get(rule, FRAME_TEFF)}
    series_steps = set(np.unique(np.round(np.geomspace(1, n_steps, 80)).astype(int)).tolist())
    movie_steps = set(np.unique(np.round(np.geomspace(1, n_steps, 60)).astype(int)).tolist())
    window_start = n_steps - int(round(WINDOW_TEFF / alpha))
    flips = np.zeros((L, L), np.int32)
    rec = {"frames": [], "active": [], "t_eff": [], "chi": [], "rho": [], "movie": [], "movie_t": [],
           "check_t": [], "check_rho": []}
    for t in range(1, n_steps + 1):
        new, _ = step(s, alpha, rng)
        if t > window_start:
            flips += (new != s)
        s = new
        if t in check_steps:
            rec["check_t"].append(check_steps[t]); rec["check_rho"].append(float(s.mean()))
        if t in frame_steps:
            rec["frames"].append(s.copy()); rec["active"].append(f(s) != s)
        if t in series_steps:
            rec["t_eff"].append(t * alpha); rec["chi"].append(float((f(s) != s).mean())); rec["rho"].append(float(s.mean()))
        if t in movie_steps:
            rec["movie"].append(np.packbits(s[:128, :128])); rec["movie_t"].append(t * alpha)
    rec["flips"] = flips
    rec["window_updates"] = WINDOW_TEFF
    return rule, alpha, seed, rec


def check(rule, alpha, seed, rec):
    """Compare rho at the stored record times. Life records by step, the others by t_eff."""
    if seed is None:
        src, by_step = "scan_rules.jsonl", True
    elif rule == "Life":
        src, by_step = "async_sweep.jsonl", True
    else:
        src, by_step = "refine_rules.jsonl", False
    for line in open(ROOT / "asynclife" / src):
        r = json.loads(line)
        if r.get("rule", "Life") == rule and r["alpha"] == alpha and r.get("seed") == seed \
                and r.get("L", L) == L:
            stored = dict(zip(r["t"] if by_step else r["t_eff"], r["rho"]))
            new = dict(zip(rec["check_t"], rec["check_rho"]))
            common = [t for t in new if t in stored]
            ok = all(abs(stored[t] - new[t]) < 1e-12 for t in common)
            return ok, len(common)
    return None, 0


if __name__ == "__main__":
    wanted = sys.argv[1:] or list(RUNS)
    jobs = [(rule, a, s) for rule, runs in RUNS.items() if rule in wanted for a, s in runs]
    with Pool(2) as p:
        results = p.map(run, jobs)
    for rule in wanted:
        out = {}
        for r, a, s, rec in results:
            if r != rule:
                continue
            ok, n = check(r, a, s, rec)
            status = "not in stored runs" if ok is None else f"reproduces stored run: {ok} ({n} times)"
            print(f"{r:12s} alpha={a:<6} seed={s}  {status}  "
                  f"chi(end)={rec['chi'][-1]:.5f}  rho(end)={rec['rho'][-1]:.3f}")
            key = run_key(r, a, s)
            out[key + "_frames"] = np.array(rec["frames"])
            out[key + "_active"] = np.array(rec["active"])
            out[key + "_flips"] = rec["flips"]
            out[key + "_series"] = np.array([rec["t_eff"], rec["chi"], rec["rho"]])
            out[key + "_movie"] = np.array(rec["movie"])
            out[key + "_movie_t"] = np.array(rec["movie_t"])
            out[key + "_seed"] = np.array(-1 if s is None else s)
        out["alphas"] = np.array([a for a, _ in RUNS[rule]])
        out["keys"] = np.array([run_key(rule, a, sd) for a, sd in RUNS[rule]])
        out["frame_teff"] = np.array(FRAMES_FOR.get(rule, FRAME_TEFF))
        out["window_teff"] = np.array(WINDOW_TEFF)
        np.savez_compressed(OUT[rule], **out)
        print("saved", OUT[rule])
