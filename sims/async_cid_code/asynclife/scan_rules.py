"""Coarse alpha scan, L = 256, one soup per (rule, alpha), T = 20,000 steps.
Records active fraction, density, CID and shuffled CID at log-spaced times."""
import json, sys, time
from multiprocessing import Pool
import numpy as np
from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
from cid import bernoulli_reference, cid, hilbert_flatten
from async_rules import RHO0, RULES_ASYNC, make_async

L, T = 256, 20_000
ALPHAS = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 0.98, 1.0]
TIMES = set(np.unique(np.round(np.geomspace(1, T, 14)).astype(int)).tolist())
NAMES = [n for n in RULES_ASYNC if n != "Life"]


def C(x):
    return cid(hilbert_flatten(np.asarray(x, dtype=np.int8)))


def job(args):
    name, alpha = args
    rng = np.random.default_rng(sum(map(ord, name)) * 1000 + int(round(alpha * 1000)))
    srng = np.random.default_rng(7)
    step = make_async(RULES_ASYNC[name])
    s = rng.random((L, L)) < RHO0.get(name, 0.35)
    rec = {"t": [], "rho_a": [], "rho": [], "cid": [], "cid_site": []}
    absorbed = None
    for t in range(1, T + 1):
        s, a = step(s, alpha, rng)
        if t in TIMES or a == 0:
            rec["t"].append(t); rec["rho_a"].append(a); rec["rho"].append(float(s.mean()))
            c = C(s); rec["cid"].append(c)
            rec["cid_site"].append(C(srng.permutation(s.ravel()).reshape(L, L)) if 0 < s.sum() < s.size else c)
        if a == 0:
            absorbed = t
            break
    return {"rule": name, "alpha": alpha, "absorbed_at": absorbed, **rec}


if __name__ == "__main__":
    bernoulli_reference(L * L)
    jobs = [(n, a) for n in NAMES for a in ALPHAS]
    t0 = time.time()
    with Pool(2) as p:
        for k, r in enumerate(p.imap_unordered(job, jobs), 1):
            with open("scan_rules.jsonl", "a") as f:
                f.write(json.dumps(r) + "\n")
            print(f"[{time.time()-t0:5.0f}s] {k}/{len(jobs)} {r['rule']:12s} α={r['alpha']:.2f} "
                  f"absorbed={r['absorbed_at']} ρ_a={r['rho_a'][-1]:.4f} ρ={r['rho'][-1]:.3f} "
                  f"R={r['cid'][-1]/max(r['cid_site'][-1],1e-9):.3f}", flush=True)
