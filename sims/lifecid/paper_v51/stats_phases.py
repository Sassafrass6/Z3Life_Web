"""Settled (absorbing) vs never-settling runs of v5.1 at alpha = 0.59 (dense + fill runs)."""
import json, numpy as np
COL = np.array([[246,247,249],[230,180,0],[47,111,219],[217,58,58],[242,140,40],[138,79,199],[46,158,79]], float)
rows = []
for f in ("runs/v51/dense059.jsonl", "runs/v51/fill059.jsonl"):
    for line in open(f):
        r = json.loads(line)
        st = r["settled_step"] if r["settled_step"] is not None else r["absorbed_step"]
        rho = np.array(r["final_rho"])
        chi = [c for c in r["chi"] if c is not None]
        act = [c for c in r["act"] if c is not None]
        K = {e: (r["late_est"].get(e, {}).get("mean") if r.get("late_est") else None) for e in ("lz77", "ctx4", "ctx12")}
        fam = np.array([rho[0] + rho[5], rho[1] + rho[4], rho[2] + rho[3]])
        rows.append(dict(w=r["w"], stop=st, live=rho.sum(), prod=rho[3:].sum(), fam=fam, chi=chi[-1] if chi else None,
                         act=act[-1] if act else None, K=K, blocks=(r.get("late_blocks") or {}).get("per_1000", [None])[0]))
def summ(sel, name):
    S = [r for r in rows if sel(r)]
    g = lambda k: np.array([r[k] for r in S if r[k] is not None], float)
    fam = np.array([r["fam"] for r in S]); dom = fam.max(1) / np.maximum(fam.sum(1), 1e-9)
    print(f"{name}: n={len(S)}")
    for k in ("live", "prod", "chi", "act", "blocks"):
        v = g(k); print(f"   {k:6s} median {np.median(v):.4f}  IQR {np.percentile(v,25):.4f}-{np.percentile(v,75):.4f}")
    for e in ("lz77", "ctx4", "ctx12"):
        v = np.array([r["K"][e] for r in S if r["K"][e] is not None]); print(f"   {e:6s} median {np.median(v):.3f}  IQR {np.percentile(v,25):.3f}-{np.percentile(v,75):.3f}")
    print(f"   dominant-family share median {np.median(dom):.3f}; families A+G,B+P,C+O mean {fam.mean(0).round(3)}")
summ(lambda r: r["stop"] is not None, "settled/frozen")
summ(lambda r: r["stop"] is None, "never settled (6000 steps)")
st = np.array([r["stop"] for r in rows if r["stop"] is not None]) * 0.59
print("settling tau pct 10/50/90/99:", np.percentile(st, [10, 50, 90, 99]).round(1))
