"""Fig. 5: coexistence at identical weights (many-seed runs, alpha = 0.59)."""
import json
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "font.family": "serif"})
S = defaultdict(list)
for f in ("runs/v51/dense059.jsonl", "runs/v51/fill059.jsonl", "runs/v51/var059.jsonl"):
    for line in open(f):
        r = json.loads(line); w = tuple(round(x, 4) for x in r["w"])
        st = r["settled_step"] if r["settled_step"] is not None else r["absorbed_step"]
        cap = 8000 if "var059" in f else 6000
        S[w].append((st, sum(r["final_rho"]), cap))
P = [tuple(round(float(x), 4) for x in l.split(",")) for l in open("runs/v51/var_pts.txt")]
ps = {p: np.mean([s is not None for s, _, _ in S[p]]) for p in P}
co = [p for p in P if 0.2 < ps[p] < 0.8]
rho = [x for p in co for _, x, _ in S[p]]
# waiting time to crystallise, var runs only (cap 8000), pooled over coexistence points
waits = [s if s is not None else np.inf for p in co for s, _, c in S[p] if c == 8000]
waits = np.array(waits)
t = np.arange(0, 8001, 50); surv = np.array([np.mean(waits > x) for x in t])
fig, axs = plt.subplots(1, 2, figsize=(3.4, 1.7))
axs[0].hist(rho, bins=np.arange(0.30, 0.52, 0.005), color="#2f6fdb")
axs[0].set_xlabel(r"final $\rho$"); axs[0].set_ylabel("runs")
axs[1].plot(t * 0.59, surv, color="k")
axs[1].set_xlabel(r"$\tau$"); axs[1].set_ylabel("fraction still gas")
axs[1].set_ylim(0, 1.02)
for a_, l_ in zip(axs, "ab"):
    a_.text(0.03 if l_ == "a" else 0.85, 0.97, f"({l_})", transform=a_.transAxes, va="top", fontsize=8)
fig.tight_layout()
fig.savefig("paper_v51/figs/fig5_coexist.pdf", bbox_inches="tight"); fig.savefig("paper_v51/figs/fig5_coexist.png", dpi=200, bbox_inches="tight")
gas = np.array(rho) < 0.42
print(f"coexistence points {len(co)} of {len(P)}; runs {len(rho)}; gas runs rho median {np.median(np.array(rho)[gas]):.3f}, crystal {np.median(np.array(rho)[~gas]):.3f}; between 0.38 and 0.46: {np.mean((np.array(rho)>0.38)&(np.array(rho)<0.46)):.4f}")
for x in (500, 1000, 2000, 4000, 8000):
    print(f"  still gas after {x} steps (tau {x*0.59:.0f}): {np.mean(waits > x):.3f}")
