"""Full alpha curve at p = (0.05, 0.05, 1), L = 1024: steady activity (mean of the last 5000 steps), end active area, share of runs
holding a gas and end composition, joined from three scans (0.70-0.89 and 0.895-0.915 to 20,000 steps, 0.915-0.935 to 40,000),
with the plain asynchronous Life control (A only) for comparison. usage: python crit_alpha_full.py out.png [--json out]"""
import glob, json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def load(pattern, L=1024):
    out = {}
    for fn in sorted(glob.glob(pattern)):
        rs = [json.loads(l) for l in open(fn)]
        a = round(rs[0]["alpha"], 3)
        st = np.array([np.mean(r["act_series"]["changed"][-500:]) / L**2 for r in rs])
        fr = [sorted(r["frames"], key=lambda f: f["t"])[-1] for r in rs]
        rb = np.array([f.get("rho_b", 0) for f in fr])
        rho = np.mean([f["rho"] for f in fr], 0)
        gas = np.mean([(f.get("rho_b", 0) >= 0.02) and not (r["settled_step"] or r["absorbed_step"]) for f, r in zip(fr, rs)])
        out[a] = dict(act=st.mean(), act_se=st.std() / np.sqrt(len(st)), rb=rb.mean(), gas=gas, rho=rho.tolist(), n=len(rs))
    return out
T = {}
for pat in ("D:/TriLife/runs/crit/p005_L1024_down/a*.jsonl", "D:/TriLife/runs/crit/p005_L1024/a*.jsonl", "D:/TriLife/runs/crit/p005_L1024b/a*.jsonl"):
    T.update(load(pat))          # the 40k-step runs overwrite 0.915 from the 20k scan
Lf = load("D:/TriLife/runs/crit/lifeA_L1024/a*.jsonl"); Lf.update(load("D:/TriLife/runs/crit/lifeA_fine/L1024_a*.jsonl"))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#5b6369", "xtick.color": "#5b6369", "ytick.color": "#5b6369"})
fig, ax = plt.subplots(1, 3, figsize=(14, 4.4))
x = sorted(T); xl = sorted(Lf)
ax[0].errorbar(x, [T[a]["act"] for a in x], yerr=[T[a]["act_se"] for a in x], fmt="o-", ms=3.5, color="#2e9e4f", label="TriLife point")
ax[0].errorbar(xl, [Lf[a]["act"] for a in xl], yerr=[Lf[a]["act_se"] for a in xl], fmt="s-", ms=3.5, color="#5b6369", label="plain asynchronous Life")
for k in ax:
    k.axvline(0.910, color="#d93a3a", lw=1, ls="--")
ax[0].text(0.905, 0.15, "Life α$_c$ ≈ 0.910", color="#d93a3a", ha="right", fontsize=9)
ax[0].set_xlabel("α"); ax[0].set_ylabel("steady activity (changed cells per cell and step)"); ax[0].legend(frameon=False, fontsize=9, loc="lower left")
ax[0].set_title("(a) steady activity", loc="left", fontsize=10.5)
ax[1].plot(x, [T[a]["rb"] for a in x], "o-", ms=3.5, color="#2e9e4f", label="active area ρ$_b$")
ax[1].plot(x, [T[a]["gas"] for a in x], "^-", ms=4, color="#1d55a8", label="share of runs holding a gas")
ax[1].plot(xl, [Lf[a]["gas"] for a in xl], "s--", ms=3.5, color="#5b6369", label="plain Life: share holding a gas")
ax[1].set_xlabel("α"); ax[1].set_ylim(-0.03, 1.03); ax[1].legend(frameon=False, fontsize=9, loc="lower left")
ax[1].set_title("(b) active area and surviving runs", loc="left", fontsize=10.5)
C = {"A": "#e6b400", "B": "#2f6fdb", "G": "#2e9e4f"}
for k, i in (("A", 0), ("B", 1), ("G", 5)):
    ax[2].plot(x, [T[a]["rho"][i] for a in x], "o-", ms=3, color=C[k], label=k)
ax[2].set_xlabel("α"); ax[2].set_ylabel("density at the end"); ax[2].legend(frameon=False, fontsize=9)
ax[2].set_title("(c) composition (C, O, P ≈ 0)", loc="left", fontsize=10.5)
fig.suptitle("v7.4 at p = (0.05, 0.05, 1), L = 1024: α from 0.70 to 0.935", x=0.01, ha="left", fontsize=11.5, fontweight="bold")
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=150)
for a in x:
    r = T[a]; print(f"a {a:.3f} n {r['n']} act {r['act']:.4f} rho_b {r['rb']:.3f} gas {r['gas']:.2f} A {r['rho'][0]:.3f} B {r['rho'][1]:.3f} G {r['rho'][5]:.4f}")
