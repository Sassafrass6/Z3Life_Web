"""Plain asynchronous Life control (A-only start, L 1024, 40k steps) vs the TriLife point p = (0.05, 0.05, 1):
(a) control activity against steps with t^-0.451; (b) share of runs with a gas (rho_b >= 0.02) at 40,000 steps.
usage: python crit_lifeA_fig.py out.png"""
import glob, json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def load(d):
    out = {}
    for fn in sorted(glob.glob(f"D:/TriLife/runs/crit/{d}/a*.jsonl")):
        rs = [json.loads(l) for l in open(fn)]
        n = max(len(r["act_series"]["changed"]) for r in rs); A = np.zeros((len(rs), n))
        for i, r in enumerate(rs):
            c = np.array(r["act_series"]["changed"], float) / 1024**2; A[i, :len(c)] = c
        alive = np.mean([sorted(r["frames"], key=lambda f: f["t"])[-1].get("rho_b", 0) >= 0.02 and r["settled_step"] is None and r["absorbed_step"] is None for r in rs])
        out[round(rs[0]["alpha"], 3)] = (A.mean(0), alive, len(rs))
    return out
Lf = load("lifeA_L1024"); P = load("p005_L1024b"); P0 = load("p005_L1024")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#5b6369", "xtick.color": "#5b6369", "ytick.color": "#5b6369"})
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.4), gridspec_kw=dict(width_ratios=[1.3, 1]))
al = sorted(Lf); cm = plt.get_cmap("Blues")
for k, a in enumerate(al):
    m = Lf[a][0]; t = (np.arange(len(m)) + 1) * 10; ok = m > 0
    near = abs(a - 0.91) < 1e-6
    ax[0].loglog(t[ok], m[ok], color="#d93a3a" if near else cm(0.35 + 0.65 * k / (len(al) - 1)), lw=2.2 if near else 1.4)
    i = np.where(ok)[0][-1]; ax[0].text(t[i] * 1.05, m[i], f"{a:.3f}", fontsize=8.5, color="#5b6369", va="center")
m = Lf[0.91][0]; t0 = 10000; a0 = m[t0 // 10 - 1]; tt = np.array([3000, 40000])
ax[0].loglog(tt, a0 * (tt / t0) ** -0.451, "k--", lw=1); ax[0].text(3200, a0 * (3200 / t0) ** -0.451 * 1.35, "t$^{-0.451}$ (DP)", fontsize=9)
ax[0].set_xlim(300, 60000); ax[0].set_ylim(1e-5, 0.1)
ax[0].set_xlabel("steps"); ax[0].set_ylabel("changed cells per cell and step")
ax[0].set_title("(a) plain asynchronous Life (A only), L = 1024, 16 seeds; red: α = 0.910", loc="left", fontsize=10.5)
x = sorted(Lf); ax[1].plot(x, [Lf[a][1] for a in x], "o-", color="#5b6369", label="plain asynchronous Life (A only)")
xp = sorted(set(P) | set(P0)); yp = [(P.get(a) or P0.get(a))[1] for a in xp]
ax[1].plot(xp, yp, "o-", color="#2e9e4f", label="TriLife point p = (0.05, 0.05, 1)")
ax[1].set_xlabel("α"); ax[1].set_ylabel("share of runs still holding a gas"); ax[1].set_ylim(-0.03, 1.05)
ax[1].set_title("(b) gas at the end (40,000 steps; TriLife ≤ 0.910 at 20,000)", loc="left", fontsize=10.5)
ax[1].axvspan(0.910, 0.915, color="#d93a3a", alpha=0.12); ax[1].text(0.9105, 0.55, "Life\nα$_c$", fontsize=9, color="#d93a3a")
ax[1].legend(frameon=False, fontsize=9, loc="lower left")
fig.suptitle("Control: where free asynchronous Life dies in this engine, against the TriLife point", x=0.01, ha="left", fontsize=11.5, fontweight="bold")
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=150); print("saved")
