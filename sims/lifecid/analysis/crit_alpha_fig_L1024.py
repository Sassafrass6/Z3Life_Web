"""L = 1024 (20k-step cap) figure for the p = (0.05, 0.05, 1) alpha scan: (a) seed-mean activity against steps, log-log,
with the L = 512 curves (5k cap) at the same alpha dashed; (b) steady activity (mean of the last 5000 steps) against alpha
with fits rho = A (alpha_c - alpha)^beta (beta free, beta = 0.583 DP, beta = 1), extrapolated to zero.
usage: python crit_alpha_fig_L1024.py out.png"""
import glob, json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

def load(d, L):
    out = {}
    for fn in sorted(glob.glob(f"{d}/a*.jsonl")):
        rs = [json.loads(l) for l in open(fn)]
        n = max(len(r["act_series"]["changed"]) for r in rs)
        A = np.zeros((len(rs), n))
        for i, r in enumerate(rs):
            c = np.array(r["act_series"]["changed"], float) / L**2; A[i, :len(c)] = c
        out[round(rs[0]["alpha"], 3)] = A
    return out
B = load("D:/TriLife/runs/crit/p005_L1024", 1024)
S = load("D:/TriLife/runs/crit/p005fine", 512)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#5b6369", "xtick.color": "#5b6369", "ytick.color": "#5b6369"})
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.4), gridspec_kw=dict(width_ratios=[1.3, 1]))
al = sorted(B); cm = plt.get_cmap("Blues")
for k, a in enumerate(al):
    col = cm(0.4 + 0.6 * k / (len(al) - 1))
    m = B[a].mean(0); t = (np.arange(len(m)) + 1) * 10
    ax[0].loglog(t, m, color=col, lw=1.8)
    ax[0].text(t[-1] * 1.06, m[-1], f"{a:.3f}", va="center", fontsize=9, color="#5b6369")
    if a in S:
        s = S[a].mean(0); ts = (np.arange(len(s)) + 1) * 10
        ax[0].loglog(ts, s, color=col, lw=1, ls=(0, (3, 2)))
ax[0].set_xlim(100, 40000); ax[0].set_ylim(8e-3, 0.09)
ax[0].set_xlabel("steps"); ax[0].set_ylabel("changed cells per cell and step")
ax[0].set_title("(a) activity: L = 1024 to 20,000 steps (solid), L = 512 to 5,000 (dashed)", loc="left", fontsize=10.5)
ax[0].text(6000, 0.075, "levels off from ~5,000–8,000 steps", fontsize=9, color="#111416")
x = np.array(al); last = [B[a][:, -500:].mean(1) for a in al]
y = np.array([v.mean() for v in last]); e = np.array([v.std() / np.sqrt(len(v)) for v in last])
ax[1].errorbar(x, y, yerr=e, fmt="o", color="#1d55a8", ms=5, capsize=0, label="L = 1024, mean of steps 15,000–20,000", zorder=3)
xx = np.linspace(0.89, 0.935, 300)
fits = []
for lab, beta, c in (("β free", None, "#d93a3a"), ("β = 0.583 (DP)", 0.583, "#111416"), ("β = 1", 1.0, "#9aa4ab")):
    if beta is None:
        f = lambda a, A, ac, b: A * np.clip(ac - a, 1e-12, None) ** b; p0 = [1, 0.925, 0.8]
    else:
        f = lambda a, A, ac, b=beta: A * np.clip(ac - a, 1e-12, None) ** b; p0 = [1, 0.925]
    p, cv = curve_fit(f, x, y, p0=p0, sigma=e, maxfev=20000)
    se = np.sqrt(np.diag(cv))
    txt = f"{lab}: α$_c$ = {p[1]:.3f} ± {se[1]:.3f}" + (f", β = {p[2]:.2f} ± {se[2]:.2f}" if beta is None else "")
    ax[1].plot(xx, f(xx, *p), color=c, lw=1.2, ls="-" if beta is None else "--", label=txt)
    fits.append(p[1])
ax[1].axvspan(min(fits), max(fits), color="#d93a3a", alpha=0.12)
ax[1].set_xlim(0.89, 0.935); ax[1].set_ylim(0, 0.06)
ax[1].set_xlabel("α"); ax[1].set_ylabel("steady activity")
ax[1].set_title("(b) order parameter extrapolates to zero at α ≈ 0.92–0.93", loc="left", fontsize=10.5)
ax[1].legend(frameon=False, fontsize=8.3, loc="upper right")
fig.suptitle("v7.4 at p = (0.05, 0.05, 1): L = 1024, 32 seeds per α, cap 20,000 steps", x=0.01, ha="left", fontsize=11.5, fontweight="bold")
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=150); print("saved", fits)
