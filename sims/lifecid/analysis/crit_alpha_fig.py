"""Figure for the alpha scan at p = (0.05, 0.05, 1): (a) seed-mean activity against steps for the fine alpha values,
log-log, with the DP slope t^-0.451 for reference; (b) late slope against alpha (two fit windows) and the crossing;
(c) end-state active-block fraction rho_b against alpha (coarse and fine scans).
usage: python crit_alpha_fig.py out.png"""
import json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

F = json.load(open("D:/TriLife/runs/crit/p005fine/summary.json"))
F2 = json.load(open("D:/TriLife/runs/crit/p005fine/summary_2000.json"))
C = json.load(open("D:/TriLife/runs/crit/p005/summary.json"))
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#5b6369", "axes.labelcolor": "#111416", "xtick.color": "#5b6369", "ytick.color": "#5b6369"})
fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.3), gridspec_kw=dict(width_ratios=[1.35, 1, 1]))
rows = F["rows"]
al = np.array([r["alpha"] for r in rows])
cmap = plt.get_cmap("Blues")
ac = F["alpha_c"]
for r in rows:
    t = np.array(r["t_curve"]); a = np.array(r["act_curve"])
    k = (r["alpha"] - al.min()) / (al.max() - al.min())
    near = abs(r["alpha"] - 0.905) < 1e-6
    ax[0].loglog(t[a > 0], a[a > 0], color="#d93a3a" if near else cmap(0.35 + 0.65 * k), lw=2.2 if near else 1.3, zorder=3 if near else 2)
    if r["alpha"] in (0.88, 0.9, 0.92, 0.94):
        ax[0].text(t[-1] * 1.05, a[-1], f"{r['alpha']:.2f}", va="center", fontsize=9, color="#5b6369")
ref = next(r for r in rows if abs(r["alpha"] - 0.905) < 1e-6)
t0 = 1000; i0 = int(np.argmin(abs(np.array(ref["t_curve"]) - t0))); a0 = ref["act_curve"][i0]
tt = np.array([400, 6000])
ax[0].loglog(tt, a0 * (tt / ref["t_curve"][i0]) ** -0.451, "k--", lw=1)
ax[0].text(500, a0 * (500 / ref["t_curve"][i0]) ** -0.451 * 1.25, "t$^{-0.451}$ (DP)", fontsize=9)
ax[0].axvspan(1000, 5000, color="#eef1f3", zorder=0)
ax[0].set_xlim(10, 9000); ax[0].set_ylim(2e-3, 0.3)
ax[0].set_xlabel("steps"); ax[0].set_ylabel("changed cells per cell and step")
ax[0].set_title("(a) activity, α = 0.880–0.940 (red: 0.905)", loc="left", fontsize=10.5)
for R, lab, c, m in ((F, "fit steps 1000–5000", "#1d55a8", "o"), (F2, "fit steps 2000–5000", "#9cc3ee", "s")):
    x = [r["alpha"] for r in R["rows"]]; y = [r["slope"] for r in R["rows"]]
    lo = [r["slope"] - r["slope_lo"] for r in R["rows"]]; hi = [r["slope_hi"] - r["slope"] for r in R["rows"]]
    ax[1].errorbar(x, y, yerr=[lo, hi], color=c, marker=m, ms=4, lw=1.3, capsize=0, label=f"{lab}: α$_c$ = {R['alpha_c']:.3f}")
ax[1].axhline(-0.451, color="k", ls="--", lw=1); ax[1].axhline(0, color="#c9d0d5", lw=0.8)
ax[1].axvspan(F["ci"][0], F["ci"][1], color="#d93a3a", alpha=0.15)
ax[1].set_xlabel("α"); ax[1].set_ylabel("late slope d log a / d log t"); ax[1].legend(frameon=False, fontsize=8.5, loc="lower left")
ax[1].set_title("(b) decay exponent crosses the DP value", loc="left", fontsize=10.5)
for R, c, m, lab in ((C, "#9aa4ab", "s", "coarse, 32 seeds"), (F, "#1d55a8", "o", "fine, 64 seeds")):
    x = [r["alpha"] for r in R["rows"]]; y = [r["rho_b"] for r in R["rows"]]; e = [r["rho_b_se"] for r in R["rows"]]
    ax[2].errorbar(x, y, yerr=e, color=c, marker=m, ms=4, lw=1.2, capsize=0, label=lab)
ax[2].axvline(F["alpha_c"], color="#d93a3a", lw=1, ls="--")
ax[2].text(F["alpha_c"] + 0.004, 0.75, f"α$_c$ ≈ {F['alpha_c']:.3f}", color="#d93a3a", fontsize=9)
ax[2].set_xlabel("α"); ax[2].set_ylabel("active-block fraction ρ$_b$ at step 5000"); ax[2].legend(frameon=False, fontsize=8.5)
ax[2].set_title("(c) order parameter", loc="left", fontsize=10.5)
fig.suptitle("v7.4 at p = (0.05, 0.05, 1), L = 512, cap 5000 steps", x=0.01, ha="left", fontsize=11.5, fontweight="bold")
fig.tight_layout()
fig.savefig(sys.argv[1], dpi=150)
print("saved", sys.argv[1])
