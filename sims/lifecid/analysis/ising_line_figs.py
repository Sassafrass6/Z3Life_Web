"""Figures for the Ising-line section of the Blue/yellow coexistence page (runs/ising_line, browser engine v7.4, alpha 0.70,
Y+B-only start, w_Y/w_B = 0.95, field set by p_Y = w_Y/w_R).
  ising_coarsen.png  domain length L_w = 2/(wall density) against step, 512^2, p_Y = 0.03, 6 seeds (big_pA0.03/curves.npy),
                     with local slopes over 100-1k, 1k-5k, 3k-20k steps and the Ising t^1/2 and voter references
  ising_droplets.png droplet lifetime against initial radius R0 (runs/ising_line/lifetimes.npy; life_*), log-log, with R0^2
                     (non-conserved, Ising model A) and R0^3 (conserved) guides
  ising_field.png    m = (Y+G - B-P)/(Y+G+B+P) after 3 000 steps against p_Y (summary.json, 2 seeds per p_Y) and the pooled
                     ends p_Y = 0.03 and 0.90 (drift_* runs, 8 more seeds each)
usage (from TriLife/): python sims/lifecid/analysis/ising_line_figs.py out_dir"""
import csv, glob, json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = "runs/ising_line"; O = sys.argv[1]; os.makedirs(O, exist_ok=True)
INK, MUTE, PRU, CAR = "#10131a", "#555b66", "#0b4f8a", "#c1121f"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

c = np.load(f"{R}/big_pA0.03/curves.npy")
fig, ax = plt.subplots(figsize=(5.2, 3.6))
for s in c:
    ax.plot(s[:, 0], s[:, 1], color=PRU, lw=0.9, alpha=0.75)
t = np.array([100, 20000.]); y0 = np.exp(np.mean([np.interp(np.log(100), np.log(s[:, 0]), np.log(s[:, 1])) for s in c]))
ax.plot(t, y0 * (t / 100) ** 0.5, color=CAR, ls="--", lw=1); ax.text(9000, y0 * 90 ** 0.5, "t$^{1/2}$ (Ising)", color=CAR, ha="right", va="bottom")
fits = []
for lo, hi in ((100, 1000), (1000, 5000), (3000, 20000)):
    n = [np.polyfit(np.log(s[(s[:, 0] >= lo) & (s[:, 0] <= hi), 0]), np.log(s[(s[:, 0] >= lo) & (s[:, 0] <= hi), 1]), 1)[0] for s in c]
    fits.append((lo, hi, float(np.mean(n)), float(np.std(n) / np.sqrt(len(n)))))
ax.text(0.03, 0.97, "local exponent n (L ~ t$^n$):\n" + "\n".join(f"  {lo:,}–{hi:,} steps: {n:.2f} ± {e:.2f}" for lo, hi, n, e in fits),
        transform=ax.transAxes, va="top", fontsize=8.5, color=INK)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("step"); ax.set_ylabel("domain length L$_w$ (cells)")
fig.tight_layout(); fig.savefig(f"{O}/ising_coarsen.png", dpi=150); plt.close(fig)

L = np.load(f"{R}/lifetimes.npy")            # R0, A0, T
ok = np.isfinite(L[:, 2])
k = np.polyfit(np.log(L[ok, 0]), np.log(L[ok, 2]), 1)[0]
fig, ax = plt.subplots(figsize=(4.4, 3.6))
ax.scatter(L[ok, 0], L[ok, 2], color=PRU, s=22, zorder=3, label="single droplets")
Rs = np.unique(L[:, 0]); mean = [np.nanmean(L[L[:, 0] == r, 2]) for r in Rs]
ax.plot(Rs, mean, "o-", color=INK, ms=5, label="mean")
r = np.array([18, 55.]); m0 = mean[0] / Rs[0] ** 2
ax.plot(r, m0 * r ** 2, color=CAR, ls="--", lw=1, label="∝ R$_0^2$ (Ising)"); ax.plot(r, mean[0] * (r / Rs[0]) ** 3, color=MUTE, ls=":", lw=1, label="∝ R$_0^3$ (conserved)")
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xticks(Rs); ax.set_xticklabels([f"{int(x)}" for x in Rs]); ax.minorticks_off()
ax.set_xlabel("initial radius R$_0$ (cells)"); ax.set_ylabel("lifetime (steps)"); ax.legend(frameon=False, fontsize=8.5)
ax.set_title(f"fit: lifetime ∝ R$_0^{{{k:.2f}}}$", fontsize=10, loc="left")
fig.tight_layout(); fig.savefig(f"{O}/ising_droplets.png", dpi=150); plt.close(fig)

S = json.load(open(f"{R}/summary.json"))
fig, ax = plt.subplots(figsize=(4.4, 3.6))
ps = sorted({s["pA"] for s in S})
for s in S:
    ax.scatter(s["pA"], s["m"]["3000"], color=MUTE, s=14, zorder=2)
pooled = {}
for p, pf in (("0.03", 0.03), ("0.90", 0.9)):
    ms = []
    for d in sorted(glob.glob(f"{R}/drift_pA{p}/seed*")):
        r = list(csv.DictReader(open(d + "/series.csv")))[-1]
        Y = float(r["A"]) + float(r["G"]); B = float(r["B"]) + float(r["P"]); ms.append((Y - B) / (Y + B))
    ms += [s["m"]["3000"] for s in S if abs(s["pA"] - pf) < 1e-6]
    pooled[p] = ms
    ax.errorbar(pf, np.mean(ms), yerr=np.std(ms, ddof=1) / np.sqrt(len(ms)), fmt="o", color=PRU, ms=6, capsize=3, zorder=3)
    ax.text(pf, np.mean(ms) + 0.12, f"{np.mean(ms):+.2f}\n(n = {len(ms)})", ha="center", fontsize=8.5, color=PRU)
ax.axhline(0, color=INK, lw=0.6)
ax.set_xlabel("p$_Y$ = w$_Y$ / w$_R$ (field)"); ax.set_ylabel("m after 3,000 steps"); ax.set_ylim(-0.75, 0.95)
fig.tight_layout(); fig.savefig(f"{O}/ising_field.png", dpi=150); plt.close(fig)
from scipy import stats
print("coarsening fits", fits, "lifetime exponent", round(k, 2), "finished", int(ok.sum()), "of", len(L))
print("field", {p: (round(np.mean(v), 3), round(np.std(v, ddof=1), 3), len(v)) for p, v in pooled.items()}, "Mann-Whitney p", stats.mannwhitneyu(pooled["0.03"], pooled["0.90"]).pvalue)
