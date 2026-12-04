"""Whole-triangle summary against alpha from viz/densecrit/endings.json (built from runs/v74/sweep_dense_crit.jsonl and
runs/v74/sweep_all2.jsonl): how runs ended, and the mean end gas area of the runs still mixed. usage: python densecrit_endings.py in.json out.png"""
import json, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
E = {float(k): v for k, v in json.load(open(sys.argv[1])).items()}
a = sorted(E)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 3.8))
for key, lab, c in (("froze", "froze", "#5b6369"), ("mono", "one species left", "#e6b400"), ("mixed", "still mixed at 25,000 steps", "#1d55a8")):
    ax1.plot(a, [E[x][key] * 100 for x in a], "o-", color=c, ms=4, lw=2, label=lab)
ax1.set_ylabel("share of runs (%)"); ax1.set_title("How runs ended (231 points × 8 seeds)", loc="left", fontsize=11)
ax1.legend(frameon=False, fontsize=9)
ax2.plot(a, [E[x]["gas_mixed"] for x in a], "o-", color="#1d55a8", ms=4, lw=2)
ax2.set_ylabel("end gas area"); ax2.set_title("Gas area of the runs still mixed", loc="left", fontsize=11)
for ax in (ax1, ax2):
    ax.set_xlabel("α"); ax.axvline(0.910, color="#d93a3a", lw=1, ls="--"); ax.axvspan(0.921, 0.939, color="#eef0f2", lw=0)
    ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", color="#e3e6e9", lw=0.6)
ax2.text(0.9105, ax2.get_ylim()[1] * 0.95, "plain Life α_c", color="#d93a3a", fontsize=8.5, va="top")
ax1.text(0.93, 50, "not run", ha="center", color="#9aa4ab", fontsize=8.5)
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=140)
