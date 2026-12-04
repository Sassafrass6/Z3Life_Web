"""Fig. 6: finite-size behaviour of five boundaries (runs/v51/cuts). Prints the numbers used in the text."""
import json
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "legend.fontsize": 6.5, "xtick.labelsize": 7, "ytick.labelsize": 7, "font.family": "serif"})
D = "runs/v51/cuts/"
SIZES = [128, 256, 512, 1024]
S = json.load(open(D + "summary.json"))


def shares(cut, side):
    pts = [tuple(round(float(x), 6) for x in l.split(",")) for l in open(D + f"{cut}.txt")]
    idx = {p: k for k, p in enumerate(pts)}
    out = {}
    for L in SIZES:
        C = Counter()
        for line in open(D + f"{cut}_L{L}.jsonl"):
            r = json.loads(line)
            k = idx[tuple(round(x, 6) for x in r["w"])]
            if k == 12 or (k > 12) != (side == 1):
                continue
            x = np.array(r["final_rho"]); fam = np.array([x[0] + x[5], x[1] + x[4], x[2] + x[3]])
            C[("crystal " if x[3:].sum() > 0.1 else "gas ") + "ABC"[fam.argmax()]] += 1
        n = sum(C.values())
        out[L] = {k: v / n for k, v in C.items()} | {"_n": n}
    return out


fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.0))
for cut, mk in (("SS1", "o"), ("SS2", "s"), ("SS3", "^")):
    j = [S[cut]["sizes"][str(L)]["step"]["jump"] for L in SIZES]
    axs[0].plot(SIZES, j, mk + "-", ms=3.5, label=cut)
    print(cut, "jump", [round(x, 2) for x in j], "max mixed", [round(max(x for x in S[cut]["sizes"][str(L)]["mixed"] if x is not None), 2) for L in SIZES])
axs[0].set_xscale("log", base=2); axs[0].set_xticks(SIZES); axs[0].set_xticklabels(SIZES)
axs[0].set_xlabel("$L$"); axs[0].set_ylabel(r"jump $\Delta m$ at the vote line"); axs[0].legend(frameon=False); axs[0].set_ylim(0.5, 1.03)
COL = {"gas B": "#9db7ed", "gas A": "#f0d77f", "crystal C": "#d93a3a", "crystal B": "#2f6fdb"}
for a, (cut, side, title) in zip(axs[1:], (("LS1", 0, "LS1, gas side"), ("LL1", 0, "LL1, $w_A > w_B$ side"))):
    sh = shares(cut, side)
    x = np.arange(len(SIZES)); bottom = np.zeros(len(SIZES))
    for cat in ("gas B", "gas A", "crystal C"):
        v = np.array([sh[L].get(cat, 0) + (sum(val for k, val in sh[L].items() if k.startswith("crystal") and k != "crystal C" and not k.startswith("_")) if cat == "crystal C" else 0) for L in SIZES])
        a.bar(x, v, bottom=bottom, color=COL[cat], width=0.7, label=cat if cat != "crystal C" else "crystal")
        bottom += v
    a.set_xticks(x); a.set_xticklabels(SIZES); a.set_xlabel("$L$"); a.set_ylabel("share of runs"); a.set_title(title, fontsize=7.5)
    print(cut, "side", side, {L: {k: round(v, 2) for k, v in sh[L].items()} for L in SIZES})
h_, l_ = axs[1].get_legend_handles_labels()
fig.legend(h_, l_, loc="lower center", ncol=3, frameon=False, bbox_to_anchor=(0.68, -0.08), fontsize=7)
for a, lab in zip(axs, "abc"):
    a.text(0.03, 0.97 if lab == "a" else 1.12, f"({lab})", transform=a.transAxes, va="top", fontsize=8)
fig.tight_layout()
fig.savefig("paper_v51/figs/fig6_cuts.pdf", bbox_inches="tight"); fig.savefig("paper_v51/figs/fig6_cuts.png", dpi=200, bbox_inches="tight")
