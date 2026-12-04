"""Figure for the flat-wall section of the Blue/yellow coexistence page, from D:/TriLife/runs/yb_ising/walls/walls_summary.json
(analysis/yb_walls.py): (a) wall-height spectrum S(q) at the end (step 5 000) for the three fields, with a q^-2 guide;
(b) squared wall width against step with Edwards-Wilkinson (w^2 ~ t^1/2) and KPZ (w^2 ~ t^2/3) guides.
usage: python yb_walls_fig.py out.png"""
import json, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
d = json.load(open("D:/TriLife/runs/yb_ising/walls/walls_summary.json"))
LAB = {"0.028260_0.029747_0.941993": "p$_Y$ = 0.03 (zero-field end)", "0.236842_0.263158_0.5": "(0.237, 0.263, 0.5)", "0.316081_0.332717_0.351201": "p$_Y$ = 0.9"}
COL = ["#0b4f8a", "#8a6d1f", "#c1121f"]
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
fig, (a, b) = plt.subplots(1, 2, figsize=(10.5, 3.8))
for (k, v), c in zip(d.items(), COL):
    q = np.array(v["q"]); S = np.array(v["S_end"])
    a.plot(q, S, color=c, lw=0.9, label=LAB[k])
    b.plot(v["t"], v["width2"], color=c, lw=1.2, label=LAB[k])
q = np.array([0.04, 0.4]); a.plot(q, 7.5 / q ** 2, color="#10131a", ls="--", lw=1); a.text(0.12, 7.5 / 0.12 ** 2 * 1.6, "q$^{-2}$", fontsize=10)
a.axvspan(0.7, 4, color="#eef0f2", lw=0); a.text(0.75, 3e3, "below the\n9-cell smoothing", fontsize=8, color="#555b66", va="top")
a.set_xscale("log"); a.set_yscale("log"); a.set_xlim(6e-3, 3.2); a.set_xlabel("wave number q (1/cells)"); a.set_ylabel("S(q) = |h$_q$|$^2$ / L")
a.set_title("(a) wall-height spectrum at step 5,000", loc="left", fontsize=10); a.legend(frameon=False, fontsize=8.5, loc="lower left")
t = np.array([300, 5000.]); w0 = np.interp(300, d[list(d)[0]]["t"], d[list(d)[0]]["width2"])
b.plot(t, w0 * (t / 300) ** 0.5, color="#555b66", ls=":", lw=1); b.text(5200, w0 * (5000 / 300) ** 0.5, "t$^{1/2}$ (EW)", fontsize=8.5, va="center")
b.plot(t, w0 * (t / 300) ** (2 / 3), color="#10131a", ls="--", lw=1); b.text(5200, w0 * (5000 / 300) ** (2 / 3), "t$^{2/3}$ (KPZ)", fontsize=8.5, va="center")
b.set_xscale("log"); b.set_yscale("log"); b.set_xlim(10, 1.4e4); b.set_xlabel("step"); b.set_ylabel("wall width$^2$ (cells$^2$)")
b.set_title("(b) roughening of the walls (16 seeds, 2 walls each)", loc="left", fontsize=10)
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=150)
