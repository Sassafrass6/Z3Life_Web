"""Test 2 at the end-2 point (configs/end2_test2_L2048.sh; w = (0.1180, 0.1341, 0.7480), L 2048, 100k steps, 8 seeds,
alpha 0.990-1.000): activity against time per run, steady activity (mean of the last 20k steps) against alpha, and frames
of chosen runs. usage: python end2_L2048.py <out dir>"""
import glob, json, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image
D = "D:/TriLife/runs/crit/end2_L2048"; O = sys.argv[1]; os.makedirs(O, exist_ok=True)
COL = np.array([[246, 247, 249], [230, 180, 0], [47, 111, 219], [217, 58, 58], [242, 140, 40], [138, 79, 199], [46, 158, 79]], np.uint8)
runs = {}
for fn in glob.glob(f"{D}/a*.jsonl"):
    a = re.search(r"a([\d.]+)\.jsonl$", fn).group(1)
    runs[a] = [json.loads(l) for l in open(fn)]
al = sorted(runs, key=float, reverse=True)
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.2))
cm = plt.cm.viridis
summ = {}
for k, a in enumerate(al):
    st, gk = [], []
    for r in runs[a]:
        L = r["L"]; e = r["act_series"]["every"]; ch = np.array(r["act_series"]["changed"], float) / L**2
        t = (np.arange(len(ch)) + 1) * e
        h = next((r[x] for x in ("absorbed_step", "settled_step", "mono_step") if r[x] is not None), None)
        st.append(0.0 if h is not None else float(ch[-2000:].mean()))
        ax1.plot(t, ch, color=cm(k / (len(al) - 1)), lw=0.8, alpha=0.8, label=f"α = {a}" if r["seed"] == 0 else None)
        # kind of gas from the last frame: with G (> 0.5% of cells) = the G-armoured gas, else the two-colour Y/B Life gas
        p = sorted(glob.glob(f"{D}/frames_a{a}/*_s{r['seed']}_t*_L2048.bin"), key=lambda p: int(re.search(r"_t(\d+)_", p).group(1)))[-1]
        x = np.fromfile(p, np.uint8) & 7
        gk.append(bool((x == 6).mean() > 0.005))
    s = np.array(st); gk = np.array(gk); alive = s > 0.015   # a gas; B debris flickers below ~0.011
    summ[a] = dict(steady=st, with_G=gk.tolist(), mean_alive=float(s[alive].mean()) if alive.any() else 0.0,
                   se=float(s[alive].std() / np.sqrt(alive.sum())) if alive.sum() > 1 else 0.0, n_alive=int(alive.sum()), mean_all=float(s.mean()),
                   mean_G=float(s[alive & gk].mean()) if (alive & gk).any() else None, mean_YB=float(s[alive & ~gk].mean()) if (alive & ~gk).any() else None,
                   n_G=int((alive & gk).sum()), n_YB=int((~gk & (s > 0)).sum()))
    for sel, col in ((gk, "#1d55a8"), (~gk, "#e6b400")):
        ax2.scatter([float(a)] * sel.sum(), s[sel], s=12, color=col, alpha=0.7, zorder=2, lw=0)
        m = sel & (s > 0)
        if m.any(): ax2.errorbar(float(a), s[m].mean(), yerr=s[m].std() / np.sqrt(m.sum()) if m.sum() > 1 else 0, fmt="o", color=col, mec="#10131a", mew=0.6, ms=5, zorder=3)
    if alive.sum() < len(s):    # runs without the gas: mark them so a column of zeros is visible
        ax2.scatter(float(a), 0, s=46, marker="x", color="#c1121f", zorder=3, lw=1.4)
        ax2.annotate(f"{alive.sum()}/{len(s)}", (float(a), 0), xytext=(0, 7), textcoords="offset points", ha="center", fontsize=8, color="#c1121f")
from matplotlib.lines import Line2D
ax2.legend(handles=[Line2D([], [], marker="o", ls="", color="#1d55a8", label="runs with G (G-armoured gas)"),
                    Line2D([], [], marker="o", ls="", color="#e6b400", label="runs without G (Y/B gas)"),
                    Line2D([], [], marker="x", ls="", color="#c1121f", label="runs with a gas / all runs")], frameon=False, fontsize=8, loc="center right")
ax1.set_xscale("log"); ax1.set_xlabel("step"); ax1.set_ylabel("changed cells per cell per step"); ax1.legend(frameon=False, fontsize=8.5, ncol=2)
ax1.set_title("Activity of every run (8 seeds per α)", loc="left", fontsize=11)
ax2.set_xlabel("α"); ax2.set_ylabel("steady activity (last 20,000 steps)"); ax2.set_title("Steady activity against α (large dots: mean of each kind)", loc="left", fontsize=11)
for ax in (ax1, ax2):
    ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", color="#e3e6e9", lw=0.6)
fig.tight_layout(); fig.savefig(f"{O}/activity.png", dpi=140)
json.dump(summ, open(f"{O}/summary.json", "w"))
for a in al:
    print(a, f"alive {summ[a]['n_alive']}/8  mean steady activity {summ[a]['mean_alive']:.4f} ± {summ[a]['se']:.4f}  all-run mean {summ[a]['mean_all']:.4f}")
# frames: (alpha, seed, step or None = last)
def frame(a, s, t=None):
    fs = sorted(((int(re.search(r"_t(\d+)_", p).group(1)), p) for p in glob.glob(f"{D}/frames_a{a}/*_s{s}_t*_L2048.bin")))
    if t is not None: fs = [f for f in fs if f[0] <= t]
    t, p = fs[-1]
    x = np.fromfile(p, np.uint8).reshape(2048, 2048) & 7
    b = x.reshape(1024, 2, 1024, 2).transpose(0, 2, 1, 3).reshape(1024, 1024, 4)
    cnt = np.stack([(b == v).sum(-1) for v in range(7)], -1); cnt[..., 0] //= 2
    nm = f"a{a}_s{s}_t{t}"
    Image.fromarray(COL[cnt.argmax(-1)]).resize((768, 768), Image.NEAREST).save(f"{O}/{nm}.png", optimize=True)
    Image.fromarray(COL[x[896:1152, 896:1152]]).save(f"{O}/{nm}_crop.png", optimize=True)
    comp = np.bincount(x.ravel(), minlength=7)[:7] / x.size
    print(nm, " ".join(f"{c}:{v:.3f}" for c, v in zip("eABCOPG", comp)))
    return nm
shots = [frame("1.0", 0), frame("0.960", 0), frame("0.950", 0), frame("0.945", 7), frame("0.940", 1), frame("0.999", 6), frame("0.920", 0), frame("0.900", 1)]
json.dump(shots, open(f"{O}/shots.json", "w"))
