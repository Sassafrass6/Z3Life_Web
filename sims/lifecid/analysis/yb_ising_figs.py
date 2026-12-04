"""Figures for the Y/B Ising-gas section of the Blue/yellow coexistence page.
  yb_search.png  alpha 0.70 weight search (D:/TriLife/runs/yb_ising/search_summary.json from analysis/yb_search.py):
                 m after 10 000 steps over w_Y/w_B (x) and w_R (y); B-wins and Y-wins points marked
  yb_alpha.png   alpha sweep at w = (0.2368, 0.2632, 0.5), L 1024 (D:/TriLife/runs/yb_ising/alpha): (a) activity against step,
                 (b) steady activity and (c) end m against alpha
usage: python yb_ising_figs.py out_dir"""
import glob, json, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
O = sys.argv[1]; os.makedirs(O, exist_ok=True)
INK, MUTE, PRU, CAR = "#10131a", "#555b66", "#0b4f8a", "#c1121f"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})

S = json.load(open("D:/TriLife/runs/yb_ising/search_summary.json"))
fig, ax = plt.subplots(figsize=(5.4, 3.8))
for o in S:
    x, y = o["ratio"], o["wR"]; e = o["ends"]
    if e.get("monoB", 0) == 8:
        ax.scatter(x, y, s=260, marker="s", color="#2f6fdb"); ax.text(x, y, "B", ha="center", va="center", color="white", fontsize=8, fontweight="bold")
    elif e.get("monoY", 0) == 8:
        ax.scatter(x, y, s=260, marker="s", color="#e6b400"); ax.text(x, y, "Y", ha="center", va="center", color="white", fontsize=8, fontweight="bold")
    else:
        sc = ax.scatter(x, y, s=260, marker="s", c=[o["m_end"]], cmap="PuOr_r", vmin=-0.6, vmax=0.6)
        ax.text(x, y, f"{o['m_end']:+.2f}".replace("+0.", "+.").replace("-0.", "-."), ha="center", va="center", fontsize=6.5, color=INK)
ax.scatter(0.9, 0.5, s=520, marker="s", facecolor="none", edgecolor=CAR, lw=1.6)
ax.set_xlabel("w$_Y$ / w$_B$"); ax.set_ylabel("w$_R$"); ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0]); ax.set_yticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
ax.set_xlim(0.44, 1.06); ax.set_ylim(-0.06, 0.56)
cb = fig.colorbar(sc, ax=ax, pad=0.02); cb.set_label("m after 10,000 steps")
fig.tight_layout(); fig.savefig(f"{O}/yb_search.png", dpi=150); plt.close(fig)

D = "D:/TriLife/runs/yb_ising/alpha"
fns = sorted(glob.glob(f"{D}/a*.jsonl"), key=lambda f: float(re.search(r"a([\d.]+)\.jsonl", f).group(1)))
al = [float(re.search(r"a([\d.]+)\.jsonl", f).group(1)) for f in fns]
fig, (a1, a2, b2) = plt.subplots(1, 3, figsize=(13, 3.6), gridspec_kw=dict(width_ratios=[1.3, 1, 1]))
cm = plt.cm.viridis; norm = plt.Normalize(min(al), max(al))
st, ms = [], []
for a, fn in zip(al, fns):
    s_a, m_a = [], []
    for line in open(fn):
        r = json.loads(line); L = r["L"]; e = r["act_series"]["every"]
        ch = np.array(r["act_series"]["changed"], float) / L ** 2; t = (np.arange(len(ch)) + 1) * e
        a1.plot(t, ch, color=cm(norm(a)), lw=0.6, alpha=0.8)
        h = next((r[k] for k in ("mono_step", "settled_step", "absorbed_step") if r[k] is not None), None)
        s_a.append(0.0 if h else float(ch[-500:].mean()))
        p = sorted(glob.glob(f"{D}/frames_a{re.search(r'a([0-9.]+)[.]jsonl', fn).group(1)}/*_s{r['seed']}_t*_L{L}.bin"), key=lambda p: int(re.search(r"_t(\d+)_", p).group(1)))[-1]
        x = np.fromfile(p, np.uint8) & 7; c = np.bincount(x, minlength=7)
        Y, B = c[1] + c[6], c[2] + c[5]; m_a.append((Y - B) / (Y + B))
    st.append(s_a); ms.append(m_a)
a1.set_xscale("log"); a1.set_xlim(10, 5e4); a1.set_ylim(0, None); a1.set_xlabel("step"); a1.set_ylabel("changed cells per cell per step")
sm = plt.cm.ScalarMappable(cmap=cm, norm=norm); fig.colorbar(sm, ax=a1, pad=0.02).set_label("α")
a1.set_title("(a) activity, 8 seeds per α", loc="left", fontsize=10)
st = np.array(st); ms = np.array(ms)
a2.plot(al, st.mean(1), "o-", color=PRU)
a2.set_xlabel("α"); a2.set_ylabel("steady activity (last 5,000 steps)"); a2.axvline(0.910, color=CAR, ls="--", lw=0.9)
a2.text(0.912, st.max() * 0.95, "plain Life α$_c$", color=CAR, fontsize=8.5)
a2.set_title("(b) steady activity", loc="left", fontsize=10)
b2.errorbar(al, ms.mean(1), yerr=ms.std(1) / np.sqrt(ms.shape[1]), fmt="o-", color="#8a6d1f", ms=4, capsize=2)
b2.axhline(0, color=MUTE, lw=0.6); b2.axvline(0.910, color=CAR, ls="--", lw=0.9)
b2.set_xlabel("α"); b2.set_ylabel("m = (Y − B)/(Y + B) at the end"); b2.set_title("(c) colour balance", loc="left", fontsize=10)
fig.tight_layout(); fig.savefig(f"{O}/yb_alpha.png", dpi=150); plt.close(fig)
print("alphas", al); print("steady", st.mean(1).round(4)); print("m", ms.mean(1).round(3), (ms.std(1) / np.sqrt(8)).round(3))
