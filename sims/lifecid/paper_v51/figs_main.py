"""Figures for the v5.1 paper (paper_v51/figs/*.pdf, *.png)."""
import json, base64
from collections import defaultdict
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "font.family": "serif"})
COL = np.array([[246,247,249],[230,180,0],[47,111,219],[217,58,58],[242,140,40],[138,79,199],[46,158,79]]) / 255
CM = ListedColormap(COL)
OUT = "paper_v51/figs/"

def save(fig, name):
    fig.savefig(OUT + name + ".pdf", bbox_inches="tight"); fig.savefig(OUT + name + ".png", dpi=200, bbox_inches="tight"); plt.close(fig)

# ---------- Fig 1: final states (crops) for crystal and gas points, alpha = 0.59
crops, info = {}, {}
for line in open("runs/v51/dense059.jsonl"):
    r = json.loads(line)
    w = tuple(round(x, 2) for x in r["w"])
    if "crop64" in r:
        crops[w] = np.frombuffer(base64.b64decode(r["crop64"]), np.uint8).reshape(64, 64) & 7
        info[w] = (r["settled_tau"] if r["settled_tau"] is not None else r["absorbed_tau"], sum(r["final_rho"]), sum(r["final_rho"][3:]))
picks = [((0.62, 0.28, 0.10), "crystal"), ((0.10, 0.80, 0.10), "crystal"), ((0.26, 0.64, 0.10), "gas"), ((0.50, 0.40, 0.10), "gas")]
fig, axs = plt.subplots(1, 4, figsize=(7.0, 2.0))
for a, (w, kind) in zip(axs, picks):
    a.imshow(crops[w], cmap=CM, vmin=-0.5, vmax=6.5, interpolation="nearest"); a.set_xticks([]); a.set_yticks([])
    st, live, prod = info[w]
    a.set_title(f"{kind}, w=({w[0]:.2f},{w[1]:.2f},{w[2]:.2f})" + chr(10) + (f"settled at tau = {st:.0f}" if st else "active at tau = 3540") + chr(10) + f"live {live:.2f}, products {prod:.2f}", fontsize=6.5)
h = [plt.Rectangle((0, 0), 1, 1, color=COL[k]) for k in range(1, 7)]
fig.legend(h, ["A", "B", "C", "O", "P", "G"], ncol=6, loc="lower center", bbox_to_anchor=(0.5, -0.06), frameon=False)
save(fig, "fig1_states")

# ---------- Fig 2: alpha sweeps (v5.1 vs v5)
def sweep(name):
    D = json.load(open(f"viz/{name}/v5_sweep.json")); L = D["layers"]; out = defaultdict(list)
    for a in D["alphas"]:
        a_ = str(a); out["a"].append(a)
        out["live"].append(np.nanmean(L["live"][a_]))
        out["prod"].append(sum(np.nanmean(L["rho_" + t][a_]) for t in "OPG"))
        out["frozen"].append(np.nanmean(L["frozen"][a_]))
        out["sens"].append(np.mean([1 if (v or 0) > 0.5 else 0 for v in L["outcome_entropy"][a_]]))
    return {k: np.array(v) for k, v in out.items()}
s51, s5 = sweep("v51"), sweep("v5")
fig, axs = plt.subplots(1, 3, figsize=(7.0, 1.9))
for a, k, lab in zip(axs, ("live", "prod", "frozen"), ("live density", "product fraction (G+P+O)", r"frozen ($\chi=0$) by $\tau=4000$")):
    a.plot(s51["a"], s51[k], "o-", ms=3, color="#2f6fdb", label="v5.1")
    a.plot(s5["a"], s5[k], "s--", ms=2.5, color="#8c8c8c", label="v5")
    a.set_xlabel(r"$\alpha$"); a.set_ylabel(lab)
axs[0].legend(frameon=False)
fig.tight_layout(); save(fig, "fig2_alpha")
json.dump({"v51": {k: v.tolist() for k, v in s51.items()}, "v5": {k: v.tolist() for k, v in s5.items()}}, open(OUT + "fig2_data.json", "w"))

# ---------- Fig 4: profile at w_C = 0.10 across the triangle
G = defaultdict(list)
for f in ("runs/v51/dense059.jsonl", "runs/v51/fill059.jsonl"):
    for line in open(f):
        r = json.loads(line); w = tuple(round(x, 4) for x in r["w"])
        st = r["settled_step"] if r["settled_step"] is not None else r["absorbed_step"]
        rho = np.array(r["final_rho"])
        chi = [c for c in r["chi"] if c is not None]
        G[w].append((st is not None, rho.sum(), rho[3:].sum(), chi[-1] if chi else np.nan))
wc = 0.10; xs, M = [], []
for wa in np.round(np.arange(0, 0.9001, 0.01), 2):
    g = G.get((wa, round(1 - wc - wa, 4), wc))
    if g: xs.append(wa); M.append(np.array(g, float).mean(0))
xs, M = np.array(xs), np.array(M)
fig, axs = plt.subplots(3, 1, figsize=(3.4, 3.6), sharex=True)
axs[0].plot(xs, M[:, 0], "o-", ms=2.5, color="k"); axs[0].set_ylabel("settled\nfraction")
axs[1].plot(xs, M[:, 1], "o-", ms=2.5, color="#2f6fdb", label=r"$\rho$ (live)"); axs[1].plot(xs, M[:, 2], "s-", ms=2.5, color="#8a4fc7", label="products"); axs[1].legend(frameon=False, ncol=2, loc="lower right", bbox_to_anchor=(1.0, 1.0), borderaxespad=0.1); axs[1].set_ylabel("density")
axs[2].semilogy(xs, np.maximum(M[:, 3], 1e-4), "o-", ms=2.5, color="#d93a3a"); axs[2].set_ylabel(r"$\chi$ (final)"); axs[2].set_xlabel(r"$w_A$  ($w_C$ = 0.10, $w_B = 0.9 - w_A$)")
lines = {r"$w_A{=}2w_C$": 0.20, r"$w_B{=}2w_A$": 0.30, r"$w_A{=}w_B$": 0.45, r"$w_A{=}2w_B$": 0.60}
for a in axs:
    for k, v in lines.items():
        a.axvline(v, color="#c0392b", lw=0.6, ls="--")
for n_, (k, v) in enumerate(lines.items()):
    axs[0].text(v, 1.05 + 0.17 * (n_ % 2), k, rotation=0, ha="center", fontsize=5.5, color="#c0392b", transform=axs[0].get_xaxis_transform())
fig.tight_layout(); save(fig, "fig4_profile")
print("ok")
