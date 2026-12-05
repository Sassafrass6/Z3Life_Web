"""Size test at the centre point w = (1/3, 1/3, 1/3) near alpha = 1 (configs/centre_size_L64_2048.sh and
centre_size_L4096.sh): v7.4, decay 0, alpha 0.9, 0.99, 0.999, 0.9999, L = 64 ... 4096, 100,000 steps.
Writes, into <out dir>: activity.png (steady activity and gas share against alpha and L), traces.png (mean activity
against step per L, one panel per alpha), boards png files, summary.json, and compact data for the figure folder.
usage: python centre_size.py <out dir> [--data <figure data dir>]"""
import glob, json, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from PIL import Image

D = "D:/TriLife/runs/crit/centre_size"
O = sys.argv[1]; os.makedirs(O, exist_ok=True)
DATA = sys.argv[sys.argv.index("--data") + 1] if "--data" in sys.argv else None
GAS_MIN = 0.015
STEADY_FROM = 80000          # steady activity = mean over the last 20,000 steps
COL = np.array([[246, 247, 249], [230, 180, 0], [47, 111, 219], [217, 58, 58], [242, 140, 40], [138, 79, 199], [46, 158, 79]], np.uint8)
ALS = ["0.9", "0.99", "0.999", "0.9999"]
LS = [L for L in (64, 128, 256, 512, 1024, 2048, 4096) if glob.glob(f"{D}/L{L}_a*.jsonl")]
BINS = np.unique(np.logspace(1, 5, 160).astype(int))   # log-spaced step bins for the stored traces


def halt(r):
    for k, nm in (("absorbed_step", "absorbed"), ("settled_step", "settled"), ("mono_step", "mono")):
        if r[k] is not None:
            return nm, r[k]
    return "cap", r["n_steps"]


def frames(L, a, s):
    fs = glob.glob(f"{D}/frames_L{L}_a{a}/*_s{s}_t*_L{L}.bin")
    return sorted((int(re.search(r"_t(\d+)_", p).group(1)), p) for p in fs)


def spread(L, a, s, end):
    """burst spread R over the last ~100 steps (see analysis/burst_motion.py): gas 4-6, oscillators ~1.4"""
    fs = [(t, p) for t, p in frames(L, a, s) if t >= end - 120]
    if len(fs) < 6:
        return None
    X = [np.fromfile(p, np.uint8).reshape(L, L) & 7 for _, p in fs]
    C = [X[k] != X[k + 1] for k in range(len(X) - 1)]
    n = np.array([c.sum() for c in C], float)
    return float(np.any(C, axis=0).sum() / n.mean()) if n.mean() > 0 else None


runs, summ = [], {}
for L in LS:
    for a in ALS:
        fn = f"{D}/L{L}_a{a}.jsonl"
        if not os.path.exists(fn):
            continue
        R = [json.loads(l) for l in open(fn)]
        if not R:
            continue
        st, Rs, tr = [], [], []
        for r in R:
            e = r["act_series"]["every"]; ch = np.array(r["act_series"]["changed"], float) / L**2
            t = (np.arange(len(ch)) + 1) * e
            kind, hs = halt(r)
            s = 0.0 if kind != "cap" else float(ch[t > STEADY_FROM].mean())
            full = np.zeros(100000 // e); full[:len(ch)] = ch[:len(full)]
            tt = (np.arange(len(full)) + 1) * e
            binned = [float(full[(tt >= lo) & (tt < hi)].mean()) if ((tt >= lo) & (tt < hi)).any() else None for lo, hi in zip(BINS[:-1], BINS[1:])]
            tr.append(full)
            sp = spread(L, a, r["seed"], r["n_steps"]) if (kind == "cap" and s > GAS_MIN and len(Rs) < 8) else None
            if sp is not None:
                Rs.append(sp)
            st.append(s)
            runs.append(dict(L=L, alpha=float(a), seed=r["seed"], halt=kind, halt_step=hs, steady=s, final_rho=r["final_rho"],
                             spread=sp, series=[[int(lo), v] for lo, v in zip(BINS[:-1], binned) if v is not None]))
        s = np.array(st); g = s > GAS_MIN
        kinds = [halt(r)[0] for r in R]
        fr = np.array([r["final_rho"] for r in R])
        summ[f"{L}|{a}"] = dict(L=L, alpha=a, n=len(R), n_gas=int(g.sum()), absorbed=kinds.count("absorbed"), settled=kinds.count("settled"),
                               mono=kinds.count("mono"), n_froze=kinds.count("absorbed") + kinds.count("settled") + int(sum(1 for k, x in zip(kinds, s) if k == "cap" and x <= GAS_MIN)), steady=float(s[g].mean()) if g.any() else None,
                               se=float(s[g].std() / np.sqrt(g.sum())) if g.sum() > 1 else None,
                               rho_gas=fr[g].mean(0).tolist() if g.any() else None, spread=float(np.median(Rs)) if Rs else None,
                               trace=np.mean(tr, 0)[::10].tolist())
        print(f"L{L:5d} a{a:7s} gas {g.sum():3d}/{len(R):<3d} steady {summ[f'{L}|{a}']['steady'] or 0:.4f}  R {summ[f'{L}|{a}']['spread']}")

# ---- figure 1: steady activity against 1 - alpha per L, and share of runs holding the gas against L per alpha
cmL = plt.cm.viridis
cL = {L: cmL(i / max(1, len(LS) - 1)) for i, L in enumerate(LS)}
cmA = plt.cm.plasma
cA = {a: cmA(0.1 + 0.75 * i / 3) for i, a in enumerate(ALS)}
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.2))
x = {a: 1 - float(a) for a in ALS}
for L in LS:
    pts = [(x[a], summ[f"{L}|{a}"]["steady"], summ[f"{L}|{a}"]["se"] or 0) for a in ALS if f"{L}|{a}" in summ and summ[f"{L}|{a}"]["steady"]]
    if pts:
        xs, ys, es = zip(*pts)
        ax1.errorbar(xs, ys, yerr=es, marker="o", ms=5, lw=1.4, color=cL[L], label=f"L = {L}", capsize=2)
ax1.set_xscale("log"); ax1.invert_xaxis()
ax1.set_xticks([x[a] for a in ALS]); ax1.set_xticklabels([f"α = {a}" for a in ALS])
ax1.set_ylabel("steady activity of the gas runs\n(last 20,000 steps)")
ax1.set_title("Steady activity of the runs holding a gas", loc="left", fontsize=11)
ax1.legend(frameon=False, fontsize=8.5, ncol=2)
for a in ALS:
    pts = [(L, summ[f"{L}|{a}"]["n_froze"] / summ[f"{L}|{a}"]["n"], summ[f"{L}|{a}"]["mono"] / summ[f"{L}|{a}"]["n"]) for L in LS if f"{L}|{a}" in summ]
    xs, ys, ms = zip(*pts)
    ax2.plot(xs, ys, marker="o", ms=5, lw=1.4, color=cA[a], label=f"α = {a}: froze")
    ax2.plot(xs, ms, marker="s", ms=4, lw=1.0, ls="--", mfc="none", color=cA[a], label=f"α = {a}: lost G, stopped")
ax2.set_xscale("log", base=2); ax2.set_xticks(LS); ax2.set_xticklabels([str(L) for L in LS])
ax2.set_xlabel("board size L"); ax2.set_ylabel("share of runs by step 100,000"); ax2.set_ylim(0, 0.62)
ax2.set_title("Runs that froze, and runs stopped when the last G went (Y still live)", loc="left", fontsize=10)
ax2.legend(frameon=False, fontsize=7.5, loc="upper right", ncol=2)
for ax in (ax1, ax2):
    ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", color="#e3e6e9", lw=0.6)
fig.tight_layout(); fig.savefig(f"{O}/activity.png", dpi=140); plt.close(fig)

# ---- figure 2: mean activity against step, one panel per alpha, one line per L (all runs; halted runs count as 0)
fig, axs = plt.subplots(1, 4, figsize=(13, 3.6), sharey=True)
for ax, a in zip(axs, ALS):
    for L in LS:
        k = f"{L}|{a}"
        if k not in summ:
            continue
        y = np.array(summ[k]["trace"]); t = (np.arange(len(y)) * 10 + 1) * 10
        ax.plot(t, y, color=cL[L], lw=1.0, label=f"L = {L}")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_title(f"α = {a}", loc="left", fontsize=11); ax.set_xlabel("step")
    ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", color="#e3e6e9", lw=0.6)
axs[0].set_ylabel("mean changed cells per cell per step"); axs[0].legend(frameon=False, fontsize=8)
fig.tight_layout(); fig.savefig(f"{O}/traces.png", dpi=140); plt.close(fig)


# ---- figure 3: mean density of each species against step at L = 2048 (8 seeds), one panel per alpha
SP = [("rho_A", "Y", "#E6B606"), ("rho_B", "B", "#2f6fdb"), ("rho_C", "R", "#E2342E"), ("rho_G", "G", "#2e9e4f")]
species = {}
fig, axs = plt.subplots(1, 4, figsize=(13, 3.4), sharey=True)
for ax, a in zip(axs, ALS):
    R = [json.loads(l) for l in open(f"{D}/L2048_a{a}.jsonl")]
    te = np.array(R[0]["tau_edges"]); t = np.sqrt(te[:-1] * te[1:]) / float(a)
    species[a] = dict(step=t.tolist())
    for key, nm, col in SP:
        y = np.array([[np.nan if v is None else v for v in r[key]] for r in R], float)
        m = np.nanmean(y, 0); species[a][nm] = [None if np.isnan(v) else float(v) for v in m]
        ax.plot(t, m, color=col, lw=1.4, label=nm)
    ax.set_xscale("log"); ax.set_title(f"α = {a}", loc="left", fontsize=11); ax.set_xlabel("step")
    ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="y", color="#e3e6e9", lw=0.6)
axs[0].set_ylabel("share of cells (L = 2048, mean of 8)"); axs[0].legend(frameon=False, fontsize=8.5)
fig.tight_layout(); fig.savefig(f"{O}/species.png", dpi=140); plt.close(fig)

# ---- boards: last frame, seed 0. Large L: central 256 x 256 crop; L = 256: whole board; L = 64: a failed and a gas run
def last(L, a, s):
    fs = frames(L, a, s)
    return (fs[-1][0], np.fromfile(fs[-1][1], np.uint8).reshape(L, L) & 7) if fs else (None, None)


shots, crops = [], []
Lbig = max(L for L in LS if all(f"{L}|{a}" in summ for a in ALS))
for a in ALS:
    for L, kind in ((Lbig, "crop"), (256, "whole")):
        t, x = last(L, a, 0)
        if x is None:
            continue
        c = L // 2
        img = x[c - 128:c + 128, c - 128:c + 128] if kind == "crop" else x
        nm = f"L{L}_a{a}_s0_t{t}"
        Image.fromarray(COL[img]).resize((512, 512), Image.NEAREST).save(f"{O}/{nm}.png", optimize=True)
        comp = np.bincount(x.ravel(), minlength=7)[:7] / x.size
        shots.append(dict(file=f"{nm}.png", L=L, alpha=a, seed=0, step=t, kind=kind, comp=comp.tolist()))
        if kind == "crop":
            crops.append(img)
json.dump(shots, open(f"{O}/shots.json", "w"))
json.dump({k: {kk: vv for kk, vv in v.items() if kk != "trace"} for k, v in summ.items()}, open(f"{O}/summary.json", "w"), indent=1)

if DATA:
    os.makedirs(DATA, exist_ok=True)
    json.dump(runs, open(f"{DATA}/runs.json", "w"))
    json.dump({k: {kk: vv for kk, vv in v.items() if kk != "trace"} for k, v in summ.items()}, open(f"{DATA}/summary.json", "w"), indent=1)
    json.dump(species, open(f"{DATA}/species_L2048.json", "w"))
    json.dump({k: v["trace"] for k, v in summ.items()}, open(f"{DATA}/mean_traces.json", "w"))
    np.save(f"{DATA}/boards.npy", np.array(crops, np.uint8))
    json.dump(dict(L=Lbig, alphas=ALS, seed=0, cells=256, steps=[s["step"] for s in shots if s["kind"] == "crop"]), open(f"{DATA}/boards.json", "w"))
    print("data ->", DATA)
