"""Damage spreading at the chaotic spot w = (0.5, 0.1, 0.4) and across its edge (configs/damage_edge.sh).
 spot_L256/L512: front speed v (R = v t fitted for 5 < R < L/5), saturation level of D, survival of the damage.
 line_wY05 (w_B scan at w_Y = 0.5) and alpha_spot (alpha scan): per parameter value the damage survival P(t),
 mean damage D(t) over all runs, R^2 over surviving runs, end values; at a damage-spreading transition
 P ~ t^-delta, D ~ t^theta, R^2 ~ t^(2/z) (2D DP: delta 0.451, theta 0.230, 2/z 1.133).
usage: python damage_edge.py [run dir] [out dir] [suffix, e.g. _a1]"""
import json, sys, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = sys.argv[1] if len(sys.argv) > 1 else "D:/TriLife/runs/damage"
O = sys.argv[2] if len(sys.argv) > 2 else "viz/damage"
SUF = sys.argv[3] if len(sys.argv) > 3 else ""
os.makedirs(O, exist_ok=True)


def load(f):
    return [json.loads(l) for l in open(f)] if os.path.exists(f) else []


def curves(rs):
    t = np.array(rs[0]["t"], float) - rs[0]["burn"]
    Dm = np.array([r["D"] for r in rs], float)
    R2 = np.array([r["R2"] for r in rs], float)
    surv = (Dm > 0).mean(0)
    dmean = Dm.mean(0)
    r2s = np.array([R2[Dm[:, j] > 0, j].mean() if (Dm[:, j] > 0).any() else np.nan for j in range(len(t))])
    return t, surv, dmean, r2s


def slope(t, y, lo, hi):
    m = (t >= lo) & (t <= hi) & (y > 0) & np.isfinite(y)
    return np.polyfit(np.log(t[m]), np.log(y[m]), 1)[0] if m.sum() > 3 else np.nan


summary = {}
# 1. spot
fig, axs = plt.subplots(1, 3, figsize=(15, 4))
for L, c in ((256, "C0"), (512, "C3")):
    rs = load(f"{D}/spot_L{L}{SUF}.jsonl")
    if not rs:
        continue
    t, surv, dmean, r2s = curves(rs)
    R = np.sqrt(r2s)
    m = (R > 5) & (R < L / 5)
    v = np.polyfit(t[m], R[m], 1)[0] if m.sum() > 3 else np.nan
    z = slope(t, R, t[m][0] if m.any() else 1, t[m][-1] if m.any() else 2)
    N = L * L
    act = np.mean([np.mean(r["act"][-100:]) for r in rs])
    sat = dmean[-200:].mean() / N
    summary[f"spot_L{L}{SUF}"] = dict(n=len(rs), v=float(v), one_over_z=float(z), D_sat=float(sat), surv_end=float(surv[-1]), act=float(act))
    axs[0].plot(t, surv, c, label=f"L {L}")
    axs[1].plot(t, dmean / N, c, label=f"L {L}")
    axs[2].plot(t, R, c, label=f"L {L}: v = {v:.3f} cells/step, 1/z = {z:.2f}")
axs[0].set_ylabel("share of runs with damage"); axs[1].set_ylabel("mean D / N"); axs[2].set_ylabel("damage radius R")
for ax in axs:
    ax.set_xscale("log"); ax.set_xlabel("steps after the flip"); ax.grid(alpha=.3); ax.legend(fontsize=8)
axs[1].set_yscale("log"); axs[2].set_yscale("log")
fig.suptitle(f"v7.4 at w = (0.5, 0.1, 0.4), α = {'1' if SUF == '_a1' else '0.99'}: damage from one flipped cell (64 seeds)", fontsize=10)
fig.tight_layout(); fig.savefig(f"{O}/spot{SUF}.png", dpi=120); plt.close(fig)


# 2. scans
def scan(fname, key, label, tag):
    rs = load(f"{D}/{fname}")
    tag = tag + SUF
    if not rs:
        return
    groups = {}
    for r in rs:
        groups.setdefault(round(key(r), 4), []).append(r)
    ks = sorted(groups)
    cm = plt.cm.viridis(np.linspace(0, 0.95, len(ks)))
    fig, axs = plt.subplots(1, 4, figsize=(20, 4.2))
    rows = []
    for k, c in zip(ks, cm):
        g = groups[k]
        t, surv, dmean, r2s = curves(g)
        N = g[0]["L"] ** 2
        act = np.mean([np.mean(r["act"][-50:]) for r in g])
        frozen = np.mean([r["ref_frozen_step"] is not None for r in g])
        row = dict(x=k, n=len(g), surv_end=float(surv[-1]), D_end=float(dmean[-1] / N), act=float(act), frozen=float(frozen),
                   delta=float(-slope(t, surv, 100, 5000)), theta=float(slope(t, dmean, 100, 5000)),
                   two_over_z=float(slope(t, r2s, 100, 2000)))
        rows.append(row)
        axs[0].plot(t, surv, color=c, lw=1.2, label=f"{k:g}")
        axs[1].plot(t, np.maximum(dmean, 1e-2), color=c, lw=1.2)
        axs[2].plot(t, r2s, color=c, lw=1.2)
    tt = np.logspace(2, 4.3, 5)
    axs[0].plot(tt, 0.5 * (tt / 100) ** -0.451, "k--", lw=0.8, label="DP t^-0.451")
    axs[1].plot(tt, 3 * (tt / 100) ** 0.230, "k--", lw=0.8, label="DP t^0.230")
    axs[2].plot(tt, 30 * (tt / 100) ** 1.133, "k--", lw=0.8, label="DP t^1.133")
    for ax in axs[:3]:
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("steps after the flip"); ax.grid(alpha=.3)
    axs[0].set_ylabel("share of runs with damage P(t)"); axs[1].set_ylabel("mean damage D(t), all runs"); axs[2].set_ylabel("R² of surviving damage")
    axs[0].legend(fontsize=6, ncol=2, title=label, title_fontsize=7); axs[1].legend(fontsize=7); axs[2].legend(fontsize=7)
    x = [r["x"] for r in rows]
    axs[3].plot(x, [r["surv_end"] for r in rows], "o-", label="damage left at the end")
    axs[3].plot(x, [r["D_end"] / max(1e-9, max(q["D_end"] for q in rows)) for r in rows], "s-", label="final D/N (scaled to max)")
    axs[3].plot(x, [r["frozen"] for r in rows], "^-", label="reference frozen")
    axs[3].plot(x, [r["act"] / max(1e-9, max(q["act"] for q in rows)) for r in rows], "d-", label="activity (scaled to max)")
    axs[3].set_xlabel(label); axs[3].grid(alpha=.3); axs[3].legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f"{O}/{tag}.png", dpi=120); plt.close(fig)
    summary[tag] = rows
    print(f"\n{tag}: {label}")
    print(f"{'x':>7} {'n':>3} {'P_end':>6} {'D/N':>7} {'act':>7} {'frozen':>6} | {'delta':>6} {'theta':>6} {'2/z':>6}")
    for r in rows:
        print(f"{r['x']:7.3f} {r['n']:3d} {r['surv_end']:6.2f} {r['D_end']:7.4f} {r['act']:7.4f} {r['frozen']:6.2f} | {r['delta']:6.2f} {r['theta']:6.2f} {r['two_over_z']:6.2f}")


scan(f"line_wY05{SUF}.jsonl", lambda r: r["w"][1], "w_B (w_Y = 0.5, w_R = 0.5 − w_B)", "line_wY05")
if not SUF:
    scan("alpha_spot.jsonl", lambda r: r["alpha"], "α at w = (0.5, 0.1, 0.4)", "alpha_spot")
json.dump(summary, open(f"{O}/edge_summary{SUF}.json", "w"), indent=1)
for k, v in summary.items():
    if k.startswith("spot"):
        print(k, {a: round(b, 4) if isinstance(b, float) else b for a, b in v.items()})
print("wrote", O)
