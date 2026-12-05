"""Damage-spreading map over the weight triangle (runs from configs/damage_map.sh, lifecid v5damage).
Per point (16 seeds): share of runs whose damage survives to the end, mean final damage D/N, spreading
exponent of the damage radius R = sqrt(mean squared distance) ~ t^(1/z) (fit over the growth part, before
R reaches L/4), and the reference activity at the end. Plain asynchronous Life is the reference.
Damage of runs whose reference is frozen is reported apart: there the twin can only revive or stay a defect.
usage: python damage_map.py [alpha] [run dir] [out dir]"""
import json, sys, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation

A = sys.argv[1] if len(sys.argv) > 1 else "0.99"
D = sys.argv[2] if len(sys.argv) > 2 else "D:/TriLife/runs/damage"
O = sys.argv[3] if len(sys.argv) > 3 else "viz/damage"
os.makedirs(O, exist_ok=True)


def load(f):
    return [json.loads(l) for l in open(f)] if os.path.exists(f) else []


def run_stats(r):
    L = r["L"]; N = L * L
    t = np.array(r["t"], float) - r["burn"]; Dd = np.array(r["D"], float); R = np.sqrt(np.array(r["R2"], float))
    alive = r["healed_step"] is None and Dd[-1] > 0
    z = None
    m = (Dd > 0) & (R > 2) & (R < L / 4) & (t > 0)
    if m.sum() >= 5 and np.ptp(np.log(t[m])) > 0.7:
        z = np.polyfit(np.log(t[m]), np.log(R[m]), 1)[0]
    # time for the damage radius to reach L/4 (None if never)
    reach = t[np.argmax(R >= L / 4)] if (R >= L / 4).any() else None
    return dict(alive=alive, dfin=Dd[-1] / N, dmax=Dd.max() / N, z=z, reach=reach, act=float(np.mean(r["act"][-50:])),
                frozen=r["ref_frozen_step"] is not None)


def summarise(rs):
    s = [run_stats(r) for r in rs]
    zs = [x["z"] for x in s if x["z"] is not None]
    rch = [x["reach"] for x in s if x["reach"] is not None]
    return dict(n=len(s), p_alive=np.mean([x["alive"] for x in s]), dfin=np.mean([x["dfin"] for x in s]),
                dfin_alive=np.mean([x["dfin"] for x in s if x["alive"]]) if any(x["alive"] for x in s) else 0.0,
                z=float(np.median(zs)) if zs else None, n_z=len(zs), reach=float(np.median(rch)) if rch else None,
                n_reach=len(rch), act=np.mean([x["act"] for x in s]), frozen=np.mean([x["frozen"] for x in s]))


runs = load(f"{D}/map_a{A}.jsonl")
life = load(f"{D}/life_a{A}.jsonl")
pts = {}
for r in runs:
    pts.setdefault(tuple(round(x, 4) for x in r["w"]), []).append(r)
S = {k: summarise(v) for k, v in sorted(pts.items())}
LS = summarise(life) if life else None

out = {"alpha": A, "points": [dict(w=list(k), **{a: (float(b) if isinstance(b, (np.floating, float)) else b) for a, b in v.items()}) for k, v in S.items()],
       "life": {a: (float(b) if isinstance(b, (np.floating, float)) else b) for a, b in LS.items()} if LS else None}
json.dump(out, open(f"{O}/damage_a{A}.json", "w"), indent=1)

print(f"alpha {A}: {len(runs)} runs at {len(S)} points")
if LS:
    print(f"plain Life: survive {LS['p_alive']:.2f}  D/N {LS['dfin']:.4f}  z {LS['z']}  ({LS['n_z']})  reach L/4 {LS['reach']} ({LS['n_reach']})  act {LS['act']:.4f}  frozen {LS['frozen']:.2f}")
print(f"{'wY':>5} {'wB':>5} {'wR':>5} | surv  D/N(all) D/N(surv)  1/z   n  reachL/4   n | act    frozen")
for k, v in S.items():
    zz = f"{v['z']:.2f}" if v['z'] is not None else "  — "
    rr = f"{v['reach']:8.0f}" if v['reach'] is not None else "       —"
    print(f"{k[0]:5.2f} {k[1]:5.2f} {k[2]:5.2f} | {v['p_alive']:.2f}  {v['dfin']:.4f}   {v['dfin_alive']:.4f}   {zz} {v['n_z']:3d} {rr} {v['n_reach']:3d} | {v['act']:.4f} {v['frozen']:.2f}")

# ternary maps: Y corner bottom left, B bottom right, R top
W = np.array(list(S.keys()))
x = W[:, 1] + W[:, 2] / 2; y = W[:, 2] * np.sqrt(3) / 2
tri = Triangulation(x, y)
panels = [("p_alive", "share of runs with damage left", "viridis", (0, 1)),
          ("dfin", "final damage D/N", "magma", None),
          ("z", "spreading exponent 1/z  (1 ballistic, ½ diffusive)", "coolwarm", (0, 1.0)),
          ("act", "activity of the reference copy (end)", "cividis", None),
          ("frozen", "share of reference runs frozen", "Greys", (0, 1))]
fig, axs = plt.subplots(1, len(panels), figsize=(4.2 * len(panels), 4.4))
for ax, (key, title, cm, lim) in zip(axs, panels):
    v = np.array([S[tuple(k)][key] if S[tuple(k)][key] is not None else np.nan for k in W], float)
    vmin, vmax = lim if lim else (np.nanmin(v), np.nanmax(v))
    t2 = Triangulation(x, y)
    bad = np.isnan(v)
    t2.set_mask(bad[t2.triangles].any(axis=1))
    im = ax.tripcolor(t2, np.where(bad, 0, v), shading="gouraud", cmap=cm, vmin=vmin, vmax=vmax)
    ax.plot(x[bad], y[bad], "x", color="0.5", ms=4)
    ax.plot(x, y, ".", color="w", ms=1.5, alpha=0.6)
    ax.plot([0, 1, 0.5, 0], [0, 0, np.sqrt(3) / 2, 0], color="0.2", lw=0.8)
    ax.text(-0.04, -0.06, "Y", ha="center", fontweight="bold"); ax.text(1.04, -0.06, "B", ha="center", fontweight="bold")
    ax.text(0.5, 0.9, "R", ha="center", fontweight="bold")
    ax.set_aspect("equal"); ax.axis("off"); ax.set_title(title, fontsize=10)
    fig.colorbar(im, ax=ax, shrink=0.65, pad=0.02)
fig.suptitle(f"v7.4 damage spreading, α = {A}, L = 256, 16 seeds per point (grid 0.1), 20,000 steps after the flip"
             + (f";  plain Life: damage left in {LS['p_alive']:.0%}, D/N = {LS['dfin']:.3f}, 1/z = {LS['z']:.2f}" if LS else ""), fontsize=10)
fig.tight_layout(); fig.savefig(f"{O}/damage_map_a{A}.png", dpi=130); plt.close(fig)

# D(t) and R(t) for a few points plus plain Life
pick = sorted(S, key=lambda k: S[k]["dfin"])
show = [pick[-1], pick[len(pick) // 2], pick[len(pick) // 4]] + [k for k in S if abs(k[0] - 1 / 3) < .02 and abs(k[1] - 1 / 3) < .02]
fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
for k, c in zip(show, plt.cm.tab10.colors):
    for r in pts[k]:
        t = np.array(r["t"]) - r["burn"]
        axs[0].plot(t, np.maximum(r["D"], 0.8), color=c, lw=0.5, alpha=0.5)
        axs[1].plot(t, np.sqrt(np.maximum(r["R2"], 0.5)), color=c, lw=0.5, alpha=0.5)
    axs[0].plot([], [], color=c, label=f"w = ({k[0]:.1f}, {k[1]:.1f}, {k[2]:.1f})")
for r in life:
    t = np.array(r["t"]) - r["burn"]
    axs[0].plot(t, np.maximum(r["D"], 0.8), color="k", lw=0.4, alpha=0.35)
    axs[1].plot(t, np.sqrt(np.maximum(r["R2"], 0.5)), color="k", lw=0.4, alpha=0.35)
axs[0].plot([], [], color="k", label="plain Life")
tt = np.logspace(1, 4.3, 10)
axs[1].plot(tt, 0.3 * tt, "k--", lw=0.8, label="∝ t (ballistic)"); axs[1].plot(tt, 1.0 * tt ** 0.5, "k:", lw=0.8, label="∝ t^½")
for ax in axs: ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("steps after the flip"); ax.grid(alpha=.3)
axs[0].set_ylabel("damage D (cells)"); axs[1].set_ylabel("damage radius R"); axs[0].legend(fontsize=8); axs[1].legend(fontsize=8)
fig.tight_layout(); fig.savefig(f"{O}/damage_curves_a{A}.png", dpi=120); plt.close(fig)
print("wrote", O)
