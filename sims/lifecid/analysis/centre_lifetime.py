"""Lifetime of the centre-point gas (v7.4, w = 1/3 each) against board size.
Reads D:/TriLife/runs/crit/centre_life/L{L}_a{A}.jsonl (configs/centre_lifetime*.sh: no one-species stop).
Two events per run: G loss (last G cell gone: last_seen_tau[5]/alpha, None = still there) and death
(absorbed or settled step). Tail time tau from a censored exponential fit after t0:
tau = sum over runs alive at t0 of (min(t_event, T) - t0) / (number of events after t0).
usage: python centre_lifetime.py [run dir] [out dir]"""
import json, sys, glob, re, os
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = sys.argv[1] if len(sys.argv) > 1 else "D:/TriLife/runs/crit/centre_life"
O = sys.argv[2] if len(sys.argv) > 2 else "viz/centre_size"
os.makedirs(O, exist_ok=True)
ALS = ["0.9", "0.99", "0.9999"]
T0 = {"death": 5000, "gloss": 5000}

runs = {}
for f in glob.glob(f"{D}/L*_a*.jsonl"):
    L, a = re.search(r"L(\d+)_a([\d.]+)\.jsonl", f).groups()
    rs = []
    for line in open(f):
        r = json.loads(line)
        al = r["alpha"]; T = r["n_steps"] - 1
        d = r["absorbed_step"] or r["settled_step"]
        g = r["last_seen_tau"][5]
        g = g / al if g is not None else None
        ch = r["act_series"]["changed"]
        tail = np.mean(ch[-50:]) / (int(L) ** 2) if ch else 0
        rs.append(dict(T=T, death=d, gloss=g, endact=float(tail)))
    runs[(int(L), a)] = rs


def fit(rs, key, t0):
    alive = [r for r in rs if r[key] is None or r[key] > t0]
    ev = sum(1 for r in alive if r[key] is not None)
    expo = sum(min(r[key] if r[key] is not None else r["T"], r["T"]) - t0 for r in alive)
    tau = expo / ev if ev else None
    lo = expo / (ev + 1.96 * np.sqrt(ev)) if ev else None  # rough
    lower95 = expo / 3.0 if ev == 0 else None             # zero events: tau > expo/3
    return dict(n_alive_t0=len(alive), events=ev, tau=tau, tau_lo=lo,
                tau_hi=expo / max(ev - 1.96 * np.sqrt(ev), 0.5) if ev else None, tau_lower95=lower95)


S = {}
for (L, a), rs in sorted(runs.items()):
    n = len(rs); T = rs[0]["T"]
    row = dict(L=L, alpha=a, n=n, T=T)
    for key in ("death", "gloss"):
        ts = sorted(r[key] for r in rs if r[key] is not None)
        row[key] = dict(n_event=len(ts), median=float(np.median(ts)) if ts else None,
                        early=sum(t <= T0[key] for t in ts), **fit(rs, key, T0[key]))
    row["alive_end"] = sum(r["death"] is None for r in rs)
    row["alive_end_lowact"] = sum(r["death"] is None and r["endact"] < 0.015 for r in rs)
    S[f"{L}|{a}"] = row

json.dump(S, open(f"{O}/lifetime_summary.json", "w"), indent=1)
Ls = sorted({k[0] for k in runs})
print(f"{'L':>4} {'a':>7} {'n':>4} {'T':>8} | {'dead':>4} {'<5k':>4} {'tauD':>10} [{'lo':>9},{'hi':>9}] | {'Gloss':>5} {'<5k':>4} {'tauG':>10} | alive lowact")
for L in Ls:
    for a in ALS:
        v = S.get(f"{L}|{a}")
        if not v: continue
        d, g = v["death"], v["gloss"]
        f = lambda x: f"{x:10.3g}" if x else f"{'—':>10}"
        print(f"{L:4d} {a:>7} {v['n']:4d} {v['T']:8d} | {d['n_event']:4d} {d['early']:4d} {f(d['tau'])} [{f(d['tau_lo'])[1:]},{f(d['tau_hi'])[1:]}] | "
              f"{g['n_event']:5d} {g['early']:4d} {f(g['tau'])} | {v['alive_end']:4d} {v['alive_end_lowact']:3d}"
              + (f"  (death tau > {d['tau_lower95']:.3g})" if d['tau_lower95'] else ""))

# survival curves
cols = plt.cm.viridis(np.linspace(0, 0.92, len(Ls)))
for key, name in (("death", "survival (not frozen)"), ("gloss", "G still present")):
    fig, axs = plt.subplots(1, 3, figsize=(13, 3.8), sharey=True)
    for ax, a in zip(axs, ALS):
        for c, L in zip(cols, Ls):
            rs = runs.get((L, a))
            if not rs: continue
            n = len(rs); T = rs[0]["T"]
            ts = np.sort([r[key] for r in rs if r[key] is not None])
            x = np.concatenate([[1], ts, [T]]); y = np.concatenate([[1], 1 - np.arange(1, len(ts) + 1) / n, [1 - len(ts) / n]])
            ax.step(x, y, where="post", color=c, lw=1.4, label=f"L {L}")
        ax.set_xscale("log"); ax.set_title(f"α = {a}"); ax.set_xlabel("step"); ax.grid(alpha=.3)
    axs[0].set_ylabel(f"share of runs: {name}"); axs[-1].legend(fontsize=8, loc="lower left")
    fig.tight_layout(); fig.savefig(f"{O}/lifetime_{key}.png", dpi=130); plt.close(fig)

# tau against L
fig, axs = plt.subplots(1, 3, figsize=(15, 4))
for a, mk in zip(ALS, "osD"):
    gs = [(L, S[f"{L}|{a}"]["gloss"]["n_event"] / S[f"{L}|{a}"]["n"]) for L in Ls if f"{L}|{a}" in S]
    axs[2].plot([L for L, _ in gs], [y for _, y in gs], marker=mk, label=f"α {a}")
    for key, ls in (("death", "-"),):
        pts = [(L, S[f"{L}|{a}"][key]) for L in Ls if f"{L}|{a}" in S]
        xs = [L for L, v in pts if v["tau"]]; ys = [v["tau"] for L, v in pts if v["tau"]]
        lb = [(L, v["tau_lower95"]) for L, v in pts if v["tau_lower95"]]
        for ax, xf in zip(axs[:2], (lambda L: L ** 2, lambda L: L)):
            ax.plot([xf(x) for x in xs], ys, ls, marker=mk, label=f"α {a}")
            if lb: ax.plot([xf(L) for L, _ in lb], [b for _, b in lb], mk, mfc="none", color=ax.lines[-1].get_color())
axs[0].set_yscale("log"); axs[0].set_xlabel("L²"); axs[0].set_ylabel("tail time τ (steps)")
axs[1].set_xscale("log"); axs[1].set_yscale("log"); axs[1].set_xlabel("L")
for ax in axs: ax.grid(alpha=.3)
axs[1].legend(fontsize=8)
axs[0].set_title("death tail time against area"); axs[1].set_title("same, log-log")
axs[2].set_xlabel("L"); axs[2].set_ylabel("share of runs that lose G"); axs[2].set_title("G loss (all before ~5,000 steps)"); axs[2].legend(fontsize=8)
fig.tight_layout(); fig.savefig(f"{O}/lifetime_tau.png", dpi=130); plt.close(fig)
print("wrote", O)
