"""Finite-size analysis of the five boundary cuts (configs/v51_cuts.sh).
  python analysis/v51_cuts.py  -> runs/v51/cuts/summary.json, runs/v51/figs/cuts_*.png

Per run: final family densities (A+G, B+P, C+O), product density, how it stopped (settled / frozen /
monoculture / cap) and when. Order parameter m per run, by cut type:
  crystal|crystal (SS*): m = projection of the run's family composition onto the segment between the mean
     compositions at the two ends of the cut (0 = first end, 1 = second end), clipped to [0, 1];
  gas|crystal (LS*):     m = 1 if the run ends as a crystal (product density > 0.1), else 0;
  gas|gas (LL*):         m = 1 if the A family wins (dominant family A), else 0.
For each L: <m>(s) with standard errors, a logistic fit <m> = m0 + (m1 - m0) / (1 + exp(-(s - s0)/w)) giving the
position s0 and width w, the fraction of mixed runs (0.2 < m < 0.8, SS only), and median stop times.
"""
import json
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.optimize import curve_fit
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = Path("runs/v51/cuts")
meta = json.load(open(D / "cuts.json"))
SIZES = [128, 256, 512, 1024]


def load(cut, L):
    f = D / f"{cut}_L{L}.jsonl"
    if not f.exists():
        return None
    pts = [tuple(float(x) for x in l.split(",")) for l in open(D / f"{cut}.txt")]
    key = {tuple(round(x, 6) for x in p): k for k, p in enumerate(pts)}
    runs = defaultdict(list)
    for line in open(f):
        r = json.loads(line)
        k = key[tuple(round(x, 6) for x in r["w"])]
        x = np.array(r["final_rho"])
        fam = np.array([x[0] + x[5], x[1] + x[4], x[2] + x[3]])
        how = "settled" if r["settled_step"] is not None else "frozen" if r["absorbed_step"] is not None else "mono" if r.get("mono_step") is not None else "cap"
        t = r["settled_step"] or r["absorbed_step"] or r.get("mono_step")
        runs[k].append({"fam": fam, "prod": x[3:].sum(), "live": x.sum(), "how": how, "t": t})
    return runs


def logistic(s, m0, m1, s0, w):
    return m0 + (m1 - m0) / (1 + np.exp(-(s - s0) / w))


out = {}
for cut, m in meta.items():
    s = np.array(m["s"])
    kind = cut[:2]
    data = {L: load(cut, L) for L in SIZES}
    data = {L: v for L, v in data.items() if v}
    if not data:
        continue
    if kind == "SS":  # reference compositions at the two ends, pooled over sizes
        f0 = np.mean([r["fam"] / max(r["fam"].sum(), 1e-9) for v in data.values() for r in v[0]], 0)
        f1 = np.mean([r["fam"] / max(r["fam"].sum(), 1e-9) for v in data.values() for r in v[len(s) - 1]], 0)
        d = f1 - f0
    res = {"line": m["line"], "s": s.tolist(), "sizes": {}}
    fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
    for L, runs in sorted(data.items()):
        M, E, mixed, tmed, hows = [], [], [], [], []
        for k in range(len(s)):
            rr = runs.get(k, [])
            if kind == "SS":
                mv = [float(np.clip(np.dot(r["fam"] / max(r["fam"].sum(), 1e-9) - f0, d) / np.dot(d, d), 0, 1)) for r in rr]
                mixed.append(float(np.mean([0.2 < v < 0.8 for v in mv])) if mv else None)
            elif kind == "LS":
                mv = [float(r["prod"] > 0.1) for r in rr]
            else:
                mv = [float(r["fam"].argmax() == 0) for r in rr]
            M.append(float(np.mean(mv)) if mv else np.nan)
            E.append(float(np.std(mv) / np.sqrt(len(mv))) if len(mv) > 1 else np.nan)
            ts = [r["t"] for r in rr if r["t"] is not None]
            tmed.append(float(np.median(ts)) if ts else None)
            hows.append({h: sum(r["how"] == h for r in rr) for h in ("settled", "frozen", "mono", "cap")})
        M, E = np.array(M), np.array(E)
        fit = None
        try:
            ok = np.isfinite(M)
            p, cov = curve_fit(logistic, s[ok], M[ok], p0=[M[ok][0], M[ok][-1], 0.0, 0.003],
                               sigma=np.maximum(E[ok], 0.02), absolute_sigma=True, maxfev=20000)
            fit = {"m0": p[0], "m1": p[1], "s0": p[2], "s0_err": float(np.sqrt(cov[2, 2])), "width": abs(p[3]), "width_err": float(np.sqrt(cov[3, 3]))}
        except Exception as e:
            fit = {"error": str(e)}
        # sharp step: largest jump between neighbouring points, and the tie point (s = 0, on the vote line)
        dM = np.abs(np.diff(M)); kj = int(np.nanargmax(dM))
        step = {"between": [float(s[kj]), float(s[kj + 1])], "jump": float(dM[kj]),
                "second_jump": float(np.sort(dM[np.isfinite(dM)])[-2]) if np.isfinite(dM).sum() > 1 else None}
        k0 = int(np.argmin(np.abs(s)))
        tie = {"m": float(M[k0]), "m_err": float(E[k0]), "mixed": mixed[k0] if mixed else None}
        res["sizes"][L] = {"step": step, "tie": tie, "m": M.tolist(), "m_err": E.tolist(), "mixed": mixed, "t_median": tmed, "stops": hows, "fit": fit,
                           "n_per_point": int(np.median([len(runs.get(k, [])) for k in range(len(s))]))}
        axs[0].errorbar(s, M, E, fmt="o-", ms=3, label=f"L={L}")
        axs[1].semilogy(s, [t if t else np.nan for t in tmed], "o-", ms=3, label=f"L={L}")
    axs[0].axvline(0, color="r", lw=0.6, ls="--"); axs[1].axvline(0, color="r", lw=0.6, ls="--")
    axs[0].set_xlabel(f"distance across {m['line']}"); axs[0].set_ylabel("order parameter <m>"); axs[0].legend(fontsize=7)
    axs[1].set_xlabel(f"distance across {m['line']}"); axs[1].set_ylabel("median stop step")
    fig.suptitle(cut); fig.tight_layout()
    Path("runs/v51/figs").mkdir(parents=True, exist_ok=True)
    fig.savefig(f"runs/v51/figs/cuts_{cut}.png", dpi=90); plt.close(fig)
    out[cut] = res
    print(f"\n{cut} across {m['line']}:")
    for L, v in sorted(res["sizes"].items()):
        f = v["fit"]
        fs = f"s0 {f['s0']:+.4f}±{f['s0_err']:.4f}  width {f['width']:.4f}±{f['width_err']:.4f}" if "s0" in f else f.get("error")
        stops = {h: sum(x[h] for x in v["stops"]) for h in ("settled", "frozen", "mono", "cap")}
        mx = f"  max mixed {max(x for x in v['mixed'] if x is not None):.2f}" if v["mixed"] and any(x is not None for x in v["mixed"]) else ""
        st = v["step"]; ti = v["tie"]
        print(f"  L={L:5d} n/pt {v['n_per_point']:3d}  step {st['jump']:.2f} between s={st['between'][0]:+.4f},{st['between'][1]:+.4f} (next {st['second_jump']:.2f}); "
              f"on the line m={ti['m']:.2f}±{ti['m_err']:.2f}" + (f" mixed {ti['mixed']:.2f}" if ti['mixed'] is not None else "") + f"; fit {fs}; stops {stops}{mx}")
json.dump(out, open(D / "summary.json", "w"), indent=1, default=float)
