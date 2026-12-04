"""Outcome-share figures for the boundary cuts (runs/v51/cuts/<cut>_L<L>.jsonl) -> viz/v51cuts/.
Each run is classified by its final state: gas X (product density < 0.1; X = dominant family) or
crystal F (families holding > 15% of live cells, e.g. "crystal B" or "crystal AB").
One figure per cut: stacked outcome shares against distance across the vote line, one panel per L,
plus median stop time. Also writes viz/v51cuts/cuts_data.json with the shares.
  python analysis/v51_cuts_figs.py
"""
import json
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 9, "font.family": "sans-serif"})
D = Path("runs/v51/cuts"); OUT = Path("viz/v51cuts"); OUT.mkdir(parents=True, exist_ok=True)
meta = json.load(open(D / "cuts.json"))
SIZES = [128, 256, 512, 1024]
FAM = "ABC"
# app colours (main.js): A yellow, B blue, C red; mixed crystals get blends; gases hatched
CA = {"A": "#e6b400", "B": "#2f6fdb", "C": "#d93a3a"}
def colour(cat):
    kind, fams = cat.split(" ")
    cols = np.array([matplotlib.colors.to_rgb(CA[f]) for f in fams]).mean(0)
    return cols


def classify(r):
    x = np.array(r["final_rho"])
    fam = np.array([x[0] + x[5], x[1] + x[4], x[2] + x[3]])
    if x[3:].sum() < 0.1:
        return "gas " + FAM[fam.argmax()]
    share = fam / max(fam.sum(), 1e-9)
    return "crystal " + "".join(FAM[i] for i in range(3) if share[i] > 0.15)


data = {}
for cut, m in meta.items():
    s = np.array(m["s"]) * 1000
    pts = [tuple(round(float(x), 6) for x in l.split(",")) for l in open(D / f"{cut}.txt")]
    idx = {p: k for k, p in enumerate(pts)}
    per = {}
    for L in SIZES:
        f = D / f"{cut}_L{L}.jsonl"
        if not f.exists():
            continue
        C = defaultdict(Counter); T = defaultdict(list)
        for line in open(f):
            r = json.loads(line)
            k = idx[tuple(round(x, 6) for x in r["w"])]
            C[k][classify(r)] += 1
            t = r["settled_step"] or r["absorbed_step"] or r.get("mono_step")
            if t:
                T[k].append(t)
        per[L] = (C, T)
    if not per:
        continue
    cats = sorted({c for C, _ in per.values() for k in C for c in C[k]}, key=lambda c: (c.startswith("gas"), c))
    fig, axs = plt.subplots(2, len(per), figsize=(3.1 * len(per), 4.6), sharex=True, squeeze=False,
                            gridspec_kw={"height_ratios": [2.2, 1]})
    dd = {"line": m["line"], "s": (s / 1000).tolist(), "categories": cats, "sizes": {}}
    for col, (L, (C, T)) in enumerate(sorted(per.items())):
        n = np.array([sum(C[k].values()) for k in range(len(s))], float)
        shares = {c: np.array([C[k][c] for k in range(len(s))]) / np.maximum(n, 1) for c in cats}
        a = axs[0, col]
        bottom = np.zeros(len(s))
        for c in cats:
            a.fill_between(s, bottom, bottom + shares[c], step="mid", color=colour(c), alpha=0.9 if c.startswith("crystal") else 0.45,
                           hatch=None if c.startswith("crystal") else "////", edgecolor="white", lw=0, label=c)
            bottom += shares[c]
        a.axvline(0, color="k", lw=0.8, ls="--")
        a.set_ylim(0, 1); a.set_xlim(s[0], s[-1])
        a.set_title(f"L = {L}  ({int(np.median(n))} seeds/point)")
        if col == 0:
            a.set_ylabel("share of runs")
        tm = [np.median(T[k]) if T[k] else np.nan for k in range(len(s))]
        b = axs[1, col]
        b.semilogy(s, tm, "k.-", ms=3); b.axvline(0, color="k", lw=0.8, ls="--")
        b.set_xlabel(f"distance across {m['line']} (×10⁻³)")
        if col == 0:
            b.set_ylabel("median stop step")
        dd["sizes"][L] = {c: shares[c].tolist() for c in cats} | {"_t_median": [None if not np.isfinite(t) else float(t) for t in tm], "_n": n.tolist()}
    h, l = axs[0, 0].get_legend_handles_labels()
    seen = {}
    for col in range(len(per)):
        for hh, ll in zip(*axs[0, col].get_legend_handles_labels()):
            seen.setdefault(ll, hh)
    fig.legend(list(seen.values()), list(seen.keys()), loc="upper center", ncol=len(seen), frameon=False, bbox_to_anchor=(0.5, 1.04))
    fig.tight_layout()
    fig.savefig(OUT / f"{cut}.png", dpi=110, bbox_inches="tight"); plt.close(fig)
    data[cut] = dd
    print(cut, "sizes", sorted(per), "categories", cats)
json.dump(data, open(OUT / "cuts_data.json", "w"), indent=1)
