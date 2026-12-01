"""Analyze rules_results.jsonl: per-rule order measures vs grid size.

Size checks, per rule:
  * final density and R = CID/CID(site-shuffled): change from L = 512 to 1024
    (flag if > 3% relative, or > 0.01 absolute for R)
  * order length l_half (tile size recovering half the CID gap): flag if it
    exceeds L/16 at the largest L, i.e. the order is not small compared with
    the board
  * R(t) at fixed times compared across L (for rules that never settle)
"""
from __future__ import annotations

import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
from rules import RHO0, RULES, make_step  # noqa: E402

runs = [json.loads(l) for l in open("rules_results.jsonl")]
Ls = sorted({r["L"] for r in runs})
names = [n for n in RULES if any(r["rule"] == n for r in runs)]


def l_half(r):
    if "tile_cid" not in r:
        return np.nan
    b = np.array(r["tile_b"], float)
    c = np.array(r["tile_cid"])
    gap = c - r["cid"]
    if gap[0] < 0.01:
        return np.nan
    g = gap / gap[0]
    j = np.where(g < 0.5)[0]
    if not len(j):
        return np.inf  # not recovered by L/8: order at least ~ board scale
    j = j[0]
    if j == 0:
        return 1.0
    x0, x1 = np.log(b[j - 1]), np.log(b[j])
    return float(np.exp(x0 + (0.5 - g[j - 1]) * (x1 - x0) / (g[j] - g[j - 1])))


def stats(vals):
    v = np.array([x for x in vals if x is not None and np.isfinite(x)], float)
    if not len(v):
        return np.nan, np.nan
    return v.mean(), (v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan)


table = {}
for n in names:
    table[n] = {}
    for L in Ls:
        rr = [r for r in runs if r["rule"] == n and r["L"] == L]
        if not rr:
            continue
        row = {"n": len(rr), "settled": np.mean([r["settled"] for r in rr]),
               "t_end": np.mean([r["t_end"] for r in rr])}
        row["density"] = stats([r["density"] for r in rr])
        row["R"] = stats([r["cid"] / r["tile_cid"][0] for r in rr if "cid" in r])
        lh = [l_half(r) for r in rr]
        row["l_half"] = (np.inf, np.nan) if any(np.isinf(lh)) else stats(lh)
        dec = [r for r in rr if "cid_obj" in r]
        if dec:
            site = np.array([r["tile_cid"][0] for r in dec])
            obj = np.array([np.mean(r["cid_obj"]) for r in dec])
            con = np.array([np.mean(r["cid_const"]) for r in dec])
            ash = np.array([r["cid"] for r in dec])
            row["composition"] = stats(site - obj)
            row["arrangement"] = stats(obj - ash)
            row["beyond_constellations"] = stats(con - ash)
            row["n_decomp"] = len(dec)
        table[n][L] = row

# ---- size verdicts
verdict = {}
for n in names:
    t = table[n]
    v = []
    if 512 in t and 1024 in t:
        d5, d10 = t[512]["density"][0], t[1024]["density"][0]
        if d5 > 0 and abs(d10 - d5) / d5 > 0.03:
            v.append(f"density changes {d5:.4f}→{d10:.4f} (512→1024)")
        R5, R10 = t[512]["R"][0], t[1024]["R"][0]
        if np.isfinite(R5) and abs(R10 - R5) > 0.01:
            v.append(f"R changes {R5:.3f}→{R10:.3f} (512→1024)")
        lh = t[1024]["l_half"][0]
        if np.isinf(lh) or (np.isfinite(lh) and lh > 1024 / 16):
            v.append(f"order length ℓ = {lh:.0f} not ≪ L at 1024")
        if t[1024]["settled"] < 1:
            v.append("not settled by t = 30000 at 1024 (end state is time-limited)")
    verdict[n] = v or ["converged: 512 and 1024 agree, ℓ ≪ L"]

for n in names:
    print(f"\n== {n} ({RULES[n]})")
    for L, row in table[n].items():
        s = (f"  L={L:4d} n={row['n']} settled={row['settled']:.2f} t_end={row['t_end']:7.0f} "
             f"dens={row['density'][0]:.4f} R={row['R'][0]:.3f}±{row['R'][1]:.3f} "
             f"ℓ={row['l_half'][0]:.1f}")
        if "composition" in row:
            s += (f" | comp={row['composition'][0]:.4f} arr={row['arrangement'][0]:.4f}"
                  f"±{row['arrangement'][1]:.4f} beyond={row['beyond_constellations'][0]:.4f}"
                  f"±{row['beyond_constellations'][1]:.4f}")
        print(s)
    for line in verdict[n]:
        print("  →", line)

# ---- R(t) at fixed times, compared across L
series_check = {}
for n in names:
    series_check[n] = {}
    for L in Ls:
        rr = [r for r in runs if r["rule"] == n and r["L"] == L]
        if not rr:
            continue
        ts = rr[0]["series"]["t"]
        R = np.array([[c / cs if cs > 0 else np.nan for c, cs in zip(r["series"]["cid"], r["series"]["cid_site"])]
                      for r in rr])
        series_check[n][L] = (ts, np.nanmean(R, 0))

SHORT = {"Life": "settles; ratio drifts slowly with L (estimator)",
         "HighLife": "settles ≤ 512; ratio drifts slowly with L (estimator)",
         "2x2": "debris with long-period oscillators", "Morley": "settles; size-independent",
         "Maze": "settles in ~600 gens; size-independent",
         "Day & Night": "coarsens: L ≥ 256 agree until t ≈ 10³–3·10³",
         "Anneal": "coarsens: L ≥ 256 agree until t ≈ 10³–3·10³",
         "Seeds": "chaotic; no order at any size"}
COARSEN = ["Day & Night", "Anneal"]

# ---------------------------------------------------------------- figure 1
colors = {L: plt.get_cmap("viridis")(i / max(len(Ls) - 1, 1)) for i, L in enumerate(Ls)}
fig, ax = plt.subplots(2, 4, figsize=(20, 9), sharey=True)
for a, n in zip(ax.ravel(), names):
    for L, (ts, R) in series_check[n].items():
        a.semilogx(np.maximum(ts, 0.7), R, "o-", ms=3, color=colors[L], label=f"L = {L}")
    a.set_title(f"{n}  ({RULES[n]})\n{SHORT.get(n, '')}", fontsize=10)
    a.axhline(1, color="k", lw=0.5)
    a.set_xlabel("generation")
ax[0, 0].set_ylabel("CID / CID(site-shuffled)")
ax[1, 0].set_ylabel("CID / CID(site-shuffled)")
ax[0, 0].legend(fontsize=8)
fig.suptitle("Order beyond density vs time, per rule and grid size (curves end when the board settles)",
             fontsize=13)
fig.tight_layout()
fig.savefig("fig_rules_timeseries.png", dpi=120)

# ---------------------------------------------------------------- figure 2
sub = json.load(open("subsample_check.json"))
fig, ax = plt.subplots(1, 4, figsize=(22, 5.2))
mk = dict(zip(names, "os^vDP*X"))
stat = [n for n in names if n not in COARSEN]
for n in stat:
    Lx = [L for L in Ls if L in table[n]]
    for a, key in zip(ax[:2], ["density", "R"]):
        y = np.array([table[n][L][key][0] for L in Lx], float)
        e = np.array([table[n][L][key][1] for L in Lx], float)
        a.errorbar(Lx, y, yerr=np.nan_to_num(e), marker=mk[n], capsize=2, label=n)
for n, c in [("Life", "C0"), ("Maze", "C4")]:
    bsz = sorted(int(b) for b in sub[n] if b.isdigit())
    ax[1].errorbar(bsz, [sub[n][str(b)]["R_mean"] for b in bsz],
                   yerr=[sub[n][str(b)]["R_se"] or 0 for b in bsz], fmt="k--", lw=1, ms=0, capsize=2,
                   label="sub-blocks of one 1024² board" if n == "Life" else None)
ax[0].set(xscale="log", yscale="log", xlabel="grid size L", ylabel="final density",
          title="Final density: flat in L")
ax[1].set(xscale="log", xlabel="grid size L (or sub-block size)", ylabel="CID / CID(site-shuffled)",
          title="Order beyond density: slow drift with L…\n…reproduced by sub-blocks of one board → estimator effect")
for a in ax[:2]:
    a.set_xticks(Ls, [str(L) for L in Ls]); a.minorticks_off()
ax[0].legend(fontsize=8); ax[1].legend(fontsize=7)

a = ax[2]
coarse_fit = {}
for n, c in zip(COARSEN, ["C5", "C6"]):
    for L, ls_ in [(512, ":"), (1024, "-")]:
        if L not in series_check[n]:
            continue
        ts, R = series_check[n][L]
        ts = np.array(ts, float)
        a.loglog(ts, R, ls_, marker="o", ms=3, color=c, label=f"{n}, L = {L}")
    ts, R = series_check[n][1024]
    ts = np.array(ts, float)
    m = (ts >= 95) & (ts <= 3100)
    sl, ic = np.polyfit(np.log(ts[m]), np.log(R[m]), 1)
    coarse_fit[n] = -sl
    a.loglog(ts[m], np.exp(ic) * ts[m] ** sl, "k-", lw=0.8)
    a.text(ts[m][-1] * 1.2, np.exp(ic) * ts[m][-1] ** sl, f"t^−{-sl:.2f}", fontsize=9)
a.axvspan(3100, 3e4, color="0.9", zorder=0)
a.text(3300, 0.6, "L = 512 starts\nto feel the board", fontsize=8)
a.set(xlabel="generation", ylabel="CID / CID(site-shuffled)",
      title="Coarsening rules: compare at fixed times\n(fit window 100–3000: coarsening under way, L = 512 and 1024 agree)")
a.legend(fontsize=7)
summary_coarse = coarse_fit

a = ax[3]
sparse = [n for n in ["Life", "HighLife", "Morley", "2x2"]
          if any("composition" in table[n].get(L, {}) for L in Ls)]
w = 0.8 / max(len(sparse), 1)
for i, n in enumerate(sparse):
    Lb = max(L for L in Ls if "composition" in table[n].get(L, {}))
    row = table[n][Lb]
    vals = [row["composition"][0], row["arrangement"][0], row["beyond_constellations"][0]]
    errs = [row["composition"][1], row["arrangement"][1], row["beyond_constellations"][1]]
    a.bar(np.arange(3) + (i - (len(sparse) - 1) / 2) * w, vals, w, yerr=np.nan_to_num(errs),
          capsize=2, label=f"{n} (L = {Lb}, {row['n_decomp']} board{'s' if row['n_decomp'] > 1 else ''})")
a.set_xticks(range(3), ["which objects", "where they sit", "beyond\nconstellations"])
a.axhline(0, color="k", lw=0.6)
a.set(ylabel="CID reduction vs site-shuffled", title="Settled-debris rules: where the order lives\n(largest L with settled debris)")
a.legend(fontsize=8)
fig.tight_layout()
fig.savefig("fig_rules_size.png", dpi=120)

# ---------------------------------------------------------------- snapshots
fig, ax = plt.subplots(2, 4, figsize=(16, 8.6))
for a, n in zip(ax.ravel(), names):
    step = make_step(RULES[n])
    rng = np.random.default_rng(7)
    s = rng.random((256, 256)) < RHO0.get(n, 0.35)
    for t in range(3000):
        s = step(s)
    a.imshow(s[:128, :128], cmap="Greys", interpolation="nearest")
    a.set_title(f"{n} ({RULES[n]}), t = 3000", fontsize=10)
    a.set_xticks([]); a.set_yticks([])
fig.suptitle("Each rule after 3000 generations (128 × 128 corner of a 256 × 256 board)", fontsize=12)
fig.tight_layout(h_pad=2.5)
fig.savefig("fig_rules_snapshots.png", dpi=110)


def clean(x):
    if isinstance(x, dict):
        return {str(k): clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return None if not np.isfinite(x) else float(x)
    return x


json.dump(clean({"table": table, "verdict": verdict, "coarsening_exponent": summary_coarse,
                 "subsample_check": sub}), open("rules_summary.json", "w"), indent=1)
print("coarsening exponents:", summary_coarse)
print("\nsaved fig_rules_timeseries.png, fig_rules_size.png, fig_rules_snapshots.png, rules_summary.json")
