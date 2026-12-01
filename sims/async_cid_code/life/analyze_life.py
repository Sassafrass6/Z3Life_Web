"""Figures and numbers for the Game of Life CID study.

Order is measured relative to a density-matched random board:
  total       = CID(site-shuffled) - CID(ash)
  composition = CID(site-shuffled) - CID(object-shuffled)   which objects
  arrangement = CID(object-shuffled) - CID(ash)             where they sit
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
from cid import cid, hilbert_flatten  # noqa: E402
from life import object_shuffle, run_until_settled, site_shuffle  # noqa: E402

scan = json.load(open("life_scan.json"))
pairs = np.load("life_pairs.npz")
ts = np.load("life_timeseries.npz")
summary = {}

# ------------------------------------------------------------- scan numbers
rhos = sorted({r["rho0"] for r in scan})
rows = []
for r0 in rhos:
    runs = [r for r in scan if r["rho0"] == r0]
    full = [r for r in runs if not r.get("empty")]
    row = {"rho0": r0, "n_runs": len(runs), "n_nonempty": len(full),
           "settled_frac": np.mean([r["settled"] for r in runs]),
           "t_end": np.mean([r["t_end"] for r in runs]),
           "density": np.mean([r["density"] for r in runs])}
    if full:
        ash = np.array([r["cid"] for r in full])
        site = np.array([np.mean(r["cid_site"]) for r in full])
        obj = np.array([np.mean(r["cid_obj"]) for r in full])
        obj_sd = np.mean([np.std(r["cid_obj"], ddof=1) for r in full])
        arr = obj - ash
        row.update(cid=ash.mean(), cid_site=site.mean(), cid_obj=obj.mean(),
                   total=(site - ash).mean(), composition=(site - obj).mean(),
                   arrangement=arr.mean(),
                   arrangement_se=float(np.sqrt(arr.var(ddof=1) / len(arr) + obj_sd ** 2 / (4 * len(arr))))
                   if len(arr) > 1 else np.nan,
                   ratio_ash_site=(ash / site).mean(),
                   cells_lost=np.mean([np.mean(r["obj_cells_lost"]) for r in full]),
                   live=np.mean([r["density"] * 512 * 512 for r in full]))
    rows.append(row)
    print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()})
summary["scan"] = rows

# pooled arrangement estimate over the soups that make typical ash
typ = [r for r in scan if not r.get("empty") and 0.12 <= r["rho0"] <= 0.7]
arr = np.array([np.mean(r["cid_obj"]) - r["cid"] for r in typ])
tot = np.array([np.mean(r["cid_site"]) - r["cid"] for r in typ])
summary["pooled_0.12_to_0.7"] = {
    "n": len(arr), "arrangement_mean": arr.mean(), "arrangement_se": arr.std(ddof=1) / np.sqrt(len(arr)),
    "total_mean": tot.mean(), "arrangement_fraction_of_total": arr.mean() / tot.mean()}
print("pooled:", summary["pooled_0.12_to_0.7"])

# census pooled
cen = {}
for r in typ:
    for k, v in r["census"].items():
        cen[k] = cen.get(k, 0) + v
tot_obj = sum(cen.values())
cen = dict(sorted(cen.items(), key=lambda kv: -kv[1]))
summary["census_fraction"] = {k: v / tot_obj for k, v in list(cen.items())[:12]}

# pair distribution of object centres, pooled
bins = pairs["bins"]
real = sum(pairs[k] for k in pairs.files if k.endswith("_real") and 0.12 <= float(k.split("_")[0]) <= 0.7)
null = sum(pairs[k] for k in pairs.files if k.endswith("_null") and 0.12 <= float(k.split("_")[0]) <= 0.7)
ratio = real / np.maximum(null, 1)
ratio_err = ratio * np.sqrt(1 / np.maximum(real, 1) + 1 / np.maximum(null, 1))
mid = 0.5 * (bins[1:] + bins[:-1])
summary["pair_ratio_real_over_null"] = {f"{m:.1f}": [float(a), float(e)] for m, a, e in zip(mid, ratio, ratio_err)}

# ------------------------------------------------------------------ figures
fig, ax = plt.subplots(2, 4, figsize=(21, 9.5))
x = np.array([r["rho0"] for r in rows])
ok = np.array([r["n_nonempty"] > 0 for r in rows])
g = lambda k: np.array([r.get(k, np.nan) for r in rows])  # noqa: E731

a = ax[0, 0]
a.plot(x, g("density"), "ko-")
a.set(xlabel="initial density ρ₀", ylabel="final (ash) density", title="Ash density vs initial density")
a2 = a.twinx()
a2.semilogy(x, g("t_end"), "s--", color="C1", alpha=0.7)
a2.set_ylabel("generations to settle", color="C1")

a = ax[0, 1]
a.plot(x[ok], g("cid_site")[ok], "s-", label="site-shuffled (same density)")
a.plot(x[ok], g("cid_obj")[ok], "^-", label="object-shuffled (same objects)")
a.plot(x[ok], g("cid")[ok], "o-", color="k", label="actual ash")
a.set(xlabel="initial density ρ₀", ylabel="CID", title="CID of the ash and its null models")
a.legend(fontsize=8)

a = ax[0, 2]
a.bar(x[ok] - 0.008, g("composition")[ok], 0.016, label="composition (which objects)")
a.bar(x[ok] + 0.008, g("arrangement")[ok], 0.016, yerr=g("arrangement_se")[ok], capsize=2,
      label="arrangement (where they sit)")
a.axhline(0, color="k", lw=0.7)
a.set(xlabel="initial density ρ₀", ylabel="CID reduction vs site-shuffled",
      title="Where the order lives")
a.legend(fontsize=8)

a = ax[1, 0]
cmap = {0.15: "C0", 0.35: "C1", 0.6: "C2"}
times = ts["times"]
for key in ts.files:
    if key.endswith("_rho"):
        r0, seed = key.split("_")[:2]
        rho = ts[key]
        c = ts[f"{r0}_{seed}_cid"]
        cs = ts[f"{r0}_{seed}_cid_site"]
        t = np.maximum(times[: len(rho)], 0.7)
        lab = f"ρ₀ = {r0}" if seed.endswith("0") else None
        a.loglog(t, c, "-", color=cmap[float(r0)], label=lab)
        a.loglog(t, rho, ":", color=cmap[float(r0)])
        ax[1, 1].semilogx(t, c / cs, "-", color=cmap[float(r0)], label=lab)
a.set(xlabel="generation", ylabel="CID (solid), density (dotted)", title="Evolution from random soups")
a.legend(fontsize=8)
ax[1, 1].set(xlabel="generation", ylabel="CID / CID(site-shuffled)",
             title="Order beyond density during evolution")
ax[1, 1].legend(fontsize=8)

a = ax[1, 2]
good = null >= 30  # skip bins the null almost never populates
a.errorbar(mid[good], ratio[good], yerr=ratio_err[good], fmt="o-", ms=3, capsize=2)
a.axhline(1, color="k", lw=0.7)
for dd in (4.24, 6.0):
    a.axvline(dd, color="C3", ls=":", lw=1)
a.text(4.4, a.get_ylim()[1] * 0.92 if a.get_ylim()[1] < 10 else 3.0,
       "traffic-light\nspacings", color="C3", fontsize=8)
a.set(xlabel="distance between object centres", ylabel="pairs(ash) / pairs(object-shuffled)",
      title="Object pair correlations, ash vs null", xlim=(0, 30))

con = json.load(open("constellations.json"))
merges = sorted(int(m) for m in con[0]["null"])
gaps = np.array([[np.mean(r["null"][str(m)]) - r["ash"] for r in con] for m in merges])
a = ax[1, 3]
a.errorbar(merges, gaps.mean(1) * 1e3, yerr=gaps.std(1, ddof=1) / np.sqrt(gaps.shape[1]) * 1e3,
           fmt="o-", capsize=3)
a.axhline(0, color="k", lw=0.7)
a.set_xticks(merges, [f"{m}\n(≤{2*m} empty\ncells)" if m else "0\n(single\nobjects)" for m in merges])
a.set(xlabel="objects grouped if within …", ylabel="arrangement gap  (CID × 10³)",
      title="Arrangement order vanishes once\nconstellations are kept intact (ρ₀ = 0.35)")
summary["constellations"] = {str(m): [float(gaps[i].mean()), float(gaps[i].std(ddof=1) / np.sqrt(gaps.shape[1]))]
                             for i, m in enumerate(merges)}
summary["traffic_light_blinker_fraction"] = float(np.mean([r["traffic_light_blinker_fraction"] for r in con]))

# census panel
a = ax[0, 3]
names = [k for k in cen if not k.startswith("other")][:9]
a.barh(names[::-1], [cen[k] / tot_obj for k in names[::-1]])
a.set(xlabel="fraction of objects", title="Ash census (ρ₀ = 0.12–0.7, 21 soups)")
fig.suptitle("Game of Life, 512 × 512 torus: is the ash ordered beyond its contents?", fontsize=13)
fig.tight_layout()
fig.savefig("fig_life.png", dpi=130)

# --------------------------------------------------- snapshot: real vs null
rng = np.random.default_rng(42)
s, _, _ = run_until_settled(rng.random((512, 512)) < 0.35, 30000)
b, _ = object_shuffle(s, rng)
fig, ax = plt.subplots(1, 3, figsize=(15, 6.0))
for a, img, ttl in [(ax[0], s, f"actual ash   CID = {cid(hilbert_flatten(s.astype(np.int8))):.3f}"),
                    (ax[1], b, f"object-shuffled   CID = {cid(hilbert_flatten(b.astype(np.int8))):.3f}"),
                    (ax[2], site_shuffle(s, rng), "site-shuffled   CID = "
                     f"{cid(hilbert_flatten(site_shuffle(s, rng).astype(np.int8))):.3f}")]:
    a.imshow(img[:160, :160], cmap="Greys", interpolation="nearest")
    a.set_title(ttl + "\n(160 × 160 corner of 512 × 512)")
    a.set_xticks([]); a.set_yticks([])
fig.tight_layout()
fig.subplots_adjust(top=0.86); fig.savefig("fig_life_snapshots.png", dpi=120)

json.dump(summary, open("life_summary.json", "w"), indent=1, default=float)
print("census:", {k: round(v, 3) for k, v in summary["census_fraction"].items()})
print("pair ratio (r<12):", {k: v for k, v in list(summary["pair_ratio_real_over_null"].items())[:12]})
