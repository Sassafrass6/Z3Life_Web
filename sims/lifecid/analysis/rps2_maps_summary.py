"""Aggregate dense fixed-alpha RPS2 triangle maps (configs/rps2_maps.sh) for the map page.

  python analysis/rps2_maps_summary.py runs/maps/a0.91.jsonl runs/maps/a0.85.jsonl [--late 0.5]

Per (alpha, L, grid point), means over seeds of the final-state values (tau >= late * tau_max):
chi (absorbed runs count as 0), density, fraction of runs active at tau_max, species shares, and the
late-window averages of each estimator (late_est: LZ77, ctx4, ctx12; frozen frames included).
Also the seed standard deviation of chi and of each estimator. Writes viz/rps2_maps.json.
"""
import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np


def late(r, key, frac):
    e = np.array(r["tau_edges"])
    tb = np.sqrt(e[1:] * e[:-1])
    v = np.array([np.nan if x is None else x for x in r[key]], float)[tb >= frac * r["tau_max"]]
    return float(np.nanmean(v)) if np.isfinite(v).any() else np.nan


def main():
    p = argparse.ArgumentParser()
    p.add_argument("files", nargs="+")
    p.add_argument("--late", type=float, default=0.5)
    p.add_argument("--out", default="viz/rps2_maps.json")
    p.add_argument("--blocks", nargs="*", default=[], help="block-count runs (same keys) to merge in")
    a = p.parse_args()
    G = defaultdict(list)
    n = None
    meta = None
    for f in a.files:
        if not Path(f).exists():
            print("missing", f)
            continue
        for line in open(f):
            r = json.loads(line)
            if r.get("protocol") != "sweep":
                continue
            meta = meta or r
            # fixed-alpha maps are keyed by alpha; tilted-plane maps by the plane's corner values
            setting = r["alpha"] if r.get("alpha_plane") is None else "plane " + "/".join(f"{x:g}" for x in r["alpha_plane"])
            G[(setting, r["L"], tuple(round(x, 6) for x in r["w"]))].append(r)
    GB = defaultdict(list)
    for f in a.blocks:
        if not Path(f).exists():
            print("missing", f)
            continue
        for line in open(f):
            r = json.loads(line)
            if r.get("protocol") != "sweep" or "late_blocks" not in r:
                continue
            setting = r["alpha"] if r.get("alpha_plane") is None else "plane " + "/".join(f"{x:g}" for x in r["alpha_plane"])
            GB[(setting, r["L"], tuple(round(x, 6) for x in r["w"]))].append(r)
    blabels = ["B_total", "B_pureA", "B_pureB", "B_pureC", "B_mixS", "B_mixU"]
    pts = sorted({k[2] for k in G}, key=lambda w: (-w[0], -w[1]))
    n = round(1 / min(x for w in pts for x in w if x > 0))
    ij = [[round(w[0] * n), round(w[1] * n)] for w in pts]
    ests = sorted({e for v in G.values() for r in v for e in r.get("late_est", {})})
    layers = {}
    for (al, L) in sorted({(k[0], k[1]) for k in G}, key=lambda x: (str(x[0]), x[1])):
        f = defaultdict(list)
        for w in pts:
            g = G.get((al, L, w), [])
            if not g:
                for k in ("chi", "rho", "surv", "sA", "sB", "sC", "chi_sd", *("K_" + e for e in ests), *("K_" + e + "_sd" for e in ests)):
                    f[k].append(None)
                continue
            chis = [late(r, "chi", a.late) for r in g]
            rho = float(np.mean([late(r, "rho", a.late) for r in g]))
            f["chi"].append(float(np.mean(chis)))
            f["chi_sd"].append(float(np.std(chis)))
            f["rho"].append(rho)
            f["surv"].append(float(np.mean([r["absorbed_step"] is None for r in g])))
            for s in "ABC":
                f["s" + s].append(float(np.mean([late(r, "rho_" + s, a.late) for r in g])) / rho if rho > 0 else None)
            for e in ests:
                v = [r["late_est"][e]["mean"] for r in g if e in r.get("late_est", {})]
                f["K_" + e].append(float(np.mean(v)) if v else None)
                f["K_" + e + "_sd"].append(float(np.std(v)) if v else None)
        if GB:
            for w in pts:
                gb = GB.get((al, L, w), [])
                v = np.array([r["late_blocks"]["per_1000"] for r in gb]) if gb else None
                for q, nm in enumerate(blabels):
                    f[nm].append(float(v[:, q].mean()) if v is not None else None)
                f["B_mixfrac"].append(float(v[:, 4].sum() / v[:, 0].sum()) if v is not None and v[:, 0].sum() > 0 else None)
                f["B_comp"].append([round(float(x), 4) for x in np.mean([r["late_blocks"]["comp_per_1000"] for r in gb], axis=0)] if gb else None)
            # reproducibility: the block runs replay the same trajectories, so their chi must match exactly
            same = [abs(np.mean([late(r, "chi", a.late) for r in GB[(al, L, w)]]) - np.mean([late(r, "chi", a.late) for r in G[(al, L, w)]])) < 1e-12
                    for w in pts if GB.get((al, L, w)) and G.get((al, L, w))]
            print(f"   block runs reproduce chi at {sum(same)}/{len(same)} points")
        if isinstance(al, str):
            f["alpha_pt"] = [G[(al, L, w)][0]["alpha"] if G.get((al, L, w)) else None for w in pts]
        comp = f.pop("B_comp", None)
        layers[f"{al}|{L}"] = {k: [None if v is None or not np.isfinite(v) else round(v, 5) for v in vals] for k, vals in f.items()}
        if comp is not None:
            layers[f"{al}|{L}"]["B_comp"] = comp
        fz = sum(1 for v in f["surv"] if v == 0)
        print(f"alpha={al} L={L}: {len(pts)} points, all runs frozen at {fz}, estimators {ests}")
    out = {"n": n, "ij": ij, "alphas": sorted({k[0] for k in G}, key=lambda x: (isinstance(x, str), -x if not isinstance(x, str) else 0)), "Ls": sorted({k[1] for k in G}), "estimators": ests,
           "meta": {"seeds": len(next(iter(G.values()))), "tau_max": meta["tau_max"], "init": meta["init"],
                    "late": f"tau >= {a.late} tau_max", "late_frames": len(meta.get("late_steps", []))},
           "layers": layers, "block_comp_labels": ["AAAA", "AAAB", "AAAC", "AABB", "AABC", "AACC", "ABBB", "ABBC", "ABCC", "ACCC", "BBBB", "BBBC", "BBCC", "BCCC", "CCCC"]}
    Path(a.out).write_text(json.dumps(out, separators=(",", ":")))
    print("->", a.out, f"{Path(a.out).stat().st_size // 1024} KB")


if __name__ == "__main__":
    main()
