"""Aggregate the RPS3 (rule v3) high-symmetry-line scans (configs/v3_lines.sh) into alpha x position layers.
Same as rps2_lines_summary.py, plus the fraction of runs in which each species has died out by tau_max
(extinction is permanent in v3: newborns inherit their parents' species).

  python analysis/v3_lines_summary.py [runs/v3/lines] [--late 0.5]   -> viz/v3/v3_lines.json

Each line file holds runs at 41 points along one straight line of the triangle. Position s in [0, 1]
runs from the first to the last waypoint. Per (line, alpha, point): late-time chi (all runs,
absorbed runs count as 0), density, fraction of runs active at tau_max, species shares and
late R = K / K(site shuffle) for LZ77 and ctx4, averaged over seeds. Writes viz/rps2_lines.json.
"""
import argparse
import json
from collections import defaultdict
from pathlib import Path

import numpy as np

LINES = [
    ("med_A", "A-median: A → O → M_BC", [1, 0, 0], [0, 0.5, 0.5]),
    ("med_B", "B-median: B → O → M_CA", [0, 1, 0], [0.5, 0, 0.5]),
    ("med_C", "C-median: C → O → M_AB", [0, 0, 1], [0.5, 0.5, 0]),
    ("edge_AB", "A–B edge (w_C = 0)", [1, 0, 0], [0, 1, 0]),
    ("edge_BC", "B–C edge (w_A = 0)", [0, 1, 0], [0, 0, 1]),
    ("edge_CA", "C–A edge (w_B = 0)", [0, 0, 1], [1, 0, 0]),
]
FIELDS = ("chi", "rho", "surv", "sA", "sB", "sC", "R_lz77", "R_ctx4", "K_lz77", "extA", "extB", "extC")


def late(r, key, frac):
    e = np.array(r["tau_edges"])
    tb = np.sqrt(e[1:] * e[:-1])
    v = np.array([np.nan if x is None else x for x in r[key]], float)[tb >= frac * r["tau_max"]]
    return float(np.nanmean(v)) if np.isfinite(v).any() else np.nan


def main():
    p = argparse.ArgumentParser()
    p.add_argument("dir", nargs="?", default="runs/v3/lines")
    p.add_argument("--late", type=float, default=0.5)
    p.add_argument("--out", default="viz/v3/v3_lines.json")
    a = p.parse_args()
    out = {"meta": {}, "alphas": None, "lines": []}
    for key, label, w0, w1 in LINES:
        f = Path(a.dir) / f"{key}.jsonl"
        if not f.exists():
            print("missing", f)
            continue
        G = defaultdict(list)
        meta = None
        for line in open(f):
            r = json.loads(line)
            if r.get("protocol") != "sweep":
                continue
            meta = meta or r
            G[(round(r["alpha"], 4), tuple(round(x, 6) for x in r["w"]))].append(r)
        alphas = sorted({k[0] for k in G})
        pts = sorted({k[1] for k in G}, key=lambda w: np.linalg.norm(np.array(w) - w0))
        span = np.linalg.norm(np.array(w1) - np.array(w0))
        s = [round(float(np.linalg.norm(np.array(w) - w0) / span), 4) for w in pts]
        fl = {k: [] for k in FIELDS}
        for al in alphas:
            rows = {k: [] for k in FIELDS}
            for w in pts:
                g = G.get((al, w), [])
                if not g:
                    for k in FIELDS:
                        rows[k].append(None)
                    continue
                rho = np.mean([late(r, "rho", a.late) for r in g])
                v = {"chi": np.mean([late(r, "chi", a.late) for r in g]), "rho": rho,
                     "surv": np.mean([r["absorbed_step"] is None for r in g])}
                for sp in "ABC":
                    v["s" + sp] = np.mean([late(r, "rho_" + sp, a.late) for r in g]) / rho if rho > 0 else np.nan
                for sp in "ABC":
                    # extinct at the end: the last bin's density of that species is zero
                    v["ext" + sp] = float(np.mean([(np.array([np.nan if x is None else x for x in r["rho_" + sp]], float)[-1] == 0) for r in g]))
                kk = []
                for r in g:
                    fr = r.get("final") or (r["frames"][-1] if r["frames"] else None)
                    if fr and "lz77" in fr.get("K", {}):
                        kk.append(fr["K"]["lz77"])
                v["K_lz77"] = np.mean(kk) if kk else np.nan
                for est in ("lz77", "ctx4"):
                    rr = []
                    for r in g:
                        fr = r.get("final") or (r["frames"][-1] if r["frames"] else None)
                        if fr and "K_shuf" in fr and est in fr["K_shuf"]:
                            rr.append(fr["K"][est] / fr["K_shuf"][est])
                    v["R_" + est] = np.mean(rr) if rr else np.nan
                for k in FIELDS:
                    x = v[k]
                    rows[k].append(None if not np.isfinite(x) else round(float(x), 4))
            for k in FIELDS:
                fl[k].append(rows[k])
        out["alphas"] = alphas
        out["lines"].append({"key": key, "label": label, "from": w0, "to": w1, "init": meta["init"],
                             "w": [list(w) for w in pts], "s": s, "fields": fl})
        out["meta"] = {"L": meta["L"], "seeds": len({r_["seed"] for v_ in G.values() for r_ in v_}),
                       "tau_max": meta["tau_max"], "late": f"tau >= {a.late} tau_max"}
        frozen = sum(1 for row in fl["surv"] for x in row if x == 0)
        print(f"{key}: {len(pts)} points x {len(alphas)} alphas; all runs frozen in {frozen} (alpha, point) cells")
    Path(a.out).write_text(json.dumps(out, separators=(",", ":")))
    print("->", a.out, f"{Path(a.out).stat().st_size // 1024} KB")


if __name__ == "__main__":
    main()
