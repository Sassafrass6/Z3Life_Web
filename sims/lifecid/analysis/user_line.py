"""Results along the line through the user's three points (configs/rps2_user_line.sh).

  python analysis/user_line.py            -> viz/user_line.json

Sweeps (runs/user_line/a0.91.jsonl, a0.85.jsonl, tilted.jsonl): per point s along the line and per L, means
over seeds of the final state: fraction of runs active at tau_max, chi (absorbed = 0), density, species
shares, isolated blocks per 1000 cells (total, pure, stable / unstable mixed), event rates per update
(competition = B->A per B cell, births per empty cell, Life deaths per live cell) and code lengths.
Movies (D:/TriLife/runs/movies/user_line/*.json): block mean survival and creation rate from
movie_analysis.py (run here if its result file is missing).
s is the coordinate along the fitted line (runs/user_line.json); the user's points sit at s = -0.199,
-0.045 and +0.244.
"""
import json
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LINE = json.load(open("runs/user_line.json"))
c, d = np.array(LINE["c"]), np.array(LINE["d"])


def s_of(w):
    return float((np.array(w) - c) @ d / (d @ d))


def late(r, key, frac=0.5):
    e = np.array(r["tau_edges"])
    tb = np.sqrt(e[1:] * e[:-1])
    v = np.array([np.nan if x is None else x for x in r[key]], float)[tb >= frac * r["tau_max"]]
    return float(np.nanmean(v)) if np.isfinite(v).any() else np.nan


def per_point(g):
    out = {"surv": np.mean([r["absorbed_step"] is None for r in g]),
           "chi": np.mean([late(r, "chi") for r in g]), "rho": np.mean([late(r, "rho") for r in g])}
    rho = out["rho"]
    for sp in "ABC":
        out["s" + sp] = np.mean([late(r, "rho_" + sp) for r in g]) / rho if rho > 0 else np.nan
    b = np.array([r["late_blocks"]["per_1000"] for r in g if "late_blocks" in r])
    if len(b):
        for q, k in enumerate(("B_total", "B_pureA", "B_pureB", "B_pureC", "B_mixS", "B_mixU")):
            out[k] = float(b[:, q].mean())
        out["B_comp"] = np.mean([r["late_blocks"]["comp_per_1000"] for r in g], axis=0).round(4).tolist()
    rates = []
    for r in g:
        e = r.get("late_events") or {}
        if not e.get("pairs"):
            continue
        a = r["alpha_eff"]
        live = e["pop_A"] + e["pop_B"] + e["pop_C"]
        rates.append({"comp": e["conv_BA"] / (e["pop_B"] * a) if e["pop_B"] else np.nan,
                      "birth": (e["birth_A"] + e["birth_B"] + e["birth_C"]) / (e["pop_empty"] * a) if e["pop_empty"] else np.nan,
                      "death": (e["death_A"] + e["death_B"] + e["death_C"]) / (live * a) if live else np.nan})
    for k in ("comp", "birth", "death"):
        v = [q[k] for q in rates if np.isfinite(q[k])]
        out[k] = float(np.mean(v)) if v else np.nan
    for e in ("lz77", "ctx4"):
        v = [r["late_est"][e]["mean"] for r in g if e in r.get("late_est", {})]
        out["K_" + e] = float(np.mean(v)) if v else np.nan
    return out


def main():
    res = {"line": LINE, "settings": {}, "movies": []}
    for name, f in (("0.91", "runs/user_line/a0.91.jsonl"), ("0.85", "runs/user_line/a0.85.jsonl"), ("tilted", "runs/user_line/tilted.jsonl")):
        if not Path(f).exists():
            print("missing", f)
            continue
        G = defaultdict(list)
        for line in open(f):
            r = json.loads(line)
            G[(round(s_of(r["w"]), 4), r["L"])].append(r)
        S = {}
        for L in sorted({k[1] for k in G}):
            ss = sorted({k[0] for k in G if k[1] == L})
            rows = [per_point(G[(s, L)]) for s in ss]
            S[str(L)] = {"s": ss, **{k: [None if (v := row.get(k)) is None or (isinstance(v, float) and not np.isfinite(v)) else v for row in rows]
                                     for k in rows[0] if k != "B_comp"},
                         "B_comp": [row.get("B_comp") for row in rows],
                         "alpha": [G[(s, L)][0]["alpha"] for s in ss], "w": [G[(s, L)][0]["w"] for s in ss]}
        res["settings"][name] = S
        d512 = S.get("512") or next(iter(S.values()))
        print(f"\n{name}, L = 512:   s     surv  chi     blocks  stab.mix  comp    births  deaths")
        for i, s in enumerate(d512["s"]):
            if i % 3:
                continue
            g = lambda k, n=3: "  -  " if d512[k][i] is None else f"{d512[k][i]:.{n}f}"
            print(f"   {s:+.3f}  {g('surv', 2)}  {g('chi', 4)}  {g('B_total', 2)}   {g('B_mixS', 2)}    {g('comp', 4)}  {g('birth', 3)}  {g('death', 3)}")
    mdir = Path("D:/TriLife/runs/movies/user_line")
    for meta in sorted(mdir.glob("*.json")) if mdir.exists() else []:
        if meta.name.endswith(".result.json"):
            continue
        out = meta.with_name(meta.stem + ".result.json")
        if not out.exists():
            subprocess.run([sys.executable, str(HERE / "movie_analysis.py"), str(meta), "--max-lag", "200", "--out", str(out)], check=True)
        r = json.load(open(out))
        h = r["meta"]
        if r["frames"] < 100:  # froze before the movie had enough frames
            print(f"  skipping {meta.stem}: only {r['frames']} frames (absorbed at step {h.get('absorbed_step')})")
            continue
        res["movies"].append({"s": s_of(h["w"]), "w": h["w"], "alpha": h["alpha"], "chi": r["chi_mean"], "blocks": r["blocks_per_1000"],
                              "mean_survival": r["block_mean_survival"], "creation": r["block_creation_per_1000_per_update"],
                              "km": r["km"], "absorbed_step": h.get("absorbed_step"), "frames": r["frames"]})
    res["movies"].sort(key=lambda m: m["s"])
    if res["movies"]:
        print("\nmovies (alpha 0.91, L 256):  s      chi     blocks/1000  mean survival (upd/cell)  creation /1000/upd")
        for m in res["movies"]:
            print(f"   {m['s']:+.3f}   {m['chi']:.4f}   {m['blocks']:.2f}        {m['mean_survival']:.1f}                 {m['creation']:.4f}"
                  + (f"   (froze at step {m['absorbed_step']})" if m["absorbed_step"] else ""))

    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [clean(v) for v in o]
        if isinstance(o, (float, np.floating)):
            return None if not np.isfinite(o) else round(float(o), 6)
        if isinstance(o, np.integer):
            return int(o)
        return o
    Path("viz/user_line.json").write_text(json.dumps(clean(res), separators=(",", ":")))
    print("\n-> viz/user_line.json")


if __name__ == "__main__":
    main()
