"""Effective rates near the B-corner pocket from classified events (lifecid sweep --events).

  python analysis/competition.py [runs/competition/p1_w_path.jsonl runs/competition/p2_alpha_path.jsonl]

Per point (mean over seeds, final-state window), from late_events summed over the late frame pairs:
  competition c   = conversions B->A per B cell per update      = conv_BA / (pop_B * alpha)
  eligible e      = fraction of B cells with >= 3 A neighbours   = elig_conv / pop_B   (c = e in expectation)
  rescue r        = fraction of Life-doomed B cells converted    = rescue_BA / (rescue_BA + death_B)
  death d         = Life deaths per live cell per update          = (death_A + death_B + death_C) / (live * alpha)
plus survival, late chi and the A share. Runs absorbed before the late window contribute no events;
their rates are reported as missing and their chi as 0. Writes viz/competition.json.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np


def late_chi(r, frac=0.5):
    e = np.array(r["tau_edges"])
    tb = np.sqrt(e[1:] * e[:-1])
    v = np.array([np.nan if x is None else x for x in r["chi"]], float)[tb >= frac * r["tau_max"]]
    return float(np.nanmean(v)) if np.isfinite(v).any() else 0.0


def rates(r):
    e = r.get("late_events") or {}
    if not e.get("pairs"):
        return None
    a = r["alpha_eff"]
    live = e["pop_A"] + e["pop_B"] + e["pop_C"]
    out = {"c": e["conv_BA"] / (e["pop_B"] * a) if e["pop_B"] else np.nan,
           "e": e["elig_conv"] / e["pop_B"] if e["pop_B"] else np.nan,
           "r": e["rescue_BA"] / (e["rescue_BA"] + e["death_B"]) if (e["rescue_BA"] + e["death_B"]) else np.nan,
           "d": (e["death_A"] + e["death_B"] + e["death_C"]) / (live * a) if live else np.nan,
           "sA": e["pop_A"] / live if live else np.nan}
    return out


def summarise(path, coord):
    G = defaultdict(list)
    for line in open(path):
        r = json.loads(line)
        G[(round(coord(r), 6), r["L"])].append(r)
    res = {}
    for L in sorted({k[1] for k in G}):
        xs = sorted({k[0] for k in G if k[1] == L})
        d = {k: [] for k in ("x", "surv", "chi", "c", "e", "r", "d", "sA", "n_rates")}
        for x in xs:
            g = G[(x, L)]
            rr = [q for q in (rates(r) for r in g) if q]
            d["x"].append(x)
            d["surv"].append(float(np.mean([r["absorbed_step"] is None for r in g])))
            d["chi"].append(float(np.mean([late_chi(r) for r in g])))
            for k in ("c", "e", "r", "d", "sA"):
                v = [q[k] for q in rr if np.isfinite(q[k])]
                d[k].append(float(np.mean(v)) if v else None)
            d["n_rates"].append(len(rr))
        res[str(L)] = d
    return res


def main():
    files = sys.argv[1:] or ["runs/competition/p1_w_path.jsonl", "runs/competition/p2_alpha_path.jsonl"]
    out = {}
    for f in files:
        if not Path(f).exists():
            print("missing", f)
            continue
        first = json.loads(open(f).readline())
        if "alpha_path" in f:
            key, coord, label = "p2", (lambda r: r["alpha"]), "alpha"
        else:
            key, coord, label = "p1", (lambda r: r["w"][0]), "w_A"
        out[key] = {"coord": label, "file": f, "fixed": {"alpha": first["alpha"]} if key == "p1" else {"w": first["w"]},
                    "L": summarise(f, coord)}
        for L, d in out[key]["L"].items():
            print(f"\n{key} ({label} path), L = {L}:  {label}  surv  chi     competition c  eligible e  rescue r  death d  A share")
            for i, x in enumerate(d["x"]):
                f_ = lambda v, n=4: "   -  " if v is None else f"{v:.{n}f}"
                print(f"  {x:.4f}  {d['surv'][i]:.2f}  {d['chi'][i]:.4f}   {f_(d['c'][i])}        {f_(d['e'][i])}      {f_(d['r'][i], 3)}    {f_(d['d'][i], 3)}   {f_(d['sA'][i], 3)}")

    def clean(o):
        if isinstance(o, dict):
            return {k: clean(v) for k, v in o.items()}
        if isinstance(o, list):
            return [clean(v) for v in o]
        if isinstance(o, float):
            return None if not np.isfinite(o) else round(o, 6)
        return o
    Path("viz/competition.json").write_text(json.dumps(clean(out), separators=(",", ":")))
    print("\n-> viz/competition.json")


if __name__ == "__main__":
    main()
