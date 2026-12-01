"""Aggregate an RPS2 triangle scan (lifecid sweep --rules RPS2 --triangle n) into per-point
late-time means over seeds. Writes <input>_summary.json:
  {alphas, points: [[wA,wB,wC],...], fields: {name: [[value per point] per alpha]}}
Late window: tau >= late * tau_max (default 0.5)."""
import json
import sys
from collections import defaultdict

import numpy as np


def main(path, late=0.5):
    acc = defaultdict(list)
    for line in open(path):
        r = json.loads(line)
        if r.get("protocol") != "sweep" or r["rule"] != "RPS2":
            continue
        e = np.array(r["tau_edges"])
        tb = np.sqrt(e[1:] * e[:-1])
        m = tb >= late * r["tau_max"]
        v = {k: float(np.nanmean(np.array(r[k], float)[m])) for k in ("chi", "rho", "rho_A", "rho_B", "rho_C")}
        v["alive"] = float(r["absorbed_step"] is None)
        f = r.get("final") or (r["frames"][-1] if r["frames"] else None)
        if f and "K_shuf" in f:
            for est in f["K"]:
                v["K_" + est] = f["K"][est]
                v["R_" + est] = f["K"][est] / f["K_shuf"][est]
        acc[(r["alpha"], tuple(round(x, 6) for x in r["w"]))].append(v)
    alphas = sorted({k[0] for k in acc})
    points = sorted({k[1] for k in acc}, key=lambda w: (-w[0], -w[1]))
    names = sorted({n for vs in acc.values() for v in vs for n in v})
    fields = {n: [] for n in names}
    fields_sd = {n: [] for n in ("chi", "rho")}
    for a in alphas:
        for n in names:
            row = []
            for w in points:
                vals = [v[n] for v in acc.get((a, w), []) if n in v and np.isfinite(v[n])]
                row.append(round(float(np.mean(vals)), 5) if vals else None)
            fields[n].append(row)
        for n in fields_sd:
            fields_sd[n].append([round(float(np.std([v[n] for v in acc[(a, w)]])), 5) for w in points])
    # shares of live cells
    for s in "ABC":
        fields["share_" + s] = [[(ra / rt if (ra is not None and rt) else None) for ra, rt in zip(rA, rT)]
                                for rA, rT in zip(fields["rho_" + s], fields["rho"])]
    seeds = len(next(iter(acc.values())))
    out = {"source": path, "late_fraction": late, "seeds": seeds, "alphas": alphas,
           "points": [list(w) for w in points], "fields": fields, "sd": fields_sd}
    o = path.replace(".jsonl", "_summary.json")
    json.dump(out, open(o, "w"))
    print(f"{len(points)} points x {len(alphas)} alphas x {seeds} seeds -> {o}")
    return out


if __name__ == "__main__":
    main(sys.argv[1], *(float(x) for x in sys.argv[2:]))
