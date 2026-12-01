"""High-symmetry points of the RPS2 triangle at fixed alpha (configs/rps2_a094.sh, part 2).

  python analysis/sym_points.py runs/a094/sym_a0.94.jsonl runs/a094/sym_a0.91.jsonl   -> viz/sym_points.json + table

Per point, alpha and L (8 seeds, tau = 2e4, final state tau >= 1e4): fraction of runs still active, chi
(absorbed = 0), density, species shares, isolated blocks per 1000 (all, stable mixed), event rates per
update (competition, births per empty cell, deaths per live cell) and LZ77 / ctx4 code lengths.
"""
import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from user_line import per_point  # noqa: E402

NAMES = {(1, 0, 0): "A", (0, 1, 0): "B", (0, 0, 1): "C", (0.5, 0.5, 0): "M_AB", (0, 0.5, 0.5): "M_BC", (0.5, 0, 0.5): "M_CA",
         (1 / 3, 1 / 3, 1 / 3): "O", (1 / 6, 5 / 12, 5 / 12): "M_BC–O", (5 / 12, 5 / 12, 1 / 6): "M_AB–O", (5 / 12, 1 / 6, 5 / 12): "M_CA–O",
         (2 / 3, 1 / 6, 1 / 6): "A–O", (1 / 6, 2 / 3, 1 / 6): "B–O", (1 / 6, 1 / 6, 2 / 3): "C–O"}


def name(w):
    for k, v in NAMES.items():
        if np.allclose(k, w, atol=1e-6):
            return v
    return str(w)


def main():
    files = sys.argv[1:] or sorted(str(p) for p in Path("runs/a094").glob("sym_a*.jsonl"))
    G = defaultdict(list)
    for f in files:
        for line in open(f):
            r = json.loads(line)
            G[(r["alpha"], name(r["w"]), r["L"])].append(r)
    order = list(NAMES.values())
    out = {"points": order, "w": {v: list(k) for k, v in NAMES.items()}, "data": {}}
    for al in sorted({k[0] for k in G}, reverse=True):
        print(f"\nalpha = {al}, L = 1024 (L = 512 survival in brackets)")
        print(f"  {'point':8s} surv         chi      rho    A:B:C              blocks  stab.mix  comp     births  deaths  CID    ctx4")
        for nm in order:
            for L in (256, 512, 1024):
                g = G.get((al, nm, L))
                if g:
                    out["data"][f"{al}|{nm}|{L}"] = {k: (None if isinstance(v, float) and not np.isfinite(v) else v) for k, v in per_point(g).items() if k != "B_comp"}
            d = out["data"].get(f"{al}|{nm}|1024")
            d5 = out["data"].get(f"{al}|{nm}|512")
            if not d:
                continue
            f = lambda v, n=3: "  -  " if v is None else f"{v:.{n}f}"
            sh = "/".join(f(d.get(k), 2) for k in ("sA", "sB", "sC"))
            print(f"  {nm:8s} {f(d['surv'], 2)} ({f(d5['surv'], 2)})  {f(d['chi'], 4)}  {f(d['rho'])}  {sh:16s}  {f(d.get('B_total'), 2)}    {f(d.get('B_mixS'), 2)}     {f(d.get('comp'), 4)}  {f(d.get('birth'))}   {f(d.get('death'))}   {f(d.get('K_lz77'))}  {f(d.get('K_ctx4'))}")
    Path("viz/sym_points.json").write_text(json.dumps(out, separators=(",", ":")))
    print("\n-> viz/sym_points.json")


if __name__ == "__main__":
    main()
