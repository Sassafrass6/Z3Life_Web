"""Compare a modified-v2 line scan with plain v2 (viz/v2mods/<rule>.json against viz/v2mods/v2.json).

  python analysis/compare_rules.py lp [b2 ...]
Per line: frozen (alpha, point) cells, the alpha range where any point freezes, and species shares at the
middle of the line at alpha = 0.6 and 0.8; plus the change in activity averaged over each line.
"""
import json
import sys

import numpy as np

V = json.load(open("viz/v2mods/v2.json"))
A = np.array(V["alphas"])


def arr(L, k):
    return np.array([[np.nan if v is None else v for v in r] for r in L["fields"][k]], float)


for tag in sys.argv[1:]:
    M = json.load(open(f"viz/v2mods/{tag}.json"))
    print(f"\n=== RPS2+{tag} against v2 ===")
    print(f"{'line':8s} {'frozen cells':>14s} {'freezing alpha':>18s}   shares A/B/C mid-line, alpha 0.6 (v2 -> mod)      alpha 0.8                       mean chi v2 -> mod")
    for L in M["lines"]:
        W = [x for x in V["lines"] if x["key"] == L["key"]][0]
        f0, f1 = arr(W, "surv") == 0, arr(L, "surv") == 0
        r0 = A[f0.any(1)]; r1 = A[f1.any(1)]
        mid = len(L["s"]) // 2
        sh = lambda X, a: "/".join(f"{arr(X, 's' + s)[list(A).index(a), mid]:.2f}" for s in "ABC")
        rng = lambda r: f"{r.min():.2f}-{r.max():.2f}" if len(r) else "none"
        print(f"{L['key']:8s} {f0.sum():5d} -> {f1.sum():5d}   {rng(r0):>9s} -> {rng(r1):9s}   {sh(W, 0.6)} -> {sh(L, 0.6)}   {sh(W, 0.8)} -> {sh(L, 0.8)}   {np.nanmean(arr(W, 'chi')):.3f} -> {np.nanmean(arr(L, 'chi')):.3f}")
