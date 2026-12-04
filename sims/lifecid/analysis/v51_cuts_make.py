"""Equal-length cuts across five v5.1 boundaries at alpha = 0.59.
Each cut is centred where the user's segment meets the vote line that carries the boundary,
runs perpendicular to that line within the simplex, has Euclidean length 0.06 in weight space,
and holds 25 equally spaced points. Writes runs/v51/cuts/<name>.txt and prints checks.
  python analysis/v51_cuts_make.py
"""
import json
from pathlib import Path
import numpy as np

LEN, NPTS = 0.06, 25
# user segment, and the boundary line as (i, k, j): w_i = k * w_j
CUTS = {
    "SS1": (((0.66, 0.06, 0.28), (0.59, 0.06, 0.35)), (0, 2, 2)),  # wA = 2 wC
    "SS2": (((0.33, 0.07, 0.60), (0.29, 0.08, 0.63)), (2, 2, 0)),  # wC = 2 wA
    "SS3": (((0.07, 0.64, 0.29), (0.07, 0.60, 0.33)), (1, 2, 2)),  # wB = 2 wC
    "LS1": (((0.58, 0.32, 0.10), (0.62, 0.28, 0.10)), (0, 2, 1)),  # wA = 2 wB
    "LL1": (((0.50, 0.47, 0.03), (0.47, 0.50, 0.03)), (0, 1, 1)),  # wA = wB
}


def g(w, line):
    i, k, j = line
    return w[i] - k * w[j]


def all_lines():
    out = []
    for i in range(3):
        for j in range(3):
            if i != j:
                out.append((i, 1, j)) if i < j else None
                out.append((i, 2, j))
    return out


names = "ABC"
Path("runs/v51/cuts").mkdir(parents=True, exist_ok=True)
meta = {}
for name, ((a, b), line) in CUTS.items():
    a, b = np.array(a), np.array(b)
    # crossing of the user segment with the line g = 0 (g is linear)
    ga, gb = g(a, line), g(b, line)
    t = ga / (ga - gb)
    c = a + t * (b - a)
    # normal to the line within the plane sum(w) = 1: gradient of g projected on the plane
    i, k, j = line
    grad = np.zeros(3); grad[i] += 1; grad[j] -= k
    n = grad - grad.mean(); n /= np.linalg.norm(n)
    if np.dot(n, b - a) < 0:
        n = -n  # orient from the user's first point to the second
    pts = [c + s * n for s in np.linspace(-LEN / 2, LEN / 2, NPTS)]
    assert all(p.min() > 0 for p in pts), f"{name} leaves the simplex"
    lab = f"w{names[i]}={'' if k == 1 else '2'}w{names[j]}"
    # other vote lines crossed by the cut
    others = []
    for L in all_lines():
        if L == line:
            continue
        v = [g(p, L) for p in pts]
        if min(v) < 0 < max(v):
            others.append(f"w{names[L[0]]}={'' if L[1] == 1 else '2'}w{names[L[2]]}")
    print(f"{name}: crosses {lab} at w=({c[0]:.4f},{c[1]:.4f},{c[2]:.4f}) (t={t:.2f} on the user segment); "
          f"ends ({pts[0][0]:.4f},{pts[0][1]:.4f},{pts[0][2]:.4f}) -> ({pts[-1][0]:.4f},{pts[-1][1]:.4f},{pts[-1][2]:.4f}); "
          f"length {np.linalg.norm(pts[-1] - pts[0]):.4f}; other vote lines crossed: {others or 'none'}")
    with open(f"runs/v51/cuts/{name}.txt", "w") as f:
        for p in pts:
            f.write(f"{p[0]:.6f},{p[1]:.6f},{1 - round(p[0], 6) - round(p[1], 6):.6f}\n")
    meta[name] = {"line": lab, "centre": c.tolist(), "normal": n.tolist(), "length": LEN, "npts": NPTS,
                  "s": np.linspace(-LEN / 2, LEN / 2, NPTS).tolist(), "user_segment": [a.tolist(), b.tolist()]}
json.dump(meta, open("runs/v51/cuts/cuts.json", "w"), indent=1)
