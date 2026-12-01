"""Critical lines of the alpha = 0.91 RPS2 map and perpendicular crossings for the order tests.

  python analysis/a091_boundary.py [--n 5] [--half 0.05]  -> runs/a091/crossings.json

Boundary = contour where half of the L = 512 runs are still active at tau = 1e4 (40-division map, linear
interpolation on the triangle), cross-checked against the contour of final-state activity chi = 0.005.
Crossing points are spaced evenly along the longest contour; each path runs perpendicular to the contour,
`half` on either side (in barycentric distance), clipped to the triangle. Path coordinate u: negative on the
frozen side, positive on the active side.
"""
import argparse
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.tri as mtri  # noqa: E402
import numpy as np  # noqa: E402

S3 = np.sqrt(3) / 2
to_xy = lambda w: np.column_stack([w[:, 2] + 0.5 * w[:, 0], S3 * w[:, 0]])


def to_w(xy):
    xy = np.atleast_2d(xy)
    wa = xy[:, 1] / S3
    wc = xy[:, 0] - 0.5 * wa
    return np.column_stack([wa, 1 - wa - wc, wc])


p = argparse.ArgumentParser()
p.add_argument("--n", type=int, default=5)
p.add_argument("--half", type=float, default=0.05)
p.add_argument("--alpha", default="0.91")
p.add_argument("--out", default=None)
a = p.parse_args()
D = json.load(open("viz/rps2_maps.json"))
ij = np.array(D["ij"]); n = D["n"]
W = np.column_stack([ij[:, 0] / n, ij[:, 1] / n, 1 - ij.sum(1) / n])
XY = to_xy(W)
L = D["layers"][f"{a.alpha}|512"]
surv = np.array(L["surv"], float)
chi = np.array([np.nan_to_num(v) for v in L["chi"]], float)
tri = mtri.Triangulation(XY[:, 0], XY[:, 1])
fig, ax = plt.subplots()
cs = ax.tricontour(tri, surv, levels=[0.5])
cc = ax.tricontour(tri, chi, levels=[0.005])
segs = [np.array(s) for s in cs.allsegs[0] if len(s) > 3]
segc = [np.array(s) for s in cc.allsegs[0] if len(s) > 3]
plt.close(fig)
length = lambda s: np.sum(np.linalg.norm(np.diff(s, axis=0), axis=1))
segs.sort(key=length, reverse=True)
print(f"survival = 1/2 contours: {len(segs)} pieces, lengths " + ", ".join(f"{length(s):.3f}" for s in segs))
print(f"chi = 0.005 contours: {len(segc)} pieces, lengths " + ", ".join(f"{length(s):.3f}" for s in sorted(segc, key=length, reverse=True)))
main = segs[0]
# trim the ends (they meet the triangle edges, where the perpendicular would leave the triangle)
cum = np.concatenate([[0], np.cumsum(np.linalg.norm(np.diff(main, axis=0), axis=1))])
targets = np.linspace(0.08, 0.92, a.n) * cum[-1]
from scipy.interpolate import LinearNDInterpolator  # noqa: E402
fs = LinearNDInterpolator(XY, surv)
cross = []
for k, tgt in enumerate(targets):
    i = np.searchsorted(cum, tgt) - 1
    f = (tgt - cum[i]) / (cum[i + 1] - cum[i])
    pt = main[i] + f * (main[i + 1] - main[i])
    j0, j1 = max(0, i - 3), min(len(main) - 1, i + 4)
    tang = main[j1] - main[j0]
    tang /= np.linalg.norm(tang)
    nrm = np.array([-tang[1], tang[0]])
    # orient the normal towards the active side
    if fs(*(pt + 0.03 * nrm)) < fs(*(pt - 0.03 * nrm)):
        nrm = -nrm
    # half-length in xy matching `half` in barycentric distance (|dw| = |dxy| * 2/sqrt(3) * sqrt(1.5)... use direct w distance)
    wpt = to_w(pt)[0]
    step = to_w(pt + 0.001 * nrm)[0] - wpt
    hxy = a.half / (np.linalg.norm(step) / 0.001)
    ends = []
    for sgn in (-1, 1):
        h = hxy
        while True:
            w = to_w(pt + sgn * h * nrm)[0]
            if w.min() >= 0:
                break
            h *= 0.9
        ends.append(w)
    cross.append({"id": f"X{k + 1}", "point": wpt.round(4).tolist(), "frozen_end": ends[0].round(4).tolist(), "active_end": ends[1].round(4).tolist(),
                  "half_lengths": [float(np.linalg.norm(ends[0] - wpt)), float(np.linalg.norm(ends[1] - wpt))]})
    print(f"{cross[-1]['id']}: boundary at w = ({wpt[0]:.3f}, {wpt[1]:.3f}, {wpt[2]:.3f});  path {ends[0].round(3)} (frozen) -> {ends[1].round(3)} (active)")
out = a.out or f"runs/a{a.alpha.replace('0.', '0')}/crossings.json"
json.dump({"alpha": float(a.alpha), "contour_survival_half": [to_w(s).round(4).tolist() for s in segs],
           "contour_chi_0.005": [to_w(s).round(4).tolist() for s in segc], "crossings": cross}, open(out, "w"))
print("->", out)
