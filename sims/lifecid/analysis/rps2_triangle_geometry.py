"""Symmetry structure of the RPS2 birth-weight triangle, geometric and dynamical.

Geometric (S3 strata of the simplex): vertices, edge midpoints, centroid, medians.
Dynamical, per alpha, from a triangle scan summary (rps2_triangle_summary.py):
  * equal-population curves share_X = share_Y (the dynamical counterparts of the medians)
  * the dynamical centroid O*(alpha), where all three shares are 1/3
  * activity boundary: contour of late-time chi at the given levels
Writes <summary>_geometry.json with polylines in barycentric coordinates.
"""
import json
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.tri as mtri  # noqa: E402
import numpy as np  # noqa: E402
from scipy.interpolate import LinearNDInterpolator  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

S3 = np.sqrt(3) / 2


def to_xy(w):
    w = np.asarray(w, float)
    return np.column_stack([w[:, 2] + 0.5 * w[:, 0], S3 * w[:, 0]])


def to_w(xy):
    xy = np.asarray(xy, float)
    wa = xy[:, 1] / S3
    wc = xy[:, 0] - 0.5 * wa
    return np.column_stack([wa, 1 - wa - wc, wc])


def contours(tri, z, levels):
    fig, ax = plt.subplots()
    cs = ax.tricontour(tri, z, levels=levels)
    out = []
    for lev, segs in zip(cs.levels, cs.allsegs):
        for seg in segs:
            if len(seg) >= 2:
                out.append({"level": float(lev), "w": np.round(to_w(seg), 4).tolist()})
    plt.close(fig)
    return out


def main(path, chi_levels=(0.005, 0.05)):
    d = json.load(open(path))
    P = np.array(d["points"])
    xy = to_xy(P)
    tri = mtri.Triangulation(xy[:, 0], xy[:, 1])
    F = d["fields"]
    res = {"geometric": {
        "vertices": {"A": [1, 0, 0], "B": [0, 1, 0], "C": [0, 0, 1]},
        "edge_midpoints": {"M_AB": [0.5, 0.5, 0], "M_BC": [0, 0.5, 0.5], "M_CA": [0.5, 0, 0.5]},
        "centroid": {"O": [1 / 3, 1 / 3, 1 / 3]},
        "medians": {"A-M_BC": [[1, 0, 0], [0, 0.5, 0.5]], "B-M_CA": [[0, 1, 0], [0.5, 0, 0.5]],
                    "C-M_AB": [[0, 0, 1], [0.5, 0.5, 0]]}},
        "per_alpha": {}}
    for k, a in enumerate(d["alphas"]):
        sh = {s: np.array([np.nan if v is None else v for v in F["share_" + s][k]]) for s in "ABC"}
        chi = np.array([np.nan if v is None else v for v in F["chi"][k]])
        ok = np.isfinite(sh["A"]) & np.isfinite(sh["B"])
        entry = {"equal_share": {}, "chi_contours": contours(tri, np.nan_to_num(chi), list(chi_levels))}
        for (x, y) in (("B", "C"), ("C", "A"), ("A", "B")):
            z = np.where(ok, sh[x] - sh[y], np.nan)
            entry["equal_share"][f"{x}={y}"] = contours(mtri.Triangulation(xy[ok, 0], xy[ok, 1]), z[ok], [0.0])
        # dynamical centroid: minimise squared deviation of shares from 1/3 (linear interpolation)
        # interpolate the shares (not the deviation, whose linear interpolant is minimal at nodes)
        fs = {s_: LinearNDInterpolator(xy[ok], sh[s_][ok]) for s_ in "ABC"}

        def dev_at(p):
            v = [float(fs[s_](p[0], p[1])) for s_ in "ABC"]
            return sum((x - 1 / 3) ** 2 for x in v) if all(np.isfinite(v)) else 1.0
        dev = (sh["A"] - 1 / 3) ** 2 + (sh["B"] - 1 / 3) ** 2 + (sh["C"] - 1 / 3) ** 2
        i0 = int(np.nanargmin(np.where(ok, dev, np.nan)))
        r = minimize(dev_at, xy[i0], method="Nelder-Mead", options={"xatol": 1e-5, "fatol": 1e-12,
                     "initial_simplex": [xy[i0], xy[i0] + [0.03, 0], xy[i0] + [0, 0.03]]})
        wst = to_w(r.x[None, :])[0]
        entry["dynamical_centroid"] = {"w": np.round(wst, 4).tolist(), "residual": float(np.sqrt(max(r.fun, 0)))}
        res["per_alpha"][str(a)] = entry
        print(f"alpha={a}: dynamical centroid O* = ({wst[0]:.3f}, {wst[1]:.3f}, {wst[2]:.3f}), "
              f"rms share deviation {np.sqrt(max(r.fun, 0)):.4f}")
    o = path.replace("_summary.json", "_geometry.json")
    json.dump(res, open(o, "w"))
    print("->", o)


if __name__ == "__main__":
    main(sys.argv[1])
