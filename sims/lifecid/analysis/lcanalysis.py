"""Analysis library for lifecid output (JSONL): critical points, exponents and CID.

Follows the methods of the manuscript (async_cid_code/manuscript/article_final.md, Sec. III E):
  * decay from a random state: chi(tau) averaged over all runs (absorbed runs count as 0),
    local exponent delta_eff(tau) = -d ln chi / d ln tau, its late-time drift
    d delta_eff / d ln tau, and alpha_c where the drift changes sign
  * stationary activity in surviving runs: chi_inf ~ |alpha - alpha_c|^beta
  * spreading: P ~ tau^-delta', N ~ tau^theta, R^2 ~ tau^(2/z); alpha_c from the drift of theta_eff
  * stationary fluctuations: autocorrelation time tau_c ~ |alpha - alpha_c|^-nu_par (exponential fit
    of the normalised ACF at lags >= 1, as in the paper), integrated time, susceptibility N var(chi)
  * quench relaxation times: y = A exp(-tau/tau_r) tau^-delta_eff + y_inf
  * estimators: R = K / K_shuffled, decay exponents of K, space-time model vs exact rate chi h2(alpha)
  * finite-size scaling: data collapse of chi(tau, L) tau^delta against tau / L^z at alpha_c,
    and of the survival fraction against (alpha - alpha_c) L^(1/nu_perp)
"""
from __future__ import annotations

import json
from collections import defaultdict

import numpy as np
from scipy.optimize import curve_fit

DP_2D = {"beta": 0.580, "nu_par": 1.287, "nu_perp": 0.729, "delta": 0.4510, "theta": 0.2307,
         "z": 1.7665, "two_over_z": 1.1322}


# ----------------------------------------------------------------------------- loading
def load(path, protocol=None):
    out = []
    with open(path) as f:
        for line in f:
            if line.strip():
                r = json.loads(line)
                if protocol is None or r.get("protocol") == protocol:
                    out.append(r)
    return out


def group(runs, keys=("bs", "L", "alpha")):
    g = defaultdict(list)
    for r in runs:
        g[tuple(r[k] for k in keys)].append(r)
    return g


def nan_array(x):
    return np.array([np.nan if v is None else v for v in x], float)


# ----------------------------------------------------------------------------- local slopes
def local_slope(t, y, w=3):
    """d ln y / d ln t by a linear fit over 2w+1 points (NaN at the ends or where y <= 0)."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    out = np.full(len(t), np.nan)
    lt = np.log(t)
    with np.errstate(divide="ignore", invalid="ignore"):
        ly = np.log(y)
    for i in range(w, len(t) - w):
        sl = slice(i - w, i + w + 1)
        if np.all(np.isfinite(ly[sl])):
            out[i] = np.polyfit(lt[sl], ly[sl], 1)[0]
    return out


def drift(t, slope, tmin, tmax):
    """d slope / d ln t over tmin <= t <= tmax (linear fit); NaN if fewer than 3 points."""
    m = (t >= tmin) & (t <= tmax) & np.isfinite(slope)
    if m.sum() < 3:
        return np.nan
    return np.polyfit(np.log(t[m]), slope[m], 1)[0]


def zero_crossings(x, y):
    """Linear interpolation of every sign change of y(x)."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    m = np.isfinite(y)
    x, y = x[m], y[m]
    o = np.argsort(x)
    x, y = x[o], y[o]
    out = []
    for i in range(len(x) - 1):
        if y[i] == 0:
            out.append(float(x[i]))
        elif y[i] * y[i + 1] < 0:
            out.append(float(x[i] - y[i] * (x[i + 1] - x[i]) / (y[i + 1] - y[i])))
    return out


# ----------------------------------------------------------------------------- sweep
def tau_centres(r):
    e = np.asarray(r["tau_edges"], float)
    return np.sqrt(e[1:] * e[:-1])


def decay_curves(runs):
    """Mean chi(tau), rho(tau) over all runs of one (rule, L, alpha) (absorbed runs count 0)."""
    t = tau_centres(runs[0])
    chi = np.nanmean([nan_array(r["chi"]) for r in runs], axis=0)
    rho = np.nanmean([nan_array(r["rho"]) for r in runs], axis=0)
    return t, chi, rho


def survival(runs):
    return float(np.mean([r["absorbed_step"] is None for r in runs]))


def stationary(runs, late=0.5):
    """Mean chi and rho over bins with tau >= late * tau_max, surviving runs only."""
    vals = []
    for r in runs:
        if r["absorbed_step"] is not None:
            continue
        t = tau_centres(r)
        m = t >= late * r["tau_max"]
        c = nan_array(r["chi"])[m]
        vals.append((np.nanmean(c), np.nanmean(nan_array(r["rho"])[m])))
    if not vals:
        return np.nan, np.nan, 0
    v = np.array(vals)
    return float(v[:, 0].mean()), float(v[:, 1].mean()), len(vals)


def alpha_c_from_decay(G, rule_bs, L, tmin, tmax, w=3):
    """Drift of delta_eff for each alpha and its zero crossings."""
    rows = []
    for (bs, LL, a), runs in sorted(G.items()):
        if bs != rule_bs or LL != L:
            continue
        t, chi, _ = decay_curves(runs)
        d_eff = -local_slope(t, chi, w)
        m = (t >= tmin) & (t <= tmax) & np.isfinite(d_eff)
        rows.append({"alpha": a, "drift": drift(t, d_eff, tmin, tmax),
                     "delta_eff": float(np.nanmean(d_eff[m])) if m.any() else np.nan, "n": len(runs),
                     "survival": survival(runs)})
    xs = [r["alpha"] for r in rows]
    return rows, zero_crossings(xs, [r["drift"] for r in rows])


def fit_power(x, y):
    """Slope and intercept of log y vs log x."""
    p = np.polyfit(np.log(x), np.log(y), 1)
    return p[0], p[1]


def fit_beta(alphas, chi, alpha_c, active_below=True, dmax=0.05):
    """beta from chi_inf = A |alpha - alpha_c|^beta on the active side within dmax."""
    a, c = np.asarray(alphas, float), np.asarray(chi, float)
    d = (alpha_c - a) if active_below else (a - alpha_c)
    m = (d > 0) & (d <= dmax) & np.isfinite(c) & (c > 0)
    if m.sum() < 3:
        return np.nan
    return fit_power(d[m], c[m])[0]


def fit_beta_free(alphas, chi, active_below=True, dmax=0.05, grid=None):
    """alpha_c and beta minimising the log-log residual (as analyze_async.fit_order)."""
    a, c = np.asarray(alphas, float), np.asarray(chi, float)
    ok = np.isfinite(c) & (c > 0)
    a, c = a[ok], c[ok]
    if len(a) < 4:
        return np.nan, np.nan
    if grid is None:
        edge = a.max() if active_below else a.min()
        grid = edge + (np.arange(1, 200) * 1e-4 * (1 if active_below else -1))
    best = None
    for ac in grid:
        d = (ac - a) if active_below else (a - ac)
        m = (d > 0) & (d <= dmax)
        if m.sum() < 4:
            continue
        p = np.polyfit(np.log(d[m]), np.log(c[m]), 1)
        res = np.sum((np.polyval(p, np.log(d[m])) - np.log(c[m])) ** 2) / m.sum()
        if best is None or res < best[0]:
            best = (res, ac, p[0])
    return (best[1], best[2]) if best else (np.nan, np.nan)


def relax_model(t, amp, tau, delta, yinf):
    return amp * np.exp(-t / tau) * t ** (-delta) + yinf


def fit_relaxation(t, y, tmin=5):
    """tau_r of y(tau) = A exp(-tau/tau_r) tau^-delta + y_inf (multi-start, as in the paper)."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    m = (t >= tmin) & np.isfinite(y)
    t, y = t[m], y[m]
    if len(t) < 6:
        return np.nan
    yinf0 = np.mean(y[-3:])
    best = None
    for tau0 in np.geomspace(10, 3 * t[-1], 8):
        for d0 in (0.1, 0.45, 0.8):
            try:
                popt, _ = curve_fit(relax_model, t, y, p0=[(y[0] - yinf0) * tmin ** 0.4, tau0, d0, yinf0],
                                    bounds=([-50, 1, 0, -1], [50, 50 * t[-1], 2, 2]), maxfev=20000)
            except (RuntimeError, ValueError):
                continue
            res = np.sum((relax_model(t, *popt) - y) ** 2)
            if best is None or res < best[0]:
                best = (res, popt)
    return float(best[1][1]) if best else np.nan


def frames_series(runs, key, est=None, shuf=False):
    """Mean over runs of a frame quantity vs tau (frames at the same planned tau are averaged)."""
    acc = defaultdict(list)
    for r in runs:
        for f in r["frames"]:
            if "tau" not in f:
                continue
            if est is None:
                v = f.get(key)
            else:
                d = f.get("K_shuf" if shuf else "K", {})
                v = d.get(est)
            if v is not None:
                acc[round(f["tau"], 6)].append(v)
    t = np.array(sorted(acc))
    return t, np.array([np.mean(acc[x]) for x in t])


def late_R(runs, est):
    """Late-time R = K/K_shuf per run (last frame, or the frozen configuration if absorbed)."""
    vals = []
    for r in runs:
        f = r.get("final") or (r["frames"][-1] if r["frames"] else None)
        if f and "K_shuf" in f and est in f["K_shuf"]:
            vals.append(f["K"][est] / f["K_shuf"][est])
    return (float(np.mean(vals)), float(np.std(vals)), len(vals)) if vals else (np.nan, np.nan, 0)


def st_check(runs, min_unstable=500):
    """(chi, st9 / exact, (st9 - exact) / regret) for frames with >= min_unstable unstable cells."""
    out = []
    for r in runs:
        n = r["L"] ** 2
        for f in r["frames"]:
            if "st9" in f and f.get("st_exact", 0) > 0 and f.get("chi", 0) * n >= min_unstable:
                out.append((f["chi"], f["st9"] / f["st_exact"], (f["st9"] - f["st_exact"]) / f["st9_regret"]))
    return np.array(out).reshape(-1, 3)


# ----------------------------------------------------------------------------- fluctuations
def acf(x):
    x = np.asarray(x, float)
    x = x - x.mean()
    n = len(x)
    f = np.fft.rfft(x, 2 * n)
    c = np.fft.irfft(f * np.conj(f))[:n] / np.arange(n, 0, -1)
    return c / c[0] if c[0] > 0 else c


def tau_acf(c, dt):
    """Exponential fit of the ACF at lags >= 1 (excludes the lag-0 noise spike), as in the paper."""
    below = np.where(c[1:] < 0.1 * c[1])[0]
    kmax = max(6, (below[0] + 1) if len(below) else 50)
    kk = np.arange(1, min(kmax, len(c)))
    try:
        p, _ = curve_fit(lambda t, A, tau: A * np.exp(-t / tau), kk * dt, c[kk], p0=[c[1], dt * 5],
                         bounds=([0, 1e-3], [2, 1e9]), maxfev=20000)
        return float(p[1])
    except (RuntimeError, ValueError):
        return np.nan


def tau_int(c, dt, cmax=6.0):
    """Integrated autocorrelation time with Sokal's self-consistent window."""
    s = 0.5
    for k in range(1, len(c)):
        s += c[k]
        if k >= cmax * s:
            break
    return float(s * dt)


def fluct_summary(r):
    """tau_c (exp fit and integrated) of chi and of each estimator series, susceptibility."""
    dt = r["stride_steps"] * r["alpha_eff"]
    chi = np.asarray(r["chi_series"], float)
    out = {"alpha": r["alpha"], "L": r["L"], "died": r["died_step"] is not None, "n": len(chi),
           "chi_mean": float(chi.mean()) if len(chi) else np.nan,
           "susceptibility": float(r["L"] ** 2 * chi.var()) if len(chi) else np.nan}
    if len(chi) > 100:
        c = acf(chi)
        out["tau_chi"] = tau_acf(c, dt)
        out["tau_int_chi"] = tau_int(c, dt)
        out["span_in_tau_c"] = len(chi) * dt / out["tau_chi"] if out["tau_chi"] > 0 else np.nan
    steps = np.asarray(r.get("est_steps", []))
    if len(steps) > 20:
        dte = (steps[1] - steps[0]) * r["alpha_eff"]
        for k, v in r.items():
            if k.startswith("est_") and k.endswith("_series"):
                c = acf(np.asarray(v, float))
                out["tau_" + k[4:-7]] = tau_acf(c, dte)
    return out


# ----------------------------------------------------------------------------- spreading
def spread_curves(r):
    s = np.asarray(r["surv"], float)
    N = np.asarray(r["N_sum"], float)
    R2 = np.asarray(r["R2_sum"], float)
    t = np.arange(len(s), dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        return t[1:], (s / r["runs"])[1:], (N / r["runs"])[1:], np.where(N > 0, R2 / N, np.nan)[1:]


def log_bin(t, y, n=40):
    e = np.unique(np.round(np.geomspace(t[0], t[-1], n)).astype(int))
    tc, yc = [], []
    for a, b in zip(e[:-1], e[1:]):
        m = (t >= a) & (t < b) & np.isfinite(y)
        if m.any() and np.all(y[m] > 0):
            tc.append(np.exp(np.mean(np.log(t[m]))))
            yc.append(np.exp(np.mean(np.log(y[m]))))
    return np.array(tc), np.array(yc)


def spread_exponents(r, tmin, tmax, w=3):
    t, P, N, R2 = spread_curves(r)
    out = {"alpha": r["alpha"], "runs": r["runs"]}
    for name, y, sign in (("delta_p", P, -1), ("theta", N, 1), ("two_over_z", R2, 1)):
        tb, yb = log_bin(t, y)
        sl = sign * local_slope(tb, yb, w)
        m = (tb >= tmin) & (tb <= tmax) & np.isfinite(sl)
        out[name] = float(np.mean(sl[m])) if m.any() else np.nan
        out[name + "_drift"] = drift(tb, sl, tmin, tmax)
        out[name + "_eff"] = (tb.tolist(), sl.tolist())
    return out


# ----------------------------------------------------------------------------- finite-size scaling
def collapse_cost(curves, transform):
    """Spread of collapsed curves. curves: list of (x, y) arrays; transform maps (x, y, i) -> (X, Y).
    Cost = mean squared deviation in ln Y from the pooled spline over the common X range."""
    pts = [transform(x, y, i) for i, (x, y) in enumerate(curves)]
    pts = [(np.log(X[m]), np.log(Y[m])) for X, Y in pts for m in [(X > 0) & (Y > 0) & np.isfinite(Y)]]
    lo = max(p[0].min() for p in pts if len(p[0])) if pts else 0
    hi = min(p[0].max() for p in pts if len(p[0])) if pts else 0
    if hi <= lo:
        return np.inf
    grid = np.linspace(lo, hi, 30)
    vals = np.array([np.interp(grid, X, Y) for X, Y in pts])
    return float(np.mean(vals.var(axis=0)))


def fss_decay(curves_by_L, deltas=np.linspace(0.3, 0.6, 61), zs=np.linspace(1.4, 2.2, 81)):
    """At alpha_c: chi(tau, L) tau^delta = f(tau / L^z). curves_by_L: {L: (tau, chi)}.
    Returns (delta, z, cost) of the best collapse on a grid."""
    Ls = sorted(curves_by_L)
    curves = [curves_by_L[L] for L in Ls]
    best = (np.nan, np.nan, np.inf)
    for d in deltas:
        for z in zs:
            c = collapse_cost(curves, lambda x, y, i: (x / Ls[i] ** z, y * x ** d))
            if c < best[2]:
                best = (d, z, c)
    return best


def fss_survival(data, alpha_c_grid, nu_grid=np.linspace(0.5, 1.2, 71)):
    """Survival fraction P(alpha, L) at a fixed tau / L^z: P = g((alpha - alpha_c) L^(1/nu_perp)).
    data: {L: (alphas, P)}. Returns (alpha_c, nu_perp, cost)."""
    Ls = sorted(data)
    best = (np.nan, np.nan, np.inf)
    for ac in alpha_c_grid:
        for nu in nu_grid:
            xs, ys = [], []
            for L in Ls:
                a, p = map(np.asarray, data[L])
                xs.append((a - ac) * L ** (1 / nu))
                ys.append(p)
            lo = max(x.min() for x in xs)
            hi = min(x.max() for x in xs)
            if hi <= lo:
                continue
            grid = np.linspace(lo, hi, 25)
            vals = np.array([np.interp(grid, x[np.argsort(x)], y[np.argsort(x)]) for x, y in zip(xs, ys)])
            c = float(np.mean(vals.var(axis=0)))
            if c < best[2]:
                best = (ac, nu, c)
    return best
