"""Surface tension from flat Y/B walls (configs/yb_walls.sh, --init-halves: two vertical walls at x = 0 and x = L/2).

Per frame: coarse colour field = 9 x 9 box average of Y-family (Y, G) minus B-family (B, P) live cells; each cell is Y-side
or B-side by its sign (empty-only areas keep the sign of their neighbourhood via the box average). Wall heights per row y
(robust to bubbles and overhangs, the "integral" estimator):
  right wall h_R(y) = L/4 + number of Y-side cells in x in [L/4, 3L/4)     (Y left of it, B right)
  left wall  h_L(y) = -L/4 + number of B-side cells in x in [-L/4, L/4)    (B left of it, Y right, wrapping)
Per wall and frame: mean position (drift), width w^2 = <(h - mean)^2>, and the spectrum S(q, t) = |h_q|^2 / L over the
row index (q = 2 pi n / L). Capillary waves with mobility mu, stiffness sigma and noise T_eff, started flat:
  S(q, t) = (T_eff / sigma) q^-2 (1 - exp(-2 mu sigma q^2 t))
so high q saturate at (T_eff/sigma)/q^2 and the crossover q_x(t) ~ (2 mu sigma t)^-1/2 gives mu sigma. Fitted jointly over
q and t (late frames). usage: python yb_walls.py <walls dir> [--json out]"""
import glob, json, os, re, sys
import numpy as np
from scipy import ndimage as nd
from scipy.optimize import curve_fit

D = sys.argv[1]
res = {}
for fdir in sorted(glob.glob(f"{D}/frames_*")):
    tag = fdir.split("frames_")[1]
    files = glob.glob(f"{fdir}/*.bin")
    seeds = sorted({int(re.search(r"_s(\d+)_t", p).group(1)) for p in files})
    L = int(re.search(r"_L(\d+)\.bin", files[0]).group(1))
    ts = sorted({int(re.search(r"_t(\d+)_", p).group(1)) for p in files})
    q = 2 * np.pi * np.fft.rfftfreq(L)[1:] * 1.0          # in 1/cells (rfftfreq gives cycles/cell)
    S = np.zeros((len(ts), len(q))); W2 = np.zeros(len(ts)); drift = np.zeros(len(ts)); n = np.zeros(len(ts))
    for s in seeds:
        for k, t in enumerate(ts):
            p = glob.glob(f"{fdir}/*_s{s}_t{t}_L{L}.bin")
            if not p:
                continue
            x = np.fromfile(p[0], np.uint8).reshape(L, L) & 7
            f = nd.uniform_filter(np.isin(x, (1, 6)).astype(np.float32) - np.isin(x, (2, 5)).astype(np.float32), 9, mode="wrap")
            ys = f > 0
            hR = L / 4 + ys[:, L // 4:3 * L // 4].sum(1)
            bs = ~np.roll(ys, L // 4, axis=1)[:, :L // 2]       # columns x = -L/4 .. L/4
            hL = -L / 4 + bs.sum(1)
            for h, sgn in ((hR, 1), (hL, -1)):
                d = h - h.mean()
                S[k] += np.abs(np.fft.rfft(d))[1:] ** 2 / L; W2[k] += (d ** 2).mean(); drift[k] += sgn * (h.mean() - (L / 2 if sgn > 0 else 0)); n[k] += 1
    ok = n > 0
    S[ok] /= n[ok, None]; W2[ok] /= n[ok]; drift[ok] /= n[ok]
    ts = np.array(ts)[ok]; S = S[ok]; W2 = W2[ok]; drift = drift[ok]
    late = ts >= 1000
    def model(X, A, lam):
        qq, tt = X
        return A / qq ** 2 * (1 - np.exp(-2 * lam * qq ** 2 * tt))
    qq, tt = np.meshgrid(q, ts[late]); sel = (qq < 1.0)   # wavelengths > ~6 cells (above the 9-cell smoothing)
    try:
        (A, lam), cov = curve_fit(lambda X, A, lam: np.log(model(X, A, lam)), (qq[sel], tt[sel]), np.log(S[late][sel]), p0=(1.0, 0.1), maxfev=20000)
        eA, elam = np.sqrt(np.diag(cov))
    except Exception as e:
        A = lam = eA = elam = np.nan; print("fit failed", e)
    v = np.polyfit(ts[late], drift[late], 1)[0] if late.sum() > 2 else np.nan
    res[tag] = dict(L=L, seeds=len(seeds), T_over_sigma=float(A), T_over_sigma_err=float(eA), mu_sigma=float(lam), mu_sigma_err=float(elam),
                    drift_speed=float(v), width2_end=float(W2[-1]), t=ts.tolist(), width2=W2.tolist(), drift=drift.tolist(),
                    q=q.tolist(), S_end=S[-1].tolist(), S_mid=S[len(ts) // 2].tolist(), t_mid=int(ts[len(ts) // 2]))
    print(f"{tag}: L {L}, {len(seeds)} seeds, {len(ts)} frames | T_eff/sigma = {A:.3f} ± {eA:.3f} | mu sigma = {lam:.4f} ± {elam:.4f} cells^2/step | "
          f"wall drift (towards B) {v:+.4f} cells/step | width^2 at end {W2[-1]:.1f}")
if "--json" in sys.argv:
    json.dump(res, open(sys.argv[sys.argv.index("--json") + 1], "w"))
