"""Transport of activity from a recorded RPS2 movie, without tracking patches.

  python analysis/activity_transport.py D:/TriLife/runs/movies/<name>.json [--max-lag 1000] [--origins 600] [--out r.json]

Space-time correlation of the activity field a(x, t) (cells the v2 rule would change):
  C(r, k) = < (a(x, t) - <a>) (a(x + r, t + k) - <a>) >_{x, t}       (FFT, torus)
Its spatial spread  s2(k) = sum_r |r|^2 C(r, k) / sum_r C(r, k)  over |r| <= L/4,
and the growth  D2(k) = s2(k) - s2(0). D2 ~ k^2 means activity is carried ballistically, D2 ~ k diffusively.
Local slope d ln D2 / d ln k and the ratio D2 / k (an effective diffusion coefficient) are reported.
Times in updates per cell.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from movie_analysis import active, load  # noqa: E402


def main():
    p = argparse.ArgumentParser()
    p.add_argument("meta")
    p.add_argument("--max-lag", type=int, default=1000)
    p.add_argument("--origins", type=int, default=600, help="number of time origins (evenly spaced)")
    p.add_argument("--out")
    a = p.parse_args()
    h, X = load(a.meta)
    T, L = X.shape[0], h["L"]
    dt = h["every_steps"] * h["alpha_eff"]
    A = np.empty((T, L, L), np.float32)
    for t in range(T):
        A[t] = active(X[t])
    mean = A.mean()
    lags = np.unique(np.round(np.geomspace(1, min(a.max_lag, T - 2), 28)).astype(int))
    lags = np.concatenate([[0], lags])
    origins = np.unique(np.linspace(0, T - 1 - lags.max(), min(a.origins, T - lags.max())).astype(int))
    F = {}

    def fft_at(t):
        if t not in F:
            F[t] = np.fft.rfft2(A[t] - mean)
        return F[t]
    yy, xx = np.meshgrid(np.fft.fftfreq(L) * L, np.fft.fftfreq(L) * L, indexing="ij")
    r2 = yy ** 2 + xx ** 2
    win = r2 <= (L / 4) ** 2
    s2, c0 = [], []
    for k in lags:
        acc = np.zeros((L, L))
        for t in origins:
            acc += np.fft.irfft2(np.conj(fft_at(t)) * fft_at(t + k), s=(L, L))
            if len(F) > 4 * len(lags) + 50:  # keep memory bounded
                for q in list(F)[:len(F) // 2]:
                    F.pop(q)
        C = acc / (len(origins) * L * L)
        Cw = np.where(win, C, 0)
        s2.append(float((r2 * Cw).sum() / Cw.sum()) if Cw.sum() > 0 else np.nan)
        c0.append(float(C[0, 0]))
    s2 = np.array(s2)
    D2 = s2 - s2[0]
    tk = lags * dt
    slope = np.full(len(lags), np.nan)
    ok = (lags > 0) & (D2 > 0)
    lt, ld = np.log(tk[ok]), np.log(D2[ok])
    idx = np.nonzero(ok)[0]
    for i in range(1, len(idx) - 1):
        slope[idx[i]] = np.polyfit(lt[i - 1:i + 2], ld[i - 1:i + 2], 1)[0]
    print(f"{Path(a.meta).stem}: chi = {mean:.4f}, {len(origins)} origins, dt = {dt:.3f}")
    print("  lag (upd/cell)  " + " ".join(f"{x:7.1f}" for x in tk[1::2]))
    print("  D2 (cells^2)    " + " ".join(f"{x:7.1f}" for x in D2[1::2]))
    print("  local slope     " + " ".join(f"{x:7.2f}" for x in slope[1::2]))
    print("  C(0,k)/C(0,0)   " + " ".join(f"{x / c0[0]:7.3f}" for x in np.array(c0)[1::2]))
    if a.out:
        Path(a.out).write_text(json.dumps({"meta": h, "chi": float(mean), "lag": tk.tolist(), "D2": D2.tolist(), "s2": s2.tolist(),
                                           "slope": [None if not np.isfinite(x) else float(x) for x in slope], "C0": c0}))


if __name__ == "__main__":
    main()
