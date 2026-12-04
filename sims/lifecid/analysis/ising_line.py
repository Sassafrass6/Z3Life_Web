"""A/B field line: magnetisation drift and coarsening exponent per p_A.

For every runs/ising_line/pA*/seedNN: m(t) = (A+G - B-P)/(A+G+B+P) from series.csv,
and from the snapshots a coarse sign field (9x9 box average of yellow family minus blue
family) -> wall density rho_w(t), domain length L_w = 2/rho_w and structure-factor length
L_S. The coarsening exponent n is the slope of log L vs log t over [t_lo, t_hi] (steps),
restricted to frames where both colours still hold >= 10% of the board.
Ising (non-conserved, zero field): L ~ t^0.5, m stays near 0.
Voter (no surface tension): rho_w ~ 1/ln t, i.e. n -> 0 slowly.
With a field: m drifts to +-1, domains of the losing colour shrink and vanish.

usage: python ising_line.py <root> [t_lo t_hi] [--json out]
"""
import sys, glob, re, os, json
import numpy as np
from PIL import Image
from scipy import ndimage as nd

root = sys.argv[1]
t_lo = float(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith('--') else 100
t_hi = float(sys.argv[3]) if len(sys.argv) > 3 and not sys.argv[3].startswith('--') else 1e9
out = sys.argv[sys.argv.index('--json') + 1] if '--json' in sys.argv else None


def slen(phi):
    phi = phi - phi.mean()
    S = np.abs(np.fft.fft2(phi)) ** 2
    S[0, 0] = 0
    k = np.fft.fftfreq(phi.shape[0]) * 2 * np.pi
    K = np.hypot(k[:, None], k[None, :])
    return 2 * np.pi * S.sum() / (S * K).sum() if S.sum() > 0 else np.nan


res = []
for d in sorted(glob.glob(os.path.join(root, 'pA*'))):
    cfg = json.load(open(os.path.join(d, 'config.json')))
    w = cfg['segments'][0]['w']
    pa = w[0] / max(w)
    for sd in sorted(glob.glob(os.path.join(d, 'seed*'))):
        rows = [l.split(',') for l in open(os.path.join(sd, 'series.csv')).read().split('\n')[1:] if l]
        t = np.array([float(r[0]) for r in rows]) / cfg['alpha']
        A, B, P, G = (np.array([int(r[i]) for r in rows]) for i in (6, 7, 10, 11))
        m = (A + G - B - P) / np.maximum(A + G + B + P, 1)
        fr = []
        for fn in sorted(glob.glob(os.path.join(sd, 'snap_step*.png'))):
            s = int(re.search(r'step(\d+)', fn).group(1))
            if s < 5:
                continue
            c = np.array(Image.open(fn))
            ya = nd.uniform_filter(((c == 1) | (c == 6)).astype(float), 9, mode='wrap')
            bb = nd.uniform_filter(((c == 2) | (c == 5)).astype(float), 9, mode='wrap')
            ph = np.sign(ya - bb)
            pos = ph > 0
            rho = np.mean(pos != np.roll(pos, 1, 0)) / 2 + np.mean(pos != np.roll(pos, 1, 1)) / 2
            fr.append((s, pos.mean(), rho, slen(ph)))
        fr = np.array(fr)
        both = (fr[:, 1] > 0.1) & (fr[:, 1] < 0.9)
        sel = both & (fr[:, 0] >= t_lo) & (fr[:, 0] <= t_hi)
        n_w = n_s = np.nan
        if sel.sum() >= 4:
            n_w = np.polyfit(np.log(fr[sel, 0]), np.log(2 / fr[sel, 2]), 1)[0]
            n_s = np.polyfit(np.log(fr[sel, 0]), np.log(fr[sel, 3]), 1)[0]
        mi = lambda s: float(np.interp(s, t, m))
        last_both = fr[both, 0].max() if both.any() else 0
        rec = dict(pA=round(pa, 3), w=w, seed=os.path.basename(sd), n_wall=n_w, n_S=n_s, fit_frames=int(sel.sum()),
                   m={k: mi(k) for k in (100, 300, 1000, 3000, 10000) if k <= t[-1]}, m_end=float(m[-1]),
                   both_until=float(last_both), L_end=float(fr[-1, 3]))
        res.append(rec)
        print(f"pA={pa:.2f} {rec['seed']}: m(100,300,1k,3k,end)=" +
              ' '.join(f'{v:+.2f}' for v in list(rec['m'].values()) + [rec['m_end']]) +
              f"  both colours until {last_both:.0f}  n_wall={n_w:.2f} n_S={n_s:.2f} ({sel.sum()} frames)")
if out:
    json.dump(res, open(out, 'w'), indent=1)
