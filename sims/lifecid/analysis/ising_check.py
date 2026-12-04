"""Coarsening test on a traj_run snapshot series (is the late state Ising-like?).

For every snap_step*.png: per-family density fields (A+G, B+P, C+O), block-averaged
(b x b), each block labelled by its dominant family (or 'thin' if few live cells).
Reports per snapshot: family fractions, wall density (fraction of adjacent block pairs
with different labels), domain length L = 1/(wall density), and the structure-factor
length L_S = 2*pi / <k> of the leading order field. Ising (non-conserved, model A)
coarsening gives L ~ t^(1/2); curvature-driven walls also make isolated droplets
shrink with area falling linearly in time.

usage: python ising_check.py <seeddir> <out.json> [b] [first_step]
"""
import sys, glob, os, re, json
import numpy as np
from PIL import Image

seeddir, out = sys.argv[1], sys.argv[2]
b = int(sys.argv[3]) if len(sys.argv) > 3 else 8
first = int(sys.argv[4]) if len(sys.argv) > 4 else 0
FAM = {1: 0, 6: 0, 2: 1, 5: 1, 3: 2, 4: 2}   # A+G, B+P, C+O


def fields(c):
    n = c.shape[0]
    f = np.zeros((3, n, n))
    for t, k in FAM.items():
        f[k] += c == t
    m = n // b
    return f[:, :m * b, :m * b].reshape(3, m, b, m, b).mean(axis=(2, 4))


def s_len(phi):
    phi = phi - phi.mean()
    S = np.abs(np.fft.fft2(phi)) ** 2
    n = phi.shape[0]
    k = np.fft.fftfreq(n) * 2 * np.pi
    K = np.sqrt(k[:, None] ** 2 + k[None, :] ** 2)
    S[0, 0] = 0
    return 2 * np.pi / (S * K).sum() * S.sum() if S.sum() > 0 else float('nan')


rows = []
for fn in sorted(glob.glob(os.path.join(seeddir, 'snap_step*.png'))):
    step = int(re.search(r'step(\d+)', fn).group(1))
    if step < first:
        continue
    c = np.array(Image.open(fn))
    cnt = np.bincount(c.ravel(), minlength=7)
    F = fields(c)
    tot = F.sum(0)
    lab = np.where(tot < 0.05, 3, F.argmax(0))
    walls = np.mean(lab != np.roll(lab, 1, 0)) / 2 + np.mean(lab != np.roll(lab, 1, 1)) / 2
    fam_frac = [float(np.mean(lab == k)) for k in range(4)]
    # leading order field: the two most common block labels, +1 / -1
    top = np.argsort(fam_frac[:3])[::-1][:2]
    phi = (F[top[0]] - F[top[1]])
    rows.append(dict(step=int(step), counts=cnt.tolist(), fam_blocks=fam_frac,
                     walls=float(walls), L_wall=float(b / walls) if walls > 0 else None,
                     L_S=float(s_len(phi) * b), pair=[int(top[0]), int(top[1])]))
json.dump(rows, open(out, 'w'), indent=0)
for r in rows[:: max(1, len(rows) // 40)]:
    print(r['step'], 'fam(A,B,C,thin)=', ' '.join(f'{x:.2f}' for x in r['fam_blocks']),
          f"walls={r['walls']:.3f} Lw={r['L_wall'] or 0:.1f} LS={r['L_S']:.1f}", 'counts', r['counts'])
