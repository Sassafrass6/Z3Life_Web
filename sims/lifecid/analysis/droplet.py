"""Droplet test on runs/ising_line/disc_*: area of the inside colour (9x9 coarse-grained
family field) vs time; linear fit (Ising, curvature driven) vs A^(3/2) linear (conserved)."""
import glob, re, json, numpy as np
from PIL import Image
from scipy import ndimage as nd
res = {}
for d in sorted(glob.glob('runs/ising_line/disc_*')):
    cfg = json.load(open(d + '/config.json')); ins = cfg['initDisc']['inside']
    fam = {1: (1, 6), 2: (2, 5)}[ins]
    for sd in sorted(glob.glob(d + '/seed*')):
        rows = []
        for fn in sorted(glob.glob(sd + '/snap_step*.png')):
            s = int(re.search(r'step(\d+)', fn).group(1)); c = np.array(Image.open(fn))
            a = nd.uniform_filter(np.isin(c, fam).astype(float), 9, mode='wrap')
            o = nd.uniform_filter(np.isin(c, (1, 6, 2, 5)).astype(float), 9, mode='wrap') - a
            m = a > o
            lab, n = nd.label(m)
            big = np.bincount(lab.ravel())[1:].max() if n else 0
            rows.append((s, m.sum(), big))
        res[(d.split('/')[-1].replace('disc_',''), sd[-2:])] = np.array(rows)
for k, r in res.items():
    t, A, big = r[:, 0], r[:, 1].astype(float), r[:, 2]
    alive = A > 0.02 * A[0]
    te = t[alive][-1]
    m = alive & (A < 0.9 * A[0]) & (A > 0.1 * A[0])
    s1 = s2 = np.nan; R1 = R2 = np.nan
    if m.sum() >= 4:
        p = np.polyfit(t[m], A[m], 1); s1 = p[0]; R1 = 1 - np.var(A[m] - np.polyval(p, t[m])) / np.var(A[m])
        q = np.polyfit(t[m], A[m] ** 1.5, 1); R2 = 1 - np.var(A[m] ** 1.5 - np.polyval(q, t[m])) / np.var(A[m] ** 1.5)
    print(f"{k[0]:14s} s{k[1]}  A0={A[0]:6.0f}  A(2k,5k,10k,15k)=" + ' '.join(f'{np.interp(x, t, A):6.0f}' for x in (2000, 5000, 10000, 15000)) +
          f"  gone by {te if A[-1] < 0.02*A[0] else 'not gone'}  dA/dt={s1:7.2f}  R2 lin={R1:.3f} A^1.5={R2:.3f}")
np.save('runs/ising_line/droplets.npy', {f'{a}_{b}': v for (a, b), v in res.items()}, allow_pickle=True)
