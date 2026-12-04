"""Droplet lifetime vs initial radius (runs/ising_line/life_*): Ising ~ R0^2, conserved ~ R0^3.
Lifetime = first frame where the inside colour's largest coarse (9x9) cluster overlapping the
centre region is gone (area < 30 px). Also the area curve shape: A(t) linear vs (t0-t)^(2/3)."""
import glob, re, json, numpy as np
from PIL import Image
from scipy import ndimage as nd
rows = []
for d in sorted(glob.glob('runs/ising_line/life_*')):
    cfg = json.load(open(d + '/config.json')); ins = cfg['initDisc']['inside']; R0 = cfg['initDisc']['r']
    fam = {1: (1, 6), 2: (2, 5)}[ins]
    for sd in sorted(glob.glob(d + '/seed*')):
        ts, As = [], []
        for fn in sorted(glob.glob(sd + '/snap_step*.png')):
            s = int(re.search(r'step(\d+)', fn).group(1)); c = np.array(Image.open(fn))
            a = nd.uniform_filter(np.isin(c, fam).astype(float), 9, mode='wrap')
            o = nd.uniform_filter(np.isin(c, (1, 6, 2, 5)).astype(float), 9, mode='wrap') - a
            ts.append(s); As.append(float((a > o).sum()))
        ts, As = np.array(ts), np.array(As)
        if not len(ts): continue
        gone = np.where(As < 30)[0]
        T = ts[gone[0]] if len(gone) else np.nan
        rows.append((R0, 'AB'[ins - 1], sd[-2:], As[0], T, ts, As))
        print(f'R0={R0} droplet={"AB"[ins-1]} {sd[-2:]}: A0={As[0]:.0f} lifetime={T}  A(1k,3k,6k,10k)=' + ' '.join(f'{np.interp(x, ts, As):.0f}' for x in (1000, 3000, 6000, 10000)))
np.save('runs/ising_line/lifetimes.npy', np.array([(r[0], r[3], r[4]) for r in rows]))
R = np.array([r[0] for r in rows], float); T = np.array([r[4] for r in rows], float); ok = np.isfinite(T)
print('finished:', ok.sum(), 'of', len(T))
if ok.sum() >= 3:
    p = np.polyfit(np.log(R[ok]), np.log(T[ok]), 1); print('lifetime ~ R0^%.2f' % p[0])
    for R0 in sorted(set(R)):
        m = (R == R0) & ok; print(f'  R0={R0:.0f}: lifetimes {T[R==R0]}  mean {T[m].mean() if m.any() else np.nan:.0f}  T/R0^2={T[m].mean()/R0**2 if m.any() else np.nan:.2f}  T/R0^3={T[m].mean()/R0**3 if m.any() else np.nan:.3f}')
