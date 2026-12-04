"""Where each phase sits relative to the others (end 2 of the hidden-order line, block maps).
For phase X and neighbour phase Z: contact share = fraction of X blocks with a Z block among their 8 neighbours
(torus), against the null = the same fraction for all blocks that are not Z (i.e. if X were placed at random off Z).
Also per frame: R area against G area and G perimeter (G blocks with a non-G neighbour), and Y domain counts/sizes.
usage: python hidden_contacts.py runs.jsonl [...]"""
import sys, json
import numpy as np
sys.path.insert(0, 'analysis')
from phase_census import FOLD, wrap_label
names = {0: 'Y', 1: 'B', 2: 'R', 3: 'G'}
def nbr_any(m):
    o = np.zeros_like(m)
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            if dy or dx: o |= np.roll(np.roll(m, dy, 0), dx, 1)
    return o
rows = []
for fn in sys.argv[1:]:
    for line in open(fn):
        r = json.loads(line)
        if r['w'][1] < 0.08: continue
        for f in r['frames']:
            if 'map' not in f or f['t'] < 1000: continue
            mp = f['map']; nb = int(round(len(mp) ** .5))
            a = np.array([FOLD.get(c, 5) for c in mp]).reshape(nb, nb)
            M = {k: a == k for k in names}
            N = {k: nbr_any(M[k]) for k in names}
            rec = dict(L=r['L'], seed=r['seed'], t=f['t'], area={names[k]: M[k].mean() for k in names})
            for x in names:
                for z in names:
                    if x == z or M[x].sum() < 5: continue
                    obs = (M[x] & N[z]).sum() / M[x].sum()
                    null = (N[z] & ~M[z]).sum() / max(1, (~M[z]).sum())
                    rec[f'{names[x]}>{names[z]}'] = (obs, null)
            rec['G_perim'] = (M[3] & nbr_any(~M[3])).mean()
            lab, n = wrap_label(M[0]); rec['Y_n'] = n / nb ** 2 * 1e4
            s = np.bincount(lab.ravel())[1:]; s = s[s > 0]; rec['Y_mean'] = s.mean() if n else 0
            rows.append(rec)
print(len(rows), 'frames (t >= 1000)')
for L in sorted({r['L'] for r in rows}):
    rr = [r for r in rows if r['L'] == L]
    print(f'\nL={L}: {len(rr)} frames')
    for k in ['R>G', 'R>B', 'R>Y', 'Y>B', 'Y>G', 'Y>R', 'G>R', 'G>B', 'B>G', 'B>R']:
        v = [r[k] for r in rr if k in r]
        if v: print(f'  {k}: share of {k[0]} blocks touching {k[2]} = {np.mean([x[0] for x in v]):.2f}   random placement {np.mean([x[1] for x in v]):.2f}   ({len(v)} frames)')
    R = np.array([r['area']['R'] for r in rr]); G = np.array([r['area']['G'] for r in rr]); P = np.array([r['G_perim'] for r in rr])
    ok = G > 0.005
    print(f'  across frames: corr(R area, G area) = {np.corrcoef(R[ok], G[ok])[0,1]:.2f}, corr(R area, G perimeter) = {np.corrcoef(R[ok], P[ok])[0,1]:.2f}')
    print(f'  R / G-perimeter: median {np.median(R[ok] / P[ok]):.2f} (IQR {np.percentile(R[ok]/P[ok],25):.2f}-{np.percentile(R[ok]/P[ok],75):.2f}); R / G-area median {np.median(R[ok]/G[ok]):.2f} (IQR {np.percentile(R[ok]/G[ok],25):.2f}-{np.percentile(R[ok]/G[ok],75):.2f})')
    for t0, t1 in ((1000, 2000), (2000, 4000), (4000, 8000), (8000, 20001)):
        q = [r for r in rr if t0 <= r['t'] < t1]
        if q: print(f'  steps {t0}-{t1}: Y area {np.mean([r["area"]["Y"] for r in q]):.4f}, Y domains /1e4 blocks {np.mean([r["Y_n"] for r in q]):.1f}, mean Y domain {np.mean([r["Y_mean"] for r in q if r["Y_n"]] or [0]):.1f} blocks; G area {np.mean([r["area"]["G"] for r in q]):.3f}, G perimeter {np.mean([r["G_perim"] for r in q]):.3f}, R area {np.mean([r["area"]["R"] for r in q]):.3f}')
