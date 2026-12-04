"""Front velocities on the hidden-order line (saved full frames, one board).
Each cell gets the phase that dominates a w x w window around it (torus): Y = A, B = B+P, R = C+O, G = G
(cells whose window holds under 5% of any type are 'none'). For a pair of frames dt apart and an ordered pair
(X -> Z, Z advancing into X): flux n = cells X at t and Z at t+dt; border length l = number of X|Z nearest-neighbour
edges at t. Speed v = n / (l dt) in cells per step (normal velocity of the border, averaged along it).
Net speed = v(X->Z) - v(Z->X): the back-and-forth jitter of a border cancels, steady motion stays.
usage: python hidden_fronts.py <frame_dir> [window=9]"""
import sys, glob, re
import numpy as np
from scipy import ndimage as nd
d = sys.argv[1]; wwin = int(sys.argv[2]) if len(sys.argv) > 2 else 9
fs = sorted((int(re.search(r'_t(\d+)_L', f).group(1)), int(re.search(r'_s(\d+)_t', f).group(1)), f) for f in glob.glob(d + '/*.bin'))
L = int(re.search(r'_L(\d+)\.bin', fs[0][2]).group(1))
seed = fs[0][1]; fs = [(t, f) for t, s, f in fs if s == seed]
def label(x):
    dens = np.stack([nd.uniform_filter((x == 1).astype(np.float32), wwin, mode='wrap'),
                     nd.uniform_filter(((x == 2) | (x == 5)).astype(np.float32), wwin, mode='wrap'),
                     nd.uniform_filter(((x == 3) | (x == 4)).astype(np.float32), wwin, mode='wrap'),
                     nd.uniform_filter((x == 6).astype(np.float32), wwin, mode='wrap')])
    lab = dens.argmax(0); lab[dens.max(0) < 0.05] = 4
    return lab
N = ['Y', 'B', 'R', 'G']
labs = {t: label(np.fromfile(f, np.uint8).reshape(L, L)) for t, f in fs}
T = sorted(labs)
def edges(a, x, z):
    e = 0
    for sh in ((0, 1), (1, 0)):
        b = np.roll(a, sh, (0, 1))
        e += ((a == x) & (b == z)).sum() + ((a == z) & (b == x)).sum()
    return e
print(f'seed {seed}, L {L}, frames {T[0]}..{T[-1]} every {T[1]-T[0]} steps, window {wwin}')
print('phase shares at first frame:', {N[k]: round(float((labs[T[0]] == k).mean()), 3) for k in range(4)})
pairs = [(2, 3, 'green front: G advancing into R'), (1, 2, 'red front:   R advancing into B'), (3, 1, 'blue front:  B advancing into G')]
for dt in (10, 20, 50, 100, 200):
    out = []
    for x, z, name in pairs:
        f = b = l = 0
        for t in T:
            if t + dt not in labs: continue
            a, c = labs[t], labs[t + dt]
            f += ((a == x) & (c == z)).sum(); b += ((a == z) & (c == x)).sum(); l += edges(a, x, z)
        out.append((name, f / l / dt, b / l / dt))
    print(f'dt {dt:4d}: ' + ' | '.join(f'{n.split(":")[0]} fwd {vf:.3f} back {vb:.3f} net {vf-vb:+.3f}' for n, vf, vb in out))
# border lengths and per-frame net speed series at dt=50 for the variability
print('\nper-window net speeds at dt=50 (cells/step), mean +- sd over start frames:')
for x, z, name in pairs:
    v = []
    for t in T:
        if t + 50 not in labs: continue
        a, c = labs[t], labs[t + 50]; l = edges(a, x, z)
        if l > 200: v.append((((a == x) & (c == z)).sum() - ((a == z) & (c == x)).sum()) / l / 50)
    print(f'  {name}: {np.mean(v):+.3f} +- {np.std(v):.3f}  (border length ~{np.mean([edges(labs[t], x, z) for t in T]):.0f} cell edges)')
