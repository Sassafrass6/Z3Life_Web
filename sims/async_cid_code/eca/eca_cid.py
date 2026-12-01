import sys, numpy as np
from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
from cid import cid, hilbert_flatten

def step(s, rule):
    idx = (4*np.roll(s, 1) + 2*s + np.roll(s, -1)).astype(np.int64)
    return ((rule >> idx) & 1).astype(np.int8)

rng = np.random.default_rng(1)
L = 2**15
print("Random initial row (density 1/2), L = 2^15")
print("rule  | row CID at t = 0, 10, 100, 1000, 4000 | density(t=4000) | space-time 256x256 @t0=1000: CID, /row-mean, /shuffled")
for rule in [30, 90, 110, 184, 54]:
    s = (rng.random(L) < 0.5).astype(np.int8)
    rows = {}
    win = []
    for t in range(4001):
        if t in (0, 10, 100, 1000, 4000):
            rows[t] = cid(s)
        if 1000 <= t < 1256:
            win.append(s[:256].copy())
        s = step(s, rule)
    w = np.array(win)
    st = cid(hilbert_flatten(w)); rm = np.mean([cid(r) for r in w]); sh = cid(rng.permutation(w.ravel()))
    print(f"{rule:4d}  | " + "  ".join(f"{rows[t]:.3f}" for t in rows) +
          f" | {s.mean():.3f} | {st:.3f}, {st/rm:.3f}, {st/sh:.3f}")

print("\nRule 30 from a single seed: 512x512 windows, rows 512-1023")
W = 2048; s = np.zeros(W, np.int8); s[W//2] = 1
hist = []
for t in range(1024):
    hist.append(s.copy()); s = step(s, 30)
H = np.array(hist)
c = W//2
for name, sl in [("left of seed ", slice(c-512, c)), ("right of seed", slice(c, c+512))]:
    w = H[512:1024, sl]
    print(f"  {name}: CID {cid(hilbert_flatten(w)):.3f}  (shuffled {cid(rng.permutation(w.ravel())):.3f}, density {w.mean():.3f})")
center = H[:, c]
print(f"  center column (1024 bits): CID {cid(center):.3f}, density {center.mean():.3f}")
