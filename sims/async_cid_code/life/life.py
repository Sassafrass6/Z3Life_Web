"""Conway's Game of Life on a torus, ash detection, object census and null models.

Null models for a settled configuration ("ash"):
  site_shuffle    same live-cell count, positions uniformly random
  object_shuffle  same objects (8-connected components, same phase), placed at
                  random positions; a placement is rejected if, over 6
                  generations, the object would interact with what is already
                  placed. So the null is itself a stable ash with the same
                  inventory, and only the *arrangement* differs.
"""
from __future__ import annotations

import numpy as np
from scipy import ndimage

EIGHT = np.ones((3, 3), dtype=int)


def step(s: np.ndarray) -> np.ndarray:
    """One Life generation on a torus (bool array)."""
    n = (np.roll(s, 1, 0).astype(np.int8) + np.roll(s, -1, 0) + np.roll(s, 1, 1) + np.roll(s, -1, 1)
         + np.roll(np.roll(s, 1, 0), 1, 1) + np.roll(np.roll(s, 1, 0), -1, 1)
         + np.roll(np.roll(s, -1, 0), 1, 1) + np.roll(np.roll(s, -1, 0), -1, 1))
    return (n == 3) | (s & (n == 2))


def step_open(s: np.ndarray) -> np.ndarray:
    """One Life generation with dead cells outside the array (for local checks)."""
    p = np.pad(s, 1).astype(np.int8)
    n = (p[:-2, :-2] + p[:-2, 1:-1] + p[:-2, 2:] + p[1:-1, :-2] + p[1:-1, 2:]
         + p[2:, :-2] + p[2:, 1:-1] + p[2:, 2:])
    return (n == 3) | (s & (n == 2))


def evolve_open(s, k):
    for _ in range(k):
        s = step_open(s)
    return s


def run_until_settled(s, t_max, rng=None, callback=None, measure_times=(), quiet_window=600):
    """Evolve until the population has been periodic with period dividing 12
    for `quiet_window` generations (gliders keep a constant population, so a
    board with only ash + gliders counts as settled). Returns (s, t, settled)."""
    measure = set(int(t) for t in measure_times)
    pops = []
    quiet = 0
    for t in range(t_max + 1):
        if callback is not None and t in measure:
            callback(t, s)
        pop = int(s.sum())
        pops.append(pop)
        if t >= 12 and pops[-1] == pops[-13]:
            quiet += 1
        else:
            quiet = 0
        if quiet >= quiet_window or pop == 0:
            if callback is not None:
                for tt in sorted(m for m in measure if m > t):
                    callback(tt, s)
            return s, t, True
        s = step(s)
    return s, t_max, False


# ------------------------------------------------------------------ objects
def objects(s: np.ndarray, merge: int = 0):
    """8-connected components as (cells array relative to bbox, (r0, c0)) on a torus.

    merge > 0 groups objects whose cells lie within 2*merge cells of each other
    (Chebyshev distance) into one unit, keeping small constellations intact.

    Components wrapping the torus edge are handled by labeling a tiled copy.
    """
    n0, n1 = s.shape
    big = np.tile(s, (2, 2))
    grp = ndimage.binary_dilation(big, EIGHT, iterations=merge) if merge else big
    lab, n = ndimage.label(grp, structure=EIGHT)
    out = []
    for sl, idx in zip(ndimage.find_objects(lab), range(1, n + 1)):
        r0, c0 = sl[0].start, sl[1].start
        # exactly one copy of each torus component has its top-left in
        # [1, n0] x [1, n1]; it is complete if it doesn't touch the tile edge
        if not (1 <= r0 <= n0 and 1 <= c0 <= n1):
            continue
        if sl[0].stop >= 2 * n0 or sl[1].stop >= 2 * n1:
            continue
        out.append(((lab[sl] == idx) & big[sl], (r0 % n0, c0 % n1)))
    return out


def canonical(shape: np.ndarray) -> bytes:
    """Orientation-independent key of a shape (min over 8 symmetries)."""
    forms = []
    a = shape
    for _ in range(4):
        a = np.rot90(a)
        for b in (a, a.T):
            forms.append((b.shape, b.tobytes()))
    return repr(min(forms)).encode()


_NAMED = {
    "block": ["XX", "XX"],
    "blinker": ["XXX"],
    "beehive": [".XX.", "X..X", ".XX."],
    "loaf": [".XX.", "X..X", ".X.X", "..X."],
    "boat": ["XX.", "X.X", ".X."],
    "ship": ["XX.", "X.X", ".XX"],
    "tub": [".X.", "X.X", ".X."],
    "pond": [".XX.", "X..X", "X..X", ".XX."],
    "glider": [".X.", "..X", "XXX"],
    "glider (phase 2)": ["X.X", ".XX", ".X."],
    "toad / beacon": [],  # (phases differ; left unnamed)
}
NAMES = {}
for nm, rows in _NAMED.items():
    if rows:
        arr = np.array([[ch == "X" for ch in r] for r in rows])
        NAMES[canonical(arr)] = nm.split(" (")[0]


def census(objs):
    counts = {}
    for shape, _ in objs:
        nm = NAMES.get(canonical(shape), f"other ({int(shape.sum())} cells)")
        counts[nm] = counts.get(nm, 0) + 1
    return dict(sorted(counts.items(), key=lambda kv: -kv[1]))


# ---------------------------------------------------------------- null models
def site_shuffle(s, rng):
    return rng.permutation(s.ravel()).reshape(s.shape)


def object_shuffle(s, rng, pad=10, k=6, max_tries=400, merge=0):
    """Same objects, random non-interacting placement (see module docstring).
    merge > 0 moves constellations of nearby objects as single units."""
    n0, n1 = s.shape
    objs = objects(s, merge)
    order = rng.permutation(len(objs))
    board = np.zeros_like(s, dtype=bool)
    failed = 0
    for i in order:
        shape, _ = objs[i]
        h, w = shape.shape
        for _ in range(max_tries):
            r, c = rng.integers(0, n0), rng.integers(0, n1)
            rows = np.arange(r - pad, r + h + pad) % n0
            cols = np.arange(c - pad, c + w + pad) % n1
            win = board[np.ix_(rows, cols)]
            obj = np.zeros_like(win)
            obj[pad:pad + h, pad:pad + w] = shape
            # no touching (keeps components separate), then no interaction
            if (ndimage.binary_dilation(obj, EIGHT) & win).any():
                continue
            together = evolve_open(win | obj, k)
            apart = evolve_open(win, k) | evolve_open(obj, k)
            inner = (slice(pad - 3, pad + h + 3), slice(pad - 3, pad + w + 3))
            if np.array_equal(together[inner], apart[inner]):
                board[np.ix_(rows, cols)] = win | obj
                break
        else:
            failed += 1
    return board, failed


def center_pair_hist(objs, shape, bins):
    """Histogram of torus distances between object centres."""
    n0, n1 = shape
    cs = np.array([(r + sh.shape[0] / 2, c + sh.shape[1] / 2) for sh, (r, c) in objs])
    d0 = np.abs(cs[:, None, 0] - cs[None, :, 0]); d0 = np.minimum(d0 % n0, n0 - d0 % n0)
    d1 = np.abs(cs[:, None, 1] - cs[None, :, 1]); d1 = np.minimum(d1 % n1, n1 - d1 % n1)
    d = np.sqrt(d0 ** 2 + d1 ** 2)[np.triu_indices(len(cs), 1)]
    return np.histogram(d, bins)[0]
