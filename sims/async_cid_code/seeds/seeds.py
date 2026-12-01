"""Asynchronous Seeds (B2/S): each step every cell applies the rule with
probability alpha. A live cell always dies when updated; a dead cell is born
when exactly two of its 8 neighbours are alive. The only absorbing state is
the empty board. Active cells = live cells + dead cells with exactly 2 live
neighbours. Time is counted in updates per cell (t_eff = alpha * steps)."""
import numpy as np


def nb(s):
    s8 = s.view(np.int8) if s.dtype == bool else s.astype(np.int8)
    up, dn = np.roll(s8, 1, 0), np.roll(s8, -1, 0)
    row = s8 + up + dn
    return np.roll(row, 1, 1) + np.roll(row, -1, 1) + up + dn


def step(s, alpha, rng):
    """Torus step. Returns new state and the active fraction before the step."""
    born = (~s) & (nb(s) == 2)
    active = s | born
    upd = rng.random(s.shape) < alpha
    new = np.where(upd, born, s)  # updated live cells die (born is False there); dead cells follow birth rule
    return new, float(active.mean())


def nb_open(s):
    p = np.pad(s.view(np.int8), 1)
    return (p[:-2, :-2] + p[:-2, 1:-1] + p[:-2, 2:] + p[1:-1, :-2] + p[1:-1, 2:]
            + p[2:, :-2] + p[2:, 1:-1] + p[2:, 2:])


def spread(alpha, rng, t_eff_max, seed_size=4, seed_density=0.5, max_box=4000):
    """Spreading from a small random patch on an (effectively) infinite plane.
    Only the bounding box of live cells (plus a margin) is updated.
    Returns arrays over integer t_eff checkpoints: N (live cells), R2 (mean
    squared distance of live cells from the origin), alive flag."""
    pad = 3
    s = rng.random((seed_size, seed_size)) < seed_density
    if not s.any():
        s[0, 0] = True
    origin = np.array([seed_size / 2, seed_size / 2])
    off = np.array([0, 0])  # array index -> plane coordinate offset
    T = int(np.ceil(t_eff_max / alpha))
    checkpoints = {}
    for t in range(1, T + 1):
        # crop to live cells + margin
        rows = np.where(s.any(1))[0]; cols = np.where(s.any(0))[0]
        if len(rows) == 0:
            return checkpoints, t * alpha
        r0, r1, c0, c1 = rows[0], rows[-1] + 1, cols[0], cols[-1] + 1
        s = np.pad(s[r0:r1, c0:c1], pad)
        off = off + np.array([r0 - pad, c0 - pad])
        if max(s.shape) > max_box:
            return checkpoints, None
        born = (~s) & (nb_open(s) == 2)
        upd = rng.random(s.shape) < alpha
        s = np.where(upd, born, s)
        te = int(t * alpha)
        if te != int((t - 1) * alpha):
            ii, jj = np.nonzero(s)
            if len(ii):
                d = np.column_stack([ii + off[0], jj + off[1]]) - origin
                checkpoints[te] = (len(ii), float((d ** 2).sum(1).mean()))
    return checkpoints, None
