"""Domany-Kinzel probabilistic cellular automaton in 1+1 dimensions.

Each site at time t+1 looks at two "parents" at time t (itself and its right
neighbour in this sheared representation of the diagonal lattice) and becomes
active with probability

    0   if no parent is active   (absorbing: the empty row stays empty)
    p1  if exactly one is active
    p2  if both are active

Special lines:  p2 = p1          site directed percolation, p_c ~= 0.705489
                p2 = p1(2 - p1)  bond directed percolation, p_c ~= 0.644700
                p2 = 1           compact DP endpoint, p1_c = 1/2 (different class)
"""
from __future__ import annotations

import numpy as np

SITE_DP_PC = 0.705489
BOND_DP_PC = 0.644700

# 1+1D directed-percolation exponents (Jensen, J. Phys. A 32, 5233 (1999))
DP_EXPONENTS = dict(beta=0.276486, nu_perp=1.096854, nu_par=1.733847,
                    delta=0.159464, z=1.580745)


def step(s: np.ndarray, p1: float, p2: float, rng: np.random.Generator) -> np.ndarray:
    n = s.astype(np.int8) + np.roll(s, -1)
    r = rng.random(s.size)
    return ((n == 1) & (r < p1)) | ((n == 2) & (r < p2))


def run(L: int, p1: float, p2: float, t_max: int, measure_times, rng,
        rho0: float = 0.5, callback=None, keep_spacetime: int = 0):
    """Evolve from a Bernoulli(rho0) row; call callback(t, s) at measure_times.

    Stops early if the absorbing (empty) state is reached; later measure times
    are then reported with the empty row.  If keep_spacetime > 0, the first
    `keep_spacetime` rows are returned as a (T, L) boolean array.
    """
    measure = set(int(t) for t in measure_times)
    s = rng.random(L) < rho0
    st = [] if keep_spacetime else None
    for t in range(t_max + 1):
        if st is not None and t < keep_spacetime:
            st.append(s.copy())
        if t in measure and callback is not None:
            callback(t, s)
        if not s.any():
            for tt in sorted(m for m in measure if m > t):
                callback(tt, s)
            break
        s = step(s, p1, p2, rng)
    return np.array(st) if st is not None else None
