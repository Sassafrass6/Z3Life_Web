"""Coarsening dynamics on an L x L torus, spins s = +-1 (int8).

  glauber(T)   single-spin-flip heat bath, checkerboard sublattice updates
               (1 MCS = both sublattices).  Non-conserved, curvature-driven.
  kawasaki(T)  nearest-neighbour spin exchange, heat bath.  Bonds are updated
               in 16 non-interacting sublattices (8 horizontal, 8 vertical):
               bonds starting at x = a mod 4, y = b mod 2 share no sites and no
               site of one bond neighbours a site of another, so updates within
               a pass are independent.  One full pass tries each of the 2 L^2
               bonds once; we count that as 2 MCS (L^2 attempts per MCS).
  voter        each site copies a uniformly random neighbour (checkerboard).
  anneal       Life-like CA B4678/S35678 on 0/1 cells (synchronous).
All use J = 1, k_B = 1 (T_c = 2.269).

Heat-bath (not Metropolis) acceptance matters for sublattice-parallel updates:
with Metropolis, zero-energy flips happen with probability 1, so interface
spins flip deterministically every half sweep and walls slide systematically,
which speeds coarsening up ~5x relative to random-sequential dynamics.
Heat bath flips them with probability 1/2 and matches sequential kinetics
(checked in validate.py).
"""
import numpy as np


def nbsum(s):
    return (np.roll(s, 1, 0) + np.roll(s, -1, 0) + np.roll(s, 1, 1) + np.roll(s, -1, 1)).astype(np.int8)


def checker(L):
    x, y = np.indices((L, L))
    return ((x + y) % 2 == 0), ((x + y) % 2 == 1)


class Glauber:
    def __init__(self, L, T, rng):
        self.T, self.rng = T, rng
        self.masks = checker(L)

    def sweep(self, s):
        for m in self.masks:
            h = nbsum(s)
            dE = 2 * s.astype(np.int16) * h
            acc = m & (self.rng.random(s.shape) < 1.0 / (1.0 + np.exp(dE / self.T)))  # heat bath
            s = np.where(acc, -s, s).astype(np.int8)
        return s


class Voter:
    def __init__(self, L, rng):
        self.rng = rng
        self.masks = checker(L)

    def sweep(self, s):
        for m in self.masks:
            nb = np.stack([np.roll(s, 1, 0), np.roll(s, -1, 0), np.roll(s, 1, 1), np.roll(s, -1, 1)])
            pick = self.rng.integers(0, 4, s.shape)
            new = np.take_along_axis(nb, pick[None], 0)[0]
            s = np.where(m, new, s)
        return s


class Kawasaki:
    def __init__(self, L, T, rng):
        assert L % 4 == 0
        self.T, self.rng = T, rng
        self.w = {d: np.exp(-d / T) for d in range(1, 40)}

    def _pass(self, s, axis, a, b):
        # roll so the bonds of this sublattice start at index 0 along `axis`
        sr = np.roll(np.roll(s, -a, axis), -b, 1 - axis)
        h = nbsum(sr).astype(np.int16)
        if axis == 1:
            si, sj = sr[0::2, 0::4], sr[0::2, 1::4]
            hi, hj = h[0::2, 0::4], h[0::2, 1::4]
        else:
            si, sj = sr[0::4, 0::2], sr[1::4, 0::2]
            hi, hj = h[0::4, 0::2], h[1::4, 0::2]
        si16, sj16 = si.astype(np.int16), sj.astype(np.int16)
        dE = (si16 - sj16) * ((hi - sj16) - (hj - si16))
        acc = (si != sj) & (self.rng.random(si.shape) < 1.0 / (1.0 + np.exp(dE / self.T)))  # heat bath
        ni = np.where(acc, sj, si)
        nj = np.where(acc, si, sj)
        if axis == 1:
            sr[0::2, 0::4], sr[0::2, 1::4] = ni, nj
        else:
            sr[0::4, 0::2], sr[1::4, 0::2] = ni, nj
        return np.roll(np.roll(sr, b, 1 - axis), a, axis)

    def sweep(self, s):
        """One full pass over all bonds = 2 MCS."""
        order = [(ax, a, b) for ax in (0, 1) for a in range(4) for b in range(2)]
        for k in self.rng.permutation(len(order)):
            s = self._pass(s, *order[k])
        return s


class Anneal:
    def __init__(self):
        import sys
        from pathlib import Path  # repo-relative imports
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "life"))
        from rules import make_step
        self.step = make_step("B4678/S35678")

    def sweep(self, s):
        return np.where(self.step(s > 0), 1, -1).astype(np.int8)


def wall_density(s):
    """Fraction of nearest-neighbour bonds joining unlike spins."""
    return float(((s != np.roll(s, 1, 0)).mean() + (s != np.roll(s, 1, 1)).mean()) / 2)
