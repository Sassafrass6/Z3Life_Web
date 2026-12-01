"""Asynchronous Game of Life: each step, every cell independently applies the
Life rule (B3/S23) to the current configuration with probability alpha.
alpha = 1 is ordinary Life. Time unit: one step (= alpha updates per cell on
average)."""
import numpy as np


def life_rule(s):
    n = (np.roll(s, 1, 0).astype(np.int8) + np.roll(s, -1, 0) + np.roll(s, 1, 1) + np.roll(s, -1, 1)
         + np.roll(np.roll(s, 1, 0), 1, 1) + np.roll(np.roll(s, 1, 0), -1, 1)
         + np.roll(np.roll(s, -1, 0), 1, 1) + np.roll(np.roll(s, -1, 0), -1, 1))
    return (n == 3) | (s & (n == 2))


def step(s, alpha, rng):
    """One asynchronous step. Returns (new state, fraction of active cells
    before the step), where active = the rule would change the cell."""
    new = life_rule(s)
    active = new != s
    upd = rng.random(s.shape) < alpha
    return np.where(upd, new, s), active.mean()
