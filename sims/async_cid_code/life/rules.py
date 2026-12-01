"""Life-like (outer-totalistic, Moore neighbourhood) rules in B/S notation."""
import numpy as np

RULES = {
    "Life":        "B3/S23",
    "HighLife":    "B36/S23",
    "2x2":         "B36/S125",
    "Morley":      "B368/S245",
    "Maze":        "B3/S12345",
    "Day & Night": "B3678/S34678",
    "Anneal":      "B4678/S35678",
    "Seeds":       "B2/S",
}
RHO0 = {"Day & Night": 0.5, "Anneal": 0.5}  # self-complementary rules; others 0.35


def parse(rule):
    b, s = rule.upper().split("/")
    B = np.zeros(9, bool); S = np.zeros(9, bool)
    B[[int(c) for c in b[1:]]] = True
    S[[int(c) for c in s[1:]]] = True
    return B, S


def make_step(rule):
    B, S = parse(rule)

    def step(s):
        n = (np.roll(s, 1, 0).astype(np.int8) + np.roll(s, -1, 0) + np.roll(s, 1, 1) + np.roll(s, -1, 1)
             + np.roll(np.roll(s, 1, 0), 1, 1) + np.roll(np.roll(s, 1, 0), -1, 1)
             + np.roll(np.roll(s, -1, 0), 1, 1) + np.roll(np.roll(s, -1, 0), -1, 1))
        return np.where(s, S[n], B[n])
    return step


def tile_shuffle(s, b, rng):
    """Permute the (L/b)^2 aligned b x b tiles of an L x L board (orientations kept)."""
    L = s.shape[0]
    k = L // b
    t = s.reshape(k, b, k, b).transpose(0, 2, 1, 3).reshape(k * k, b, b)
    t = t[rng.permutation(k * k)]
    return t.reshape(k, k, b, b).transpose(0, 2, 1, 3).reshape(L, L)
