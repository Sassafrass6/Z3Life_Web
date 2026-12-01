"""Computable information density (CID) via exact, unrestricted LZ77.

Follows Martiniani, Chaikin & Levine, PRX 9, 011031 (2019):
  * LZ77 factorization with the "longest previous factor" (overlapping matches
    allowed, as in their abcbabababab example -> 6 factors).
  * Code length  L(x) ~= C log2 C + 2 C log2(L / C)          (their Eq. A3)
  * CID = L(x) / L                                             (Eq. A2)
  * Thermodynamic-limit estimate: divide by the CID of a random
    Bernoulli(1/2) string of the same length                  (Eq. C5)

The LPF array is computed in O(n log n) from a suffix array (numpy prefix
doubling), Kasai's LCP and the Crochemore-Ilie stack algorithm, so a 1e5-site
row takes well under a second in pure numpy/Python.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np


# ---------------------------------------------------------------- suffix array
def suffix_array(x: np.ndarray) -> np.ndarray:
    """Suffix array of an integer sequence by prefix doubling."""
    x = np.asarray(x)
    n = len(x)
    if n == 0:
        return np.zeros(0, dtype=np.int64)
    _, rank = np.unique(x, return_inverse=True)
    rank = rank.astype(np.int64)
    k = 1
    while True:
        second = np.full(n, -1, dtype=np.int64)
        second[: n - k] = rank[k:] if k < n else second[:0]
        sa = np.lexsort((second, rank))
        r1, r2 = rank[sa], second[sa]
        new = np.empty(n, dtype=np.int64)
        new[sa] = np.concatenate(([0], np.cumsum((r1[1:] != r1[:-1]) | (r2[1:] != r2[:-1]))))
        rank = new
        if rank.max() == n - 1 or k >= n:
            return sa
        k *= 2


def lcp_kasai(x: np.ndarray, sa: np.ndarray) -> np.ndarray:
    """lcp[r] = LCP(suffix sa[r-1], suffix sa[r]); lcp[0] = 0."""
    n = len(x)
    xs = x.tolist()
    sal = sa.tolist()
    rank = [0] * n
    for r, i in enumerate(sal):
        rank[i] = r
    lcp = [0] * n
    h = 0
    for i in range(n):
        r = rank[i]
        if r > 0:
            j = sal[r - 1]
            while i + h < n and j + h < n and xs[i + h] == xs[j + h]:
                h += 1
            lcp[r] = h
            if h:
                h -= 1
        else:
            h = 0
    return np.asarray(lcp, dtype=np.int64)


def lpf_array(x: np.ndarray) -> np.ndarray:
    """Longest previous factor (overlap allowed), Crochemore & Ilie (2008)."""
    x = np.asarray(x)
    n = len(x)
    sa = suffix_array(x)
    lcp = lcp_kasai(x, sa)
    SA = sa.tolist() + [-1]
    LCP = lcp.tolist() + [0]
    LPF = [0] * n
    stack = [0]
    for i in range(1, n + 1):
        while stack:
            t = stack[-1]
            if SA[i] < SA[t]:
                LPF[SA[t]] = max(LCP[t], LCP[i])
                LCP[i] = min(LCP[t], LCP[i])
            elif LCP[i] <= LCP[t]:
                LPF[SA[t]] = LCP[t]
            else:
                break
            stack.pop()
        if i < n:
            stack.append(i)
    return np.asarray(LPF, dtype=np.int64)


def lz77_factor_count(x) -> int:
    """Number C of factors in the unrestricted LZ77 parsing of x."""
    x = np.asarray(x)
    n = len(x)
    if n == 0:
        return 0
    lpf = lpf_array(x).tolist()
    i = c = 0
    while i < n:
        i += max(lpf[i], 1)
        c += 1
    return c


# ------------------------------------------------------------------------- CID
def code_length(c: int, n: int) -> float:
    """Eq. (A3): L(x) ~= C log2 C + 2 C log2(n / C)."""
    if c <= 1:
        return 0.0
    return c * np.log2(c) + 2.0 * c * np.log2(n / c)


def cid_raw(x) -> float:
    x = np.asarray(x)
    return code_length(lz77_factor_count(x), len(x)) / len(x)


@lru_cache(maxsize=None)
def bernoulli_reference(n: int, samples: int = 4, seed: int = 12345) -> float:
    """Mean raw CID of fair-coin binary strings of length n (H = 1 bit)."""
    rng = np.random.default_rng(seed)
    return float(np.mean([cid_raw(rng.integers(0, 2, n)) for _ in range(samples)]))


def cid(x) -> float:
    """CID extrapolated to the thermodynamic limit, Eq. (C5)."""
    x = np.asarray(x)
    return cid_raw(x) / bernoulli_reference(len(x))


def cid_shuffled(x, rng: np.random.Generator, samples: int = 1) -> float:
    """CID of the same configuration with its sites randomly permuted.

    Same composition (density), all spatial correlations destroyed: the null
    model that separates 'order' from 'just fewer ones'.
    """
    x = np.asarray(x)
    return float(np.mean([cid(rng.permutation(x)) for _ in range(samples)]))


def binary_entropy(p):
    p = np.clip(np.asarray(p, dtype=float), 1e-300, 1 - 1e-16)
    return -(p * np.log2(p) + (1 - p) * np.log2(1 - p))


# ------------------------------------------------------------- 2D via Hilbert
@lru_cache(maxsize=None)
def hilbert_order(m: int):
    """(row, col) index arrays visiting a 2^m x 2^m grid along a Hilbert curve."""
    n = 1 << m
    t = np.arange(n * n, dtype=np.int64)
    x = np.zeros_like(t)
    y = np.zeros_like(t)
    s = 1
    while s < n:
        rx = 1 & (t // 2)
        ry = 1 & (t ^ rx)
        flip = (ry == 0) & (rx == 1)
        x = np.where(flip, s - 1 - x, x)
        y = np.where(flip, s - 1 - y, y)
        swap = ry == 0
        x, y = np.where(swap, y, x), np.where(swap, x, y)
        x = x + s * rx
        y = y + s * ry
        t //= 4
        s *= 2
    return y, x


def hilbert_flatten(a: np.ndarray) -> np.ndarray:
    """Flatten a square 2^m x 2^m array along a Hilbert curve."""
    n = a.shape[0]
    m = int(np.log2(n))
    assert a.shape == (n, n) and (1 << m) == n, "need a 2^m x 2^m array"
    r, c = hilbert_order(m)
    return a[r, c]


def block_shuffle(x: np.ndarray, b: int, rng: np.random.Generator) -> np.ndarray:
    """Cut x into blocks of length b (b divides len(x)) and permute the blocks.

    Keeps all structure shorter than b, destroys correlations between blocks.
    """
    x = np.asarray(x)
    return x.reshape(-1, b)[rng.permutation(len(x) // b)].ravel()
