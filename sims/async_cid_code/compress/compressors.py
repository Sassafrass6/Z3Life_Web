"""Entropy estimators (all are code lengths, i.e. upper bounds), in bits per site.

Static (one configuration):
  lz77      exact unrestricted LZ77 parse, Martiniani et al. code length (Hilbert scan)
  zlib      DEFLATE, level 9 (32 KB window)           \
  bz2       Burrows-Wheeler block sorting, level 9      > one byte per cell, Hilbert scan
  lzma      LZ77 + context-modelled range coder, xz -9e /
  ctx4/8/12 adaptive context model on the 2D raster scan: each cell coded with a
            Krichevsky-Trofimov estimator conditioned on k causal neighbours.
            The KT code length depends only on the counts in each context, so
            the exact adaptive cost is sum_ctx -log2[G(n0+1/2)G(n1+1/2)/(pi G(n+1))].
Dynamical (a pair of consecutive frames):
  st9       next frame coded given each cell's 3x3 neighbourhood in the previous frame
  st9+4     ... plus 4 causal neighbours in the new frame
Every static estimator can be normalised by its own value on fair-coin data of
the same length (K = raw / raw_Bernoulli * 1), as for the CID.
"""
import bz2
import lzma
import sys
import zlib
from functools import lru_cache

import numpy as np
from scipy.special import gammaln

from pathlib import Path  # repo-relative imports
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "dk_cid"))
from cid import cid_raw, hilbert_flatten  # noqa: E402

LN2 = np.log(2.0)


def _scan(x):
    x = np.asarray(x, dtype=np.uint8)
    return hilbert_flatten(x) if x.ndim == 2 else x


def lz77(x):
    return cid_raw(_scan(x).astype(np.int8))


def _bytes_bits(comp, x):
    b = _scan(x).tobytes()
    return 8 * len(comp(b)) / len(b)


def zlib_(x):
    return _bytes_bits(lambda b: zlib.compress(b, 9), x)


def bz2_(x):
    return _bytes_bits(lambda b: bz2.compress(b, 9), x)


def lzma_(x):
    return _bytes_bits(lambda b: lzma.compress(b, preset=9 | lzma.PRESET_EXTREME), x)


def kt_bits(ctx, sym, n_ctx):
    """Exact adaptive KT code length (bits) of symbols `sym` in contexts `ctx`."""
    n1 = np.bincount(ctx, weights=sym, minlength=n_ctx)
    n = np.bincount(ctx, minlength=n_ctx).astype(float)
    n0 = n - n1
    lp = gammaln(n0 + 0.5) + gammaln(n1 + 0.5) - np.log(np.pi) - gammaln(n + 1)
    return float(-lp.sum() / LN2)


# causal templates in raster order (row r, column c): offsets (dr, dc) with dr<0 or (dr==0 and dc<0)
TEMPLATES = {
    4: [(0, -1), (-1, -1), (-1, 0), (-1, 1)],
    8: [(0, -1), (-1, -1), (-1, 0), (-1, 1), (0, -2), (-2, 0), (-1, -2), (-1, 2)],
    12: [(0, -1), (-1, -1), (-1, 0), (-1, 1), (0, -2), (-2, 0), (-1, -2), (-1, 2),
         (-2, -1), (-2, 1), (0, -3), (-3, 0)],
}


def _shift0(x, dr, dc):
    """x shifted so out[r,c] = x[r+dr, c+dc], zero outside (no wrap: strictly causal)."""
    out = np.zeros_like(x)
    H, W = x.shape
    rs, re = max(0, -dr), min(H, H - dr)
    cs, ce = max(0, -dc), min(W, W - dc)
    out[rs:re, cs:ce] = x[rs + dr:re + dr, cs + dc:ce + dc]
    return out


def ctx2d(x, k):
    x = np.asarray(x, dtype=np.int64)
    if x.ndim == 1:  # 1D: causal neighbours to the left
        ctx = np.zeros(len(x), dtype=np.int64)
        for j in range(1, k + 1):
            ctx = ctx * 2 + np.concatenate((np.zeros(j, np.int64), x[:-j]))
        return kt_bits(ctx, x.astype(float), 2 ** k) / len(x)
    ctx = np.zeros_like(x)
    for dr, dc in TEMPLATES[k]:
        ctx = ctx * 2 + _shift0(x, dr, dc)
    return kt_bits(ctx.ravel(), x.ravel().astype(float), 2 ** k) / x.size


def st(prev, nxt, extra_causal=0):
    """Space-time context model: code `nxt` given prev's 3x3 (2D, torus) or 3-cell (1D) neighbourhood."""
    prev = np.asarray(prev, dtype=np.int64); nxt = np.asarray(nxt, dtype=np.int64)
    ctx = np.zeros_like(prev)
    if prev.ndim == 1:
        for d in (1, 0, -1):
            ctx = ctx * 2 + np.roll(prev, d)
        nbits = 3
    else:
        for dr in (-1, 0, 1):
            for dc in (-1, 0, 1):
                ctx = ctx * 2 + np.roll(np.roll(prev, dr, 0), dc, 1)
        nbits = 9
        for dr, dc in TEMPLATES[4][:extra_causal]:
            ctx = ctx * 2 + _shift0(nxt, dr, dc)
            nbits += 1
    return kt_bits(ctx.ravel(), nxt.ravel().astype(float), 2 ** nbits) / nxt.size


STATIC = {"lz77": lz77, "zlib": zlib_, "bz2": bz2_, "lzma": lzma_,
          "ctx4": lambda x: ctx2d(x, 4), "ctx8": lambda x: ctx2d(x, 8), "ctx12": lambda x: ctx2d(x, 12)}


@lru_cache(maxsize=None)
def bernoulli_ref(name, shape, samples=3):
    rng = np.random.default_rng(99)
    return float(np.mean([STATIC[name](rng.integers(0, 2, shape).astype(np.uint8)) for _ in range(samples)]))


def all_static(x, normalise=True):
    x = np.asarray(x, dtype=np.uint8)
    out = {}
    for name, f in STATIC.items():
        v = f(x)
        out[name] = v / bernoulli_ref(name, x.shape) if normalise else v
    return out


def h2(p):
    p = np.clip(np.asarray(p, float), 1e-300, 1 - 1e-16)
    return -(p * np.log2(p) + (1 - p) * np.log2(1 - p))
