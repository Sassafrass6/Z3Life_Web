"""Appendix A, first table: LZ77 CID of Bernoulli(p) sequences (N = 2^15) against the
entropy h(p), plus the ctx4 context-model value at p = 0.05 quoted in Sec. III B.
Mean over 5 sequences per p."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "compress"))
from cid import cid, binary_entropy  # noqa: E402
from compressors import ctx2d  # noqa: E402

N = 2 ** 15
rng = np.random.default_rng(2024)
print(f"{'p':>5} {'CID (LZ77)':>11} {'h(p)':>7}")
for p in (0.05, 0.10, 0.20, 0.30, 0.50):
    k = np.mean([cid((rng.random(N) < p).astype(np.int8)) for _ in range(5)])
    print(f"{p:5.2f} {k:11.3f} {binary_entropy(p):7.3f}")
x = (rng.random((128, 256)) < 0.05).astype(np.uint8)
print(f"ctx4 on 128x256 Bernoulli(0.05): {ctx2d(x, 4):.3f} bits/site (h = {binary_entropy(0.05):.3f})")
