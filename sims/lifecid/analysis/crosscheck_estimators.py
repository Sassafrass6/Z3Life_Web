"""Cross-check the Rust estimators against the original Python implementation.

Writes test images as raw 0/1 bytes, runs `lifecid estimate` on each and compares raw
code lengths (LZ77 factor count, CID raw, ctx4/8/12 raw) with async_cid_code's
cid.py and compressors.py. Raw values must agree to floating-point precision; the
normalised values differ only through the fair-coin reference samples.

Usage (from sims/lifecid):  python analysis/crosscheck_estimators.py
"""
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PKG = HERE.parents[1] / "async_cid_code"
sys.path.insert(0, str(PKG / "dk_cid"))
sys.path.insert(0, str(PKG / "compress"))
from cid import cid_raw, hilbert_flatten, lz77_factor_count  # noqa: E402
from compressors import ctx2d  # noqa: E402

EXE = HERE.parent / "target" / "release" / ("lifecid.exe" if sys.platform == "win32" else "lifecid")


def life_ash(L, steps, rng):
    s = rng.random((L, L)) < 0.35
    for _ in range(steps):
        n = sum(np.roll(np.roll(s, a, 0), b, 1).astype(np.int8) for a in (-1, 0, 1) for b in (-1, 0, 1)) - s
        s = (n == 3) | (s & (n == 2))
    return s.astype(np.uint8)


def main():
    rng = np.random.default_rng(2026)
    imgs = {
        "bern0.05_L128": (rng.random((128, 128)) < 0.05).astype(np.uint8),
        "bern0.5_L128": (rng.random((128, 128)) < 0.5).astype(np.uint8),
        "bern0.2_L256": (rng.random((256, 256)) < 0.2).astype(np.uint8),
        "life_ash_L128": life_ash(128, 400, rng),
        "stripes_L64": (np.indices((64, 64))[1] % 3 == 0).astype(np.uint8),
    }
    worst = 0.0
    with tempfile.TemporaryDirectory() as td:
        for name, x in imgs.items():
            L = x.shape[0]
            p = Path(td) / f"{name}.raw"
            p.write_bytes(x.tobytes())
            rs = json.loads(subprocess.check_output([str(EXE), "estimate", "--raw", str(p), "--l", str(L)]))
            h = hilbert_flatten(x.astype(np.int8))
            py = {"lz77_factors": lz77_factor_count(h), "lz77_raw": cid_raw(h),
                  "ctx4_raw": ctx2d(x, 4), "ctx8_raw": ctx2d(x, 8), "ctx12_raw": ctx2d(x, 12)}
            line = [name]
            for k, v in py.items():
                d = abs(rs[k] - v) / max(abs(v), 1e-12)
                worst = max(worst, d)
                line.append(f"{k}={v:.6g} ({'ok' if d < 1e-9 else f'DIFF {rs[k]:.6g}'})")
            print("  ".join(line))
    print(f"worst relative difference: {worst:.2e}")
    sys.exit(0 if worst < 1e-9 else 1)


if __name__ == "__main__":
    main()
