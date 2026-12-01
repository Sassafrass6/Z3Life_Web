"""Sanity checks for the LZ77 / CID implementation."""
import time

import numpy as np

from cid import (binary_entropy, cid, lpf_array, lz77_factor_count)


def lpf_bruteforce(x):
    x = list(x)
    n = len(x)
    out = []
    for i in range(n):
        best = 0
        for j in range(i):
            l = 0
            while i + l < n and x[j + l] == x[i + l]:
                l += 1
            best = max(best, l)
        out.append(best)
    return np.array(out)


def main():
    # 1. Paper's worked example (Appendix A): 6 factors
    ex = np.array([ord(c) for c in "abcbabababab"])
    c = lz77_factor_count(ex)
    print(f"abcbabababab -> C = {c} (paper: 6)")
    assert c == 6

    # 2. LPF against brute force on random strings, several alphabets
    rng = np.random.default_rng(0)
    for trial in range(300):
        n = rng.integers(1, 60)
        k = rng.integers(1, 4)
        x = rng.integers(0, k, n)
        assert np.array_equal(lpf_array(x), lpf_bruteforce(x)), x
    print("LPF matches brute force on 300 random strings")

    # 3. Bernoulli(p): CID should approach the binary entropy H(p)
    n = 2**15
    print(f"\nBernoulli strings, n = {n}")
    print("   p     CID     H(p)")
    for p in [0.05, 0.1, 0.2, 0.3, 0.5]:
        x = (rng.random(n) < p).astype(np.int8)
        print(f"  {p:.2f}  {cid(x):.4f}  {binary_entropy(p):.4f}")

    # 4. Ordered strings
    print(f"\nall zeros  CID = {cid(np.zeros(n, int)):.5f}")
    print(f"period 2   CID = {cid(np.arange(n) % 2):.5f}")

    # 5. Speed
    for n in [2**15, 2**17]:
        x = rng.integers(0, 2, n)
        t0 = time.time()
        cid(x)
        print(f"n = {n}: {time.time() - t0:.2f} s per CID")


if __name__ == "__main__":
    main()
