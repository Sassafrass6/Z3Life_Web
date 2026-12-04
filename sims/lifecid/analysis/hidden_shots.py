"""Render saved v5sweep frames (.bin, one byte per cell, 0 empty, 1-6 = A B C O P G) to PNG in the app colours.
usage: python hidden_shots.py <frame_dir> <out_dir> [--max 512]
Writes one PNG per frame, named e<end>_s<seed>_t<step>_L<L>.png, downsampled (block mode) to at most --max pixels.
"""
import os
import re
import sys

import numpy as np
from PIL import Image

COL = np.array([[246, 247, 249], [230, 180, 0], [47, 111, 219], [217, 58, 58], [242, 140, 40], [138, 79, 199], [46, 158, 79]], np.uint8)
src, dst = sys.argv[1], sys.argv[2]
mx = int(sys.argv[sys.argv.index("--max") + 1]) if "--max" in sys.argv else 512
os.makedirs(dst, exist_ok=True)
for fn in sorted(os.listdir(src)):
    m = re.search(r"_w([\d.]+)_([\d.]+)_([\d.]+)_s(\d+)_t(\d+)_L(\d+)\.bin$", fn)
    if not m:
        continue
    wb, seed, t, L = float(m.group(2)), int(m.group(4)), int(m.group(5)), int(m.group(6))
    x = np.fromfile(os.path.join(src, fn), np.uint8).reshape(L, L)
    k = max(1, L // mx)
    if k > 1:  # most common type per k x k block, so thin structures keep their colour
        b = x.reshape(L // k, k, L // k, k).transpose(0, 2, 1, 3).reshape(L // k, L // k, k * k)
        cnt = np.stack([(b == v).sum(-1) for v in range(7)], -1)
        cnt[..., 0] = cnt[..., 0] // 2  # let live cells win against empty
        x = cnt.argmax(-1).astype(np.uint8)
    end = 1 if wb < 0.08 else 2
    Image.fromarray(COL[x]).save(os.path.join(dst, f"e{end}_s{seed}_t{t}_L{L}.png"), optimize=True)
print("done")
