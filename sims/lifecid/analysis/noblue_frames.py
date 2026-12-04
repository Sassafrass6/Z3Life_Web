"""Frames of the no-blue special test (configs/noblue_p025_0_1.sh): per seed, ~50 frames (log-spaced early, even late) rendered
in the app colours as the whole 2048 board (block mode to 1024 px) and a 384 x 384 crop at full resolution; species shares of
every saved frame. usage: python noblue_frames.py <run dir> <out dir>"""
import glob, json, os, re, sys
import numpy as np
from PIL import Image
COL = np.array([[246, 247, 249], [230, 180, 0], [47, 111, 219], [217, 58, 58], [242, 140, 40], [138, 79, 199], [46, 158, 79]], np.uint8)
D, O = sys.argv[1], sys.argv[2]
os.makedirs(f"{O}/f", exist_ok=True)
info = {}
for s in (0, 1):
    fs = sorted(((int(re.search(r"_t(\d+)_", p).group(1)), p) for p in glob.glob(f"{D}/frames/*_s{s}_t*_L2048.bin")))
    comp = {}
    for t, p in fs:
        x = np.fromfile(p, np.uint8).reshape(2048, 2048) & 7
        comp[t] = (np.bincount(x.ravel(), minlength=7)[:7] / x.size).round(5).tolist()
    ts = [t for t, _ in fs]
    # ~50 frames as evenly spread in log(step) as the saved frames allow
    arr = np.array(ts)
    pick = sorted({int(arr[np.abs(np.log(arr) - g).argmin()]) for g in np.linspace(0, np.log(ts[-1]), 50)} | {ts[-1]})
    for t in pick:
        x = np.fromfile(dict(fs)[t], np.uint8).reshape(2048, 2048) & 7
        b = x.reshape(1024, 2, 1024, 2).transpose(0, 2, 1, 3).reshape(1024, 1024, 4)
        cnt = np.stack([(b == v).sum(-1) for v in range(7)], -1); cnt[..., 0] //= 2
        Image.fromarray(COL[cnt.argmax(-1)]).save(f"{O}/f/s{s}_t{t}.png", optimize=True)
        Image.fromarray(COL[x[832:1216, 832:1216]]).save(f"{O}/f/s{s}_t{t}_crop.png", optimize=True)
    info[s] = dict(frames=pick, comp={str(t): comp[t] for t in ts})
    print("seed", s, len(pick), "frames; last comp", comp[ts[-1]])
json.dump(info, open(f"{O}/frames.json", "w"))
