"""Animated GIFs of the 2x2 crossover and Day & Night wall pinning, from the stored movie frames
(128 x 128 corner of the L = 256 board at 60 log-spaced times; see simulate_frames.py).

  movie_2x2.gif        alpha = 0.20 | 0.245 | 0.30
  movie_daynight.gif   alpha = 0.30 (walls pin) | 0.40 (walls keep moving)
  movie_life.gif       alpha = 0.10 (labyrinth) | 0.70 (active soup) | 0.94 (freezes)
  movie_highlife.gif   alpha = 0.94 | 0.96 seed 0 (survives) | 0.96 seed 1 (freezes at tau ~ 7900)
Run from this directory.
"""
import numpy as np
from PIL import Image, ImageDraw, ImageFont

SCALE, PAD, HEAD = 3, 16, 46
INK, INK2 = (25, 25, 25), (102, 102, 102)


def font(size):
    for name in ("DejaVuSans.ttf", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"):
        try:
            return ImageFont.truetype(name, size)
        except OSError:
            pass
    return ImageFont.load_default()


def fa(a):
    t = f"{a:.3f}".rstrip("0")
    return t + "0" * max(0, 4 - len(t))


def movie(npz, alphas, colors, title, out, labels, keys=None):
    d = np.load(npz)
    keys = keys or [f"a{a}" for a in alphas]
    n = min(len(d[f"{k}_movie_t"]) for k in keys)
    side = 128 * SCALE
    W = PAD + len(alphas) * (side + PAD)
    H = HEAD + side + 2 * PAD + 18
    f_big, f_small = font(15), font(13)
    frames = []
    for k in range(n):
        img = Image.new("RGB", (W, H), "white")
        dr = ImageDraw.Draw(img)
        dr.text((PAD, 6), title, fill=INK, font=f_big)
        for j, (a, key) in enumerate(zip(alphas, keys)):
            s = np.unpackbits(d[f"{key}_movie"][k])[: 128 * 128].reshape(128, 128)
            rgb = np.array(colors, dtype=np.uint8)[s]
            tile = Image.fromarray(rgb).resize((side, side), Image.NEAREST)
            x = PAD + j * (side + PAD)
            img.paste(tile, (x, HEAD))
            dr.rectangle([x - 1, HEAD - 1, x + side, HEAD + side], outline=(187, 187, 187))
            dr.text((x, HEAD - 20), f"α = {fa(a)}  {labels[j]}", fill=INK, font=f_small)
            t = d[f"{key}_movie_t"][k]
            dr.text((x, HEAD + side + 6), f"τ = {t:,.1f} updates per cell", fill=INK2, font=f_small)
        frames.append(img)
    durations = [140] * (len(frames) - 1) + [2500]
    frames[0].save(out, save_all=True, append_images=frames[1:], duration=durations, loop=0, optimize=True)
    print("saved", out, f"({len(frames)} frames)")


movie("frames_2x2.npz", [0.20, 0.245, 0.30], [(255, 255, 255), (74, 74, 74)],
      "2x2 (B36/S125): below, at and above the crossover", "movie_2x2.gif",
      ["(active soup)", "(crossover)", "(frozen debris)"])
movie("frames_daynight.npz", [0.30, 0.40], [(232, 232, 232), (122, 122, 122)],
      "Day & Night (B3678/S34678): pinned vs moving walls", "movie_daynight.gif",
      ["(walls pin)", "(walls keep moving)"])
movie("frames_life.npz", [0.10, 0.70, 0.94], [(255, 255, 255), (74, 74, 74)],
      "Conway's Life (B3/S23): labyrinth, active soup, frozen ash", "movie_life.gif",
      ["(labyrinth)", "(active soup)", "(freezes, > α_c)"])
movie("frames_highlife.npz", [0.94, 0.96, 0.96], [(255, 255, 255), (74, 74, 74)],
      "HighLife (B36/S23): just below and at α_c ≈ 0.961", "movie_highlife.gif",
      ["(active)", "seed 0 (survives)", "seed 1 (freezes)"], keys=["a0.94", "a0.96s0", "a0.96s1"])
