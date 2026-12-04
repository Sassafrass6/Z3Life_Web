"""Example images for the structures catalogue page (viz/structures)."""
import glob, numpy as np, os
from PIL import Image
from scipy import ndimage
PAL = np.array([[246,247,249],[230,180,0],[47,111,219],[217,58,58],[242,140,40],[138,79,199],[46,158,79]], np.uint8)
OUT = 'viz/structures'; os.makedirs(OUT, exist_ok=True)
F = 'D:/TriLife/frames'
CORE = 'C:/Users/sassa/AppData/Local/Temp/claude/61478a36b26b087e/2178ce46-ab84-4933-b286-680865a12be3/scratchpad/core'
def s70(w, s): return f'{F}/v74_seeds070_s1/v7.4_a0.700_w{w[0]:.4f}_{w[1]:.4f}_{w[2]:.4f}_s{s}_t25001_L256.bin'
def q(d, s, t, w): return glob.glob(f'{F}/{d}/*_w{w}_*_s{s}_t{t}_L256.bin')[0]
W0 = '0.3660'; W1 = '0.2930'
def load(f): return np.fromfile(f, np.uint8).reshape(256, 256)
def crop(g, cy, cx, n):
    return np.roll(np.roll(g, n // 2 - cy, 0), n // 2 - cx, 1)[:n, :n]
def centre_of(g, types, near=None):
    m = np.isin(g, types)
    if near is not None:
        m &= ndimage.binary_dilation(np.isin(g, near), iterations=3)
    lab, n = ndimage.label(ndimage.binary_closing(m, iterations=2))
    k = np.argmax(np.bincount(lab.ravel())[1:]) + 1
    ys, xs = np.nonzero(lab == k); return int(ys.mean()), int(xs.mean())
def save(name, g, n=None, at=None):
    if n: g = crop(g, *at, n)
    Image.fromarray(PAL[g]).resize((512, 512), Image.NEAREST).save(f'{OUT}/{name}.png', optimize=True)
S = {
 'ag_islands': (s70((0.39, 0.34, 0.27), 2), None),
 'ag_cage': (s70((0.33, 0.04, 0.63), 17), None),
 'a_og_cage': (q('v74_sched059', 0, 51720, W1), None),
 'b_pb_cage': (s70((0.53, 0.05, 0.42), 5), None),
 'b_p_traces': (s70((0.17, 0.83, 0.0), 4), None),
 'c_oc_cage': (s70((0.24, 0.59, 0.17), 7), None),
 'c_vs_g': (s70((0.61, 0.11, 0.28), 11), ('crop', 128, [3], [6])),
 'c_pure': (q('v74_quench059', 3, 50000, W0), None),
 'a_in_c': (s70((0.38, 0.36, 0.26), 5), None),
 'two_gases': (s70((0.47, 0.01, 0.52), 4), None),
 'c_droplet': (q('v74_sched059', 13, 2481, W1), ('at', 112, (118, 141))),
 'oc_crystal': (q('v74_quench059_control', 0, 300, W0.replace('0.3660', '0.2300')), None) if False else (glob.glob(f'{F}/v74_quench059_control/*_s0_t300_L256.bin')[0], None),
 'ogc_crystal': (glob.glob(f'{F}/v74_sched059_control/*_s0_t51720_L256.bin')[0], None),
 'six_crystal': (glob.glob(f'{F}/v74_sched059b_control/*_s16_t51720_L256.bin')[0], None),
 'b_returns': (glob.glob(f'{F}/v74_sched059b/*_s23_t51720_L256.bin')[0], None),
 'core_gas': (glob.glob(f'{CORE}/*_t3371_L256.bin')[0], None),
 'a_gas059': (q('v74_quench059', 3, 1618, W0), None),
 'front_before': (q('v74_quench059', 8, 25176, W0), None),
 'front_after': (q('v74_quench059', 8, 50000, W0), None),
}
for name, (f, c) in S.items():
    g = load(f)
    if c is None: save(name, g)
    elif c[0] == 'at': save(name, g, c[1], c[2])
    else: save(name, g, c[1], centre_of(g, c[2], c[3]))
    print(name, os.path.basename(f))
