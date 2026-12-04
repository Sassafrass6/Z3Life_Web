"""Zero-field coarsening on traj_run snapshots: A vs B order field.
usage: python zero_field.py <seeddir> <switch_step>"""
import sys, glob, re, numpy as np
from PIL import Image
from scipy import ndimage as nd
d, sw = sys.argv[1], int(sys.argv[2])
def slen(phi):
    phi = phi - phi.mean(); S = np.abs(np.fft.fft2(phi))**2; S[0,0] = 0
    k = np.fft.fftfreq(phi.shape[0])*2*np.pi; K = np.hypot(k[:,None], k[None,:])
    return 2*np.pi*S.sum()/(S*K).sum()
for fn in sorted(glob.glob(d+'/snap_step*.png')):
    s = int(re.search(r'step(\d+)', fn).group(1))
    if s < sw: continue
    c = np.array(Image.open(fn)); n = np.bincount(c.ravel(), minlength=7)
    a = nd.uniform_filter((c==1).astype(float), 9, mode='wrap'); b = nd.uniform_filter((c==2).astype(float), 9, mode='wrap')
    phi = np.sign(a-b); m = phi > 0
    wall = np.mean(m!=np.roll(m,1,0)) + np.mean(m!=np.roll(m,1,1))
    la, na = nd.label(m); lb, nb = nd.label(~m)
    print(f"{s-sw:6d} A={n[1]:6d} B={n[2]:6d} other={n[3]+n[4]+n[5]+n[6]:5d} Afrac={m.mean():.3f} L_wall={2/wall if wall else 0:7.1f} L_S={slen(phi):6.1f} domains A/B={na}/{nb}")
