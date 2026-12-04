"""Phase classification of every saved frame of one traj_run.js trajectory, with phase outlines drawn on the frames.
  python analysis/traj_phases.py <seed dir> <out dir> [steps]   (steps: the snap_step*.png frames of traj_run_frames.js)
Each frame is classified (phases.rs, via lifecid classify) under the weights of the segment it was taken in.
Outlines: each connected region of active 8x8 blocks with the same dominant type (8-neighbour, wrapping; a lone
block unlike all its active neighbours joins their majority type), in that type's colour with a dark halo. Between
two gases the line takes the smaller region's colour. Everything not inside an active region is frozen."""
import glob, json, os, re, subprocess, sys
import numpy as np
from PIL import Image, ImageDraw
SD, OUT = sys.argv[1], sys.argv[2]
BIN = os.environ.get('BIN', './target-v74c/release/lifecid.exe')
os.makedirs(OUT, exist_ok=True); tmp = os.path.join(OUT, 'raw'); os.makedirs(tmp, exist_ok=True)
sch = json.load(open(os.path.join(SD, 'schedule.json'))); cfg = sch['config']; L = cfg['N']; ends = sch['ends']
segs = cfg['segments']
PAL = np.array([[246,247,249],[230,180,0],[47,111,219],[217,58,58],[242,140,40],[138,79,199],[46,158,79]], np.uint8)
LINE = {'A':(255,214,10),'B':(80,150,255),'C':(255,60,60),'O':(255,150,40),'P':(190,110,255),'G':(60,210,100)}
frames = []
STEPS = len(sys.argv) > 3 and sys.argv[3] == 'steps'   # use snap_step*.png (traj_run_frames.js) instead of snap_tau*.png
for f in sorted(glob.glob(os.path.join(SD, 'snap_step*.png' if STEPS else 'snap_tau*.png'))):
    b = os.path.basename(f)
    if STEPS:
        st = int(b[9:15]); tau = st * cfg['alpha']
        k = min(next((i for i, e in enumerate(ends) if tau < e - 1e-6), len(ends) - 1), len(segs) - 1)
        g = np.array(Image.open(f)).astype(np.uint8)
        rp = os.path.join(tmp, b[:-4] + '.bin'); g.tofile(rp)
        frames.append({'file': b, 'step': st, 'tau': round(tau, 1), 'seg': k + 1, 'w': segs[k]['w'], 'raw': rp, 'grid': g})
        continue
    tau = float(b[8:14])
    m = re.search(r'end_seg(\d+)', b)
    k = int(m.group(1)) - 1 if m else min(next((i for i, e in enumerate(ends) if tau < e), len(ends) - 1), len(segs) - 1)
    if 'final' in b: tau = ends[-1]; k = len(segs) - 1
    g = np.array(Image.open(f)).astype(np.uint8)
    rp = os.path.join(tmp, b[:-4] + '.bin'); g.tofile(rp)
    frames.append({'file': b, 'tau': round(tau, 1), 'seg': k + 1, 'w': segs[k]['w'], 'raw': rp, 'grid': g})
frames.sort(key=lambda x: (x.get('step', 0), x['tau'], x['seg']))
lst = os.path.join(tmp, 'list.txt')
open(lst, 'w').write(''.join(f"{x['raw']} {x['w'][0]} {x['w'][1]} {x['w'][2]}\n" for x in frames))
res = os.path.join(tmp, 'phases.jsonl')
subprocess.run([BIN, 'classify', '--rule', 'v7.4', '--alpha', str(cfg['alpha']), '--l', str(L), '--list', lst, '--out', res], check=True)
ph = {json.loads(l)['path']: json.loads(l) for l in open(res)}
S = 2  # pixels per cell in the output images
for i, x in enumerate(frames):
    p = ph[x['raw']]['phase']; nb = L // 8
    mp = np.array(list(p['map'])).reshape(nb, nb)
    img = Image.fromarray(PAL[x['grid']]).resize((L * S, L * S), Image.NEAREST); d = ImageDraw.Draw(img)
    bs = 8 * S
    act = np.char.isupper(mp)
    key = np.where(act, mp, '')
    # a lone active block whose type differs from all its active neighbours joins their majority type
    k2 = key.copy()
    for y in range(nb):
        for xx in range(nb):
            if not act[y, xx]: continue
            nbk = [key[(y + dy) % nb, (xx + dx) % nb] for dy in (-1, 0, 1) for dx in (-1, 0, 1) if (dy or dx) and act[(y + dy) % nb, (xx + dx) % nb]]
            if nbk and key[y, xx] not in nbk: k2[y, xx] = max(set(nbk), key=nbk.count)
    key = k2
    lab = -np.ones((nb, nb), int); regs = []
    for y0 in range(nb):
        for x0 in range(nb):
            if not act[y0, x0] or lab[y0, x0] >= 0: continue
            st = [(y0, x0)]; lab[y0, x0] = len(regs); n = 0
            while st:
                y, xx = st.pop(); n += 1
                for dy in (-1, 0, 1):
                    for dx in (-1, 0, 1):
                        yy, x2 = (y + dy) % nb, (xx + dx) % nb
                        if act[yy, x2] and lab[yy, x2] < 0 and key[yy, x2] == key[y0, x0]: lab[yy, x2] = len(regs); st.append((yy, x2))
            regs.append((key[y0, x0], n))
    edges = []
    for y in range(nb):
        for xx in range(nb):
            for dy, dx in ((0, 1), (1, 0)):
                yy, x2 = (y + dy) % nb, (xx + dx) % nb
                a, c = lab[y, xx], lab[yy, x2]
                if a == c or (a < 0 and c < 0): continue
                if a >= 0 and c >= 0: r = a if regs[a][1] <= regs[c][1] else c   # between two gases: the smaller one's colour
                else: r = a if a >= 0 else c
                if dx: seg = [((xx + 1) * bs, y * bs), ((xx + 1) * bs, (y + 1) * bs)]
                else: seg = [(xx * bs, (y + 1) * bs), ((xx + 1) * bs, (y + 1) * bs)]
                edges.append((seg, LINE[regs[r][0]]))
    for seg, col in edges: d.line(seg, fill=(20, 22, 24), width=7)
    for seg, col in edges: d.line(seg, fill=col, width=3)
    x['regions'] = len(regs)
    img.save(os.path.join(OUT, f'f{i:02d}.png'), optimize=True)
    comp = [int((x['grid'] == t).sum()) / L / L for t in range(1, 7)]
    x.update({'img': f'f{i:02d}.png', 'label': p['label'], 'kind': p['kind'], 'active': round(p['active_frac'], 4),
              'enclosed': p['enclosed'], 'chi': round(p['unstable_frac'], 4), 'flicker': round(p.get('flicker_frac', 0), 4),
              'rho': [round(c, 4) for c in comp], 'gases': p['active_phase_blocks']})
    for k in ('raw', 'grid'): x.pop(k)
json.dump({'seed': sch['seed'], 'gridSeed': sch.get('gridSeed'), 'alpha': cfg['alpha'], 'N': L, 'segments': segs, 'ends': ends, 'frames': frames},
          open(os.path.join(OUT, 'data.json'), 'w'), separators=(',', ':'))
for x in frames: print(f"{x['tau']:7.1f} seg{x['seg']:2d} active {x['active']:.2f}  {x['label']}")
