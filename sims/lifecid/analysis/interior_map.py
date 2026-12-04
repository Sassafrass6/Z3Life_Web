"""Interior phase map of the v7.4 weight triangle (alpha 0.70, L = 256) from the dense runs.

Each run's final frame carries a block-classifier label (phase.label), e.g. 'static[O+C]',
'active[A] enclosed in static[G+O+A]', 'active[B] with static[B]'. The latest record of a
run wins: stage 2 (seeds070_s2, to 80k steps) over stage 1 (seeds070_s1/_s1b, 25k steps);
grid points not in the 16-seed set fall back to the 2-seed 4000-step map (dense070).
Labels are folded into a few classes; each point gets its modal class and its share.

usage: python interior_map.py [--png out.png] [--svgimg out.png] [--json out.json]
"""
import sys, json, re, collections
import numpy as np

STAGES = ['runs/v74/dense070.jsonl', 'runs/v74/seeds070_s1.jsonl', 'runs/v74/seeds070_s1b.jsonl', 'runs/v74/seeds070_s2.jsonl']

# class -> (colour, legend text, hatch?)   order = legend order
CLASSES = {
    'A gas':          ('#e6b400', 'A gas (alone)'),
    'B gas':          ('#2f6fdb', 'B gas / B+P liquid (alone)'),
    'C gas':          ('#d93a3a', 'C gas (alone)'),
    'A caged':        ('#f3dc7a', 'A gas caged in product walls'),
    'B caged':        ('#9fbcf0', 'B gas caged in P+B walls'),
    'C caged':        ('#f0a0a0', 'C gas caged in O+C walls'),
    'gas+islands':    ('#c9c3b0', 'gas with open crystal islands'),
    'two gases':      ('#7f8c8d', 'two gases'),
    'O+C crystal':    ('#f28c28', 'O+C crystal'),
    'P+B crystal':    ('#8a4fc7', 'P+B crystal'),
    'G crystal':      ('#2e9e4f', 'G (+A) crystal'),
    'O+G crystal':    ('#8a6d1f', 'O+G (+C/A) crystal'),
    'mixed crystal':  ('#4a4a4a', 'crystal with three products'),
}


def fold(label):
    """Map a block-classifier label to one class."""
    sets = re.findall(r'\[([^\]]*)\]', label)
    act = sets[0] if label.startswith('active') else None
    stat = sets[-1] if 'static' in label else ''
    st = set(x.strip() for x in stat.split('+') if x.strip())
    prods = st & {'O', 'P', 'G'}
    if act is None:                                     # fully static
        if len(prods) >= 3: return 'mixed crystal'
        if prods == {'O'}: return 'O+C crystal'
        if prods == {'P'}: return 'P+B crystal'
        if prods == {'G'}: return 'G crystal'
        if prods == {'O', 'G'}: return 'O+G crystal'
        if prods: return 'mixed crystal'
        return {'A': 'A gas', 'B': 'B gas', 'C': 'C gas'}.get(next(iter(st), ''), 'mixed crystal')
    gases = [x.strip() for x in act.split('|')]
    fam = {'A': 'A', 'G': 'A', 'B': 'B', 'P': 'B', 'C': 'C', 'O': 'C'}
    fams = {fam.get(g, g) for g in gases}
    if len(fams) > 1: return 'two gases'
    f = next(iter(fams))
    own = {'A': {'A', 'G'}, 'B': {'B', 'P'}, 'C': {'C', 'O'}}[f]
    if 'enclosed' in label: return f + ' caged'
    if not prods or st <= own and f == 'B': return f + ' gas'
    return 'gas+islands'


def load():
    last = {}
    for fn in STAGES:
        try: fh = open(fn)
        except FileNotFoundError: continue
        for line in fh:
            r = json.loads(line)
            if r.get('schedule') or r['L'] != 256: continue
            key = (tuple(round(x, 4) for x in r['w']), r['seed'], fn.endswith('dense070.jsonl'))
            lab = r['phase']['label']
            if r.get('caged') and 'enclosed' not in lab: lab = lab.replace(' with ', ' enclosed in ')
            last[key] = (lab, r['n_steps'])
    pts = collections.defaultdict(list); dense = collections.defaultdict(list)
    for (w, s, isd), (lab, n) in last.items():
        (dense if isd else pts)[w].append(fold(lab))
    for w, v in dense.items():
        if w not in pts: pts[w] = v
    return pts


def main():
    pts = load()
    rows = []
    tot = collections.Counter()
    for w, v in pts.items():
        c = collections.Counter(v); k, n = c.most_common(1)[0]
        rows.append((w, k, n / len(v), len(v), dict(c))); tot[k] += min(w) > 0
    print('points', len(rows), 'runs', sum(r[3] for r in rows))
    for k in CLASSES: print(f'  {k:14s} modal at {tot[k]:5d} points')
    interior = [r for r in rows if min(r[0]) > 0]
    print('interior points', len(interior), ' with modal share < 0.5:', sum(r[2] < 0.5 for r in interior))
    if '--json' in sys.argv:
        json.dump([[*r[0], r[1], round(r[2], 3), r[3], r[4]] for r in rows], open(sys.argv[sys.argv.index('--json') + 1], 'w'))
    if '--png' in sys.argv or '--svgimg' in sys.argv:
        import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
        from matplotlib.patches import Polygon
        # barycentric -> page coordinates (A (590,125), B (160,630), C (1020,630))
        PA, PB, PC = np.array([590, 125.]), np.array([160, 630.]), np.array([1020, 630.])
        def P(w): return w[0] * PA + w[1] * PB + w[2] * PC
        h = 0.01   # grid spacing of the 100-division map; draw each point as a small hexagon
        hexo = [np.array([np.cos(t), np.sin(t)]) for t in np.arange(6) * np.pi / 3 + np.pi / 6]
        rad = 860 * h / np.sqrt(3) * 1.02
        def draw(ax):
            for w, k, sh, n, _ in rows:
                if min(w) == 0: continue   # edges are drawn from the edge scans
                col = CLASSES[k][0]
                c = P(w); poly = [c + rad * v for v in hexo]
                ax.add_patch(Polygon(poly, closed=True, facecolor=col, edgecolor='none', alpha=0.35 + 0.65 * min(1, max(0, (sh - 0.3) / 0.7))))
            ax.add_patch(Polygon([PA, PB, PC], closed=True, fill=False, edgecolor='none'))
        if '--svgimg' in sys.argv:   # transparent image exactly covering the page triangle's bounding box
            out = sys.argv[sys.argv.index('--svgimg') + 1]
            fig = plt.figure(figsize=(8.6, 5.05), dpi=200); ax = fig.add_axes([0, 0, 1, 1])
            draw(ax); ax.set_xlim(160, 1020); ax.set_ylim(630, 125); ax.axis('off')
            clip = Polygon([PA, PB, PC], closed=True, transform=ax.transData)
            for p in ax.patches: p.set_clip_path(clip)
            fig.savefig(out, transparent=True); plt.close(fig)
        if '--png' in sys.argv:      # standalone figure with legend
            out = sys.argv[sys.argv.index('--png') + 1]
            fig = plt.figure(figsize=(11, 6.2), dpi=170); ax = fig.add_axes([0.0, 0.02, 0.66, 0.96])
            draw(ax)
            clip = Polygon([PA, PB, PC], closed=True, transform=ax.transData)
            for p in ax.patches: p.set_clip_path(clip)
            ax.plot(*np.array([PA, PB, PC, PA]).T, color='#222', lw=0.8)
            for p, t, ha, dy in [(PA, 'A  (1,0,0)', 'center', -14), (PB, 'B  (0,1,0)', 'right', 18), (PC, 'C  (0,0,1)', 'left', 18)]:
                ax.text(p[0] + (-8 if ha == 'right' else 8 if ha == 'left' else 0), p[1] + dy, t, ha=ha, va='center', fontsize=11)
            ax.set_xlim(100, 1080); ax.set_ylim(665, 95); ax.set_aspect('equal'); ax.axis('off')
            lx = fig.add_axes([0.66, 0.05, 0.33, 0.9]); lx.axis('off')
            used = [k for k in CLASSES if tot[k]]
            for i, k in enumerate(used):
                y = 1 - i / max(len(used), 12) * 0.92
                lx.add_patch(plt.Rectangle((0, y - 0.025), 0.07, 0.05, color=CLASSES[k][0], transform=lx.transAxes))
                lx.text(0.1, y, f'{CLASSES[k][1]}  ({tot[k]})', va='center', fontsize=10, transform=lx.transAxes)
            lx.text(0, 1 - len(used) / max(len(used), 12) * 0.92 - 0.02, 'Colour: most common final state over the seeds\n(paler = less than ~65% of seeds agree).\nNumbers: interior grid points where the class is modal.', va='top', fontsize=9, color='#444', transform=lx.transAxes)
            fig.savefig(out); plt.close(fig)


if __name__ == '__main__':
    main()
