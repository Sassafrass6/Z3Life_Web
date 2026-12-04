# Convert a traj_run.js run folder into the data.json + frame-strip format of the
# schedule pages (sims/lifecid/viz/v74sched*), for the combined trajectory page.
#   python tools/page_from_runner.py <rundir> <outdir>
import csv, glob, json, os, sys
import numpy as np
from PIL import Image
RUN, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
PAL = [[246,247,249],[230,180,0],[47,111,219],[217,58,58],[242,140,40],[138,79,199],[46,158,79]]   # page palette, by cell value
# cell values: 0 empty, 1 A, 2 B, 3 C, 4 O, 5 P, 6 G; page order T = A B C O P G
T, COLS = ['A','B','C','O','P','G'], ['A','B','C','O','P','G']
def outcome_short(co):
    if co < 0.03: return 'O+C nearly gone'
    if co < 0.12: return 'O+C islands regrowing'
    return 'Large O+C crystals regrowing'
OUTCOME = lambda fin: outcome_short(fin[2] + fin[3])
if '--classes' in sys.argv:   # custom grouping: a python lambda of the final densities [A, B, C, O, P, G]
    OUTCOME = eval(sys.argv[sys.argv.index('--classes') + 1])
runs = []
FRAMES = sys.argv[sys.argv.index('--frames') + 1].split(',') if '--frames' in sys.argv else None
for d in sorted(glob.glob(os.path.join(RUN, 'seed[0-9]*'))):
    if not glob.glob(os.path.join(d, '*_final.png')): continue   # still running
    sch = json.load(open(os.path.join(d, 'schedule.json')))
    s, ends, NN = sch['seed'], sch['ends'], sch['config']['N'] ** 2
    R = list(csv.DictReader(open(os.path.join(d, 'series.csv'))))
    pick = lambda pat: sorted(glob.glob(os.path.join(d, pat)))
    reg = [f for f in pick('snap_tau*.png') if '_' not in os.path.basename(f)[8:-4]]
    tauf = lambda f: float(os.path.basename(f)[8:14])
    if FRAMES:   # e.g. start,seg1,seg12,+1000,final: segment ends and offsets into the last segment
        last = [f for f in reg if tauf(f) >= ends[-2] - 1] if len(ends) > 1 else reg
        near = lambda t: min(last, key=lambda f: abs(tauf(f) - t))
        files = [pick('*_start.png')[0] if k == 'start' else pick('*_final.png')[0] if k == 'final' else
                 pick(f'*_end_{k.replace("seg", "seg")}.png')[0] if k.startswith('seg') else near(ends[-2] + float(k)) for k in FRAMES]
    elif pick('*_endpath1.png'):   # extended run (tools/extend_run.py): first path, second path, then the long final stretch
        k = len(ends) - 1   # the final stretch starts at ends[k-1]
        last = [f for f in reg if tauf(f) >= ends[k - 1] - 1]
        near = lambda t: min(last, key=lambda f: abs(tauf(f) - t))
        files = [pick('*_start.png')[0], pick('*_endpath1.png')[0], pick(f'*_end_seg{k}.png')[0],
                 *[near(ends[k - 1] + dt) for dt in (500, 2000, 8000, 16000)], pick('*_final.png')[0]]
    else:
        files = [pick('*_start.png')[0], pick('*_end_seg1.png')[0], pick('*_end_seg2.png')[0], reg[2], reg[4], reg[6], pick('*_final.png')[0]]
    taus = [tauf(f) for f in files]
    taus[-1] = float(R[-1]['tau'])
    grids = [np.array(Image.open(f)) for f in files]
    strip = Image.fromarray(np.concatenate(grids, axis=1).astype(np.uint8), 'P')
    strip.putpalette(sum(PAL, []))
    strip.save(os.path.join(OUT, f'q{s}.png'), optimize=True)
    def rho_of(g): c = np.bincount(g.ravel(), minlength=7) / NN; return [round(float(c[k]), 4) for k in (1, 2, 3, 4, 5, 6)]
    def frozen_at(t):
        r = min(R, key=lambda r: abs(float(r['tau']) - t)); return round(float(r['frozen']), 3)
    L = R[-1]; fin = [int(L[k]) / NN for k in COLS]
    ser = [r for r in R if float(r['tau']) > 0]
    if len(ser) > 500:   # thin long series to about 400 log-spaced points
        idx = sorted(set(np.unique(np.geomspace(1, len(ser), 400).astype(int) - 1)))
        ser = [ser[i] for i in idx]
    runs.append({
        'seed': s, 'outcome': OUTCOME(fin), 'label': '', 'stop_tau': None, 'switch_tau': None,
        'switches': [round(e, 1) for e in ends[:-1]],
        'frames': [{'step': None, 'tau': round(t, 1), 'rho': rho_of(g), 'rho_b': None, 'frozen': frozen_at(t)} for t, g in zip(taus, grids)],
        'final': [round(x, 4) for x in fin],
        'series': {'tau': [float(r['tau']) for r in ser], **{k: [round(int(r[k]) / NN, 4) for r in ser] for k in COLS}},
    })
cfg = runs and sch['config']
json.dump({'q': runs, 'c': [], 'meta': {'alpha': cfg['alpha'], 'L': cfg['N'], 'w': [g['w'] for g in cfg['segments']]}},
          open(os.path.join(OUT, 'data.json'), 'w'), separators=(',', ':'))
print('ok', len(runs), 'runs,', sum(os.path.getsize(f) for f in glob.glob(OUT + '/*')) // 1024, 'KB')
