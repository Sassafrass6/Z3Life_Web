"""Build a weight-schedule page's data: per-run frame strips (PNG) and data.json.
usage: python analysis/v74_quench_page.py [quench|sched]"""
import json, glob, re, os, sys
import numpy as np
from PIL import Image
PAL = np.array([[246,247,249],[230,180,0],[47,111,219],[217,58,58],[242,140,40],[138,79,199],[46,158,79]], np.uint8)
EXP = sys.argv[1] if len(sys.argv) > 1 else 'quench'
def out_quench(r, tag):
    if r['mono_step']: return 'C gas only' if r['final_rho'][2] > 0 else 'one species'
    if r['settled_step'] or r['absorbed_step']: return 'frozen O+C crystal'
    if r['final_rho'][5] > 0.01: return 'A gas in G walls'
    return 'A and C still mixing'
def out_sched(r, tag):
    af = (r.get('phase') or {}).get('active_frac', 0)
    if af >= 0.1: return 'A gas in O+G walls'
    return 'O+G+C crystal' + (' with small A pockets' if af > 0.005 else '')
def out_schedb(r, tag):
    af = (r.get('phase') or {}).get('active_frac', 0)
    if tag == 'c': return 'six-type crystal (control)'
    if r['mono_step']: return 'C gas only'
    if af >= 0.1: return 'A gas in O+G walls'
    return 'B returns, all freeze'
CFG = {
 'quench': dict(out='viz/v74quench', outcome=out_quench, meta={'w0': [0.366, 0.456, 0.178], 'w1': [0.23, 0.52, 0.25], 'cap_steps': 50000},
   sets=[('q', 'runs/v74/quench059.jsonl', 'D:/TriLife/frames/v74_quench059', [26,52,104,207,410,815,1618,3214,6383,12676,25176,50000]),
         ('c', 'runs/v74/quench059_control.jsonl', 'D:/TriLife/frames/v74_quench059_control', [26,52,104,207,300])]),
 'schedb': dict(out='viz/v74schedb', outcome=out_schedb, meta={'w': [[0.293, 0.484, 0.223], [0.322, 0.587, 0.091], [1/3, 1/3, 1/3]], 'cap_steps': 51720},
   sets=[(t, f'runs/v74/sched059b{x}.jsonl', f'D:/TriLife/frames/v74_sched059b{x}', [19,35,65,119,219,401,736,1352,2481,4555,8361,15349,28175,51720]) for t, x in (('q', ''), ('c', '_control'))]),
 'sched': dict(out='viz/v74sched', outcome=out_sched, meta={'w': [[0.293, 0.484, 0.223], [0.322, 0.587, 0.091], [0.249, 0.472, 0.279]], 'cap_steps': 51720},
   sets=[(t, f'runs/v74/sched059{x}.jsonl', f'D:/TriLife/frames/v74_sched059{x}', [19,35,65,119,219,401,736,1352,2481,4555,8361,15349,28175,51720]) for t, x in (('q', ''), ('c', '_control'))]),
}[EXP]
OUT = CFG['out']; SETS = CFG['sets']
os.makedirs(OUT, exist_ok=True)
T = ['A','B','C','O','P','G']
data = {}
for tag, jf, fd, steps in SETS:
    runs = []
    for r in sorted(map(json.loads, open(jf)), key=lambda r: r['seed']):
        s = r['seed']; a = r['alpha_eff']
        imgs = []; have = []
        for st in steps:
            fs = glob.glob(f'{fd}/*_s{s}_t{st}_L256.bin')
            if not fs: continue
            g = np.fromfile(fs[0], dtype=np.uint8).reshape(256, 256)
            imgs.append(PAL[g]); have.append(st)
        Image.fromarray(np.concatenate(imgs, axis=1)).save(f'{OUT}/{tag}{s}.png', optimize=True)
        fr = {f['t']: f for f in r['frames']}
        outcome = CFG['outcome'](r, tag)
        stop = r['mono_step'] or r['settled_step'] or r['absorbed_step']
        runs.append({
            'seed': s, 'outcome': outcome, 'label': (r.get('phase') or {}).get('label', ''),
            'stop_tau': round(a * stop, 1) if stop else None,
            'switch_tau': round(r['switch']['tau'], 1) if r.get('switch') else None,
            'switches': [round(r['switch']['tau'], 1)] if r.get('switch') else [round(x['tau'], 1) for x in (r.get('schedule') or {}).get('switches', [])],
            'frames': [{'step': st, 'tau': round(a * st, 1), 'rho': [round(x, 4) for x in fr[st]['rho']] if st in fr else None,
                        'rho_b': round(fr[st].get('rho_b', 0), 3) if st in fr else None} for st in have],
            'final': [round(x, 4) for x in r['final_rho']],
            'series': {'tau': [round((e0 * e1) ** .5, 2) for e0, e1 in zip(r['tau_edges'][:-1], r['tau_edges'][1:])],
                       **{t: [None if v is None else round(v, 4) for v in r['rho_' + t]] for t in T}},
        })
    data[tag] = runs
data['meta'] = {'alpha': 0.59, 'L': 256, **CFG['meta']}
json.dump(data, open(f'{OUT}/data.json', 'w'), separators=(',', ':'))
print('ok', sum(os.path.getsize(f) for f in glob.glob(OUT + '/*')) // 1024, 'KB')
