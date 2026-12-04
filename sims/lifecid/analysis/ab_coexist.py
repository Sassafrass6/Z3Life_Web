"""Fixed-weight runs from random starts (dense alpha 0.70 map): longest unbroken stretch in
which yellow (A) and blue (B) coexist with little red family.
A bin is 'AB' if rho_A >= TH, rho_B >= TH and C+O < FO*(A+B) (bins are log-spaced in time).
usage: python ab_coexist.py out.json files..."""
import sys, json, numpy as np
out, files = sys.argv[1], sys.argv[2:]
TH, FO = 0.01, 0.25
seen = set(); runs = []
for fn in files:
    for line in open(fn):
        r = json.loads(line)
        if r.get('schedule'): continue
        key = (tuple(r['w']), r['seed'], r['L'])
        if key in seen: continue
        seen.add(key)
        st = np.array(r['tau_edges']) / r['alpha']
        g = lambda k: np.array([np.nan if x is None else x for x in r['rho_' + k]])
        A, B, C, O, P, G = (g(k) for k in 'ABCOPG')
        ok = (A >= TH) & (B >= TH) & ((C + O) < FO * (A + B))
        best, cur0, bi = 0.0, None, None
        for i in range(1, len(A)):
            if np.isnan(A[i]): break
            if ok[i]:
                if cur0 is None: cur0 = st[i - 1]
                if st[i] - cur0 > best: best, bi = st[i] - cur0, (cur0, st[i], i)
            else: cur0 = None
        last = max(i for i in range(1, len(A)) if not np.isnan(A[i]))
        rec = dict(w=r['w'], seed=r['seed'], L=r['L'], n_steps=r['n_steps'], T=best,
                   still=bool(ok[last]), end=[round(float(x), 4) for x in (A[last], B[last], C[last], O[last], P[last], G[last])])
        if bi: rec['span'] = [float(bi[0]), float(bi[1])]; rec['mid'] = [round(float(x[bi[2]]), 4) for x in (A, B, C, O, P, G)]
        runs.append(rec)
json.dump(runs, open(out, 'w'))
print('runs', len(runs), 'points', len({tuple(x['w']) for x in runs}))
for T in (500, 1000, 2000, 5000):
    s = [x for x in runs if x['T'] >= T]
    W = np.array([x['w'] for x in s]) if s else np.zeros((0, 3))
    print(f'clean A/B stretch >= {T:5d} steps: {len(s):5d} runs at {len({tuple(x["w"]) for x in s}):4d} points',
          ('w_C range %.2f-%.2f, w_A %.2f-%.2f' % (W[:, 2].min(), W[:, 2].max(), W[:, 0].min(), W[:, 0].max())) if s else '')
