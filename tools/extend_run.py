# Append a hand path (plus a long final stretch) to a finished traj_run.js run, so
# rerunning traj_run.js on it continues each seed from its final grid.
#   python tools/extend_run.py <rundir> <path.txt> <final_steps> [--jitter 0.15]
# Each path line "steps wA wB wC" gets steps * (1 + U(-j, j)), rounded, at least 1,
# drawn separately per seed (seeded by the seed number). The final stretch is not jittered.
import glob, json, os, random, sys
RUN, PATH, FINAL = sys.argv[1], sys.argv[2], int(sys.argv[3])
J = float(sys.argv[sys.argv.index('--jitter') + 1]) if '--jitter' in sys.argv else 0.15
rows = []
for line in open(PATH):
    t = line.split('#')[0].split()
    if t: n, a, b, c = int(t[0]), *map(float, t[1:4]); s = a + b + c; rows.append((n, [a / s, b / s, c / s]))
for d in sorted(glob.glob(os.path.join(RUN, 'seed[0-9]*'))):
    sch = json.load(open(os.path.join(d, 'schedule.json'))); ck = json.load(open(os.path.join(d, 'checkpoint.json')))
    cfg, alpha = sch['config'], sch['config']['alpha']
    rng = random.Random(1000 + sch['seed'])
    steps = [max(1, round(n * (1 + rng.uniform(-J, J)))) for n, _ in rows] + [FINAL]
    ws = [w for _, w in rows] + [rows[-1][1]]
    # the old last segment ends where the run actually stopped
    sch['ends'][-1] = ck['tau']; sch['durations'][-1] = ck['tau'] - (sch['ends'][-2] if len(sch['ends']) > 1 else 0)
    t = ck['tau']
    for n, w in zip(steps, ws):
        for _ in range(n): t += alpha      # same float sums as the runner's state.tau
        cfg['segments'].append({'w': w, 'steps': n}); sch['durations'].append(n * alpha); sch['ends'].append(t)
    cfg['snapEvery'] = 250
    lastStart = sch['ends'][-2]
    ck['nextSnap'] = lastStart                # first snapshot at the start of the final stretch
    json.dump(sch, open(os.path.join(d, 'schedule.json'), 'w'), indent=1)
    json.dump(ck, open(os.path.join(d, 'checkpoint.json'), 'w'))
    for f in glob.glob(os.path.join(d, '*_final.png')): os.rename(f, f.replace('_final.png', '_endpath1.png'))
    print(os.path.basename(d), 'from tau %.1f: path %d steps, then %d steps; ends at tau %.1f' % (ck['tau'], sum(steps) - FINAL, FINAL, t))
