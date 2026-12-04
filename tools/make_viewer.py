# Writes frames.js: the list of snapshots per seed, for viewer.html
import glob, json, re, os, sys, shutil
os.chdir(sys.argv[1])   # the run folder
shutil.copy(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'viewer.html'), 'viewer.html')

out = {}
for s in range(1, 11):
    d = f'seed{s:02d}'
    sch = json.load(open(d + '/schedule.json')); ends = sch['ends']
    W = ['(' + ', '.join(f'{x:.3g}' for x in g['w']) + ')' for g in sch['config']['segments']]
    fr = []
    for f in sorted(glob.glob(d + '/snap_tau*.png')):
        m = re.search(r'snap_tau(\d+)(.*)\.png', f); tau = int(m.group(1)); tag = m.group(2)
        seg = int(tag[-1]) - 1 if tag.startswith('_end_seg') else next((k for k, e in enumerate(ends) if tau < e - 0.5), 3)
        if tag == '_final': seg = 3
        fr.append({'f': f.replace(chr(92), '/'), 'tau': tau, 'seg': seg, 'w': W[seg], 'tag': tag.strip('_').replace('_', ' ')})
    fr.sort(key=lambda x: (x['tau'], x['tag'] != 'start'))
    out[s] = fr
open('frames.js', 'w').write('const FRAMES = ' + json.dumps(out) + ';\n')
print(sum(len(v) for v in out.values()), 'frames')
