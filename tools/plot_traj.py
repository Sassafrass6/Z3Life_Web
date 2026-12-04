# Plot the v7.4 trajectory runs: family densities and frozen fraction vs tau, all seeds.
import csv, json, glob, os, sys, numpy as np, matplotlib
os.chdir(sys.argv[1])   # the run folder, e.g. runs/traj_v74
matplotlib.use('Agg')
import matplotlib.pyplot as plt
_C = json.load(open('seed01/schedule.json'))['config']
NN = _C['N'] ** 2
FAM = [('A + G', ('A', 'G'), '#8c9600'), ('B + P', ('B', 'P'), '#2f6fdb'), ('C + O', ('C', 'O'), '#f22828')]
INK, MUTED, GRID = '#1d232b', '#6b7380', '#e3e6ea'
runs = []
SEEDS = sorted(int(d[4:]) for d in glob.glob('seed[0-9]*'))
NS = len(SEEDS)
for s in SEEDS:
    d = f'seed{s:02d}'
    R = list(csv.DictReader(open(d + '/series.csv')))
    sch = json.load(open(d + '/schedule.json'))
    t = np.array([float(r['tau']) for r in R])
    fam = [np.array([sum(int(r[k]) for k in ks) for r in R]) / NN for _, ks, _ in FAM]
    fz = np.array([float(r['frozen']) for r in R])
    runs.append((t, fam, fz, sch['ends']))
ends = np.mean([r[3] for r in runs], axis=0)
grid = np.unique(np.concatenate([np.arange(1, 100, 1), np.geomspace(100, ends[-1], 600)]))
interp = lambda t, y: np.interp(grid, t, y)

CFG = json.load(open('seed01/schedule.json'))['config']
fmtw = lambda w: '(' + ', '.join(f'{x:.2f}'.lstrip('0') for x in w) + ')'
NPATH = sum('steps' in g for g in CFG['segments'])   # leading hand-path segments
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 7.5), sharex=True, gridspec_kw={'height_ratios': [3, 1.6], 'hspace': 0.08})
for ax in (ax1, ax2):
    ax.set_xscale('log'); ax.set_xlim(1, ends[-1] * 1.05)
    ax.grid(True, which='major', color=GRID, lw=0.8); ax.set_axisbelow(True)
    for sp in ('top', 'right'): ax.spines[sp].set_visible(False)
    for sp in ('left', 'bottom'): ax.spines[sp].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelcolor=INK)
    for e in ends[NPATH - 1 if NPATH else 0:-1]: ax.axvline(e, color=MUTED, lw=1, ls=(0, (3, 3)))   # inside a hand path: no lines
for (name, _, col), k in zip(FAM, range(3)):
    for t, fam, fz, _ in runs: ax1.plot(np.maximum(t, 1), fam[k], color=col, lw=0.6, alpha=0.3)
    mean = np.mean([interp(t, fam[k]) for t, fam, fz, _ in runs], axis=0)
    ax1.plot(grid, mean, color=col, lw=2, label=name)
for t, fam, fz, _ in runs: ax2.plot(np.maximum(t, 1), fz, color=INK, lw=0.6, alpha=0.25)
ax2.plot(grid, np.mean([interp(t, fz) for t, fam, fz, _ in runs], axis=0), color=INK, lw=2)
# direct labels on the mean lines at the far right
# direct labels at each family's final mean, spread apart so they don't overlap
fin = sorted(((np.mean([fam[k][-1] for t, fam, fz, _ in runs]), FAM[k][0]) for k in range(3)))
lab_y, prev = {}, -1
for y, name in fin: prev = max(y, prev + 0.03); lab_y[name] = prev
for name, _, col in FAM: ax1.text(ends[-1] * 1.07, lab_y[name], name, color=INK, va='center', fontsize=10)

ax1.set_ylabel('density (fraction of grid)', color=INK); ax1.set_ylim(0, 0.5)
ax2.set_ylabel('frozen fraction\nof live cells', color=INK); ax2.set_ylim(0, 1)
ax2.set_xlabel('τ (updates per cell), log scale', color=INK)


timed = [(i, g) for i, g in enumerate(CFG['segments']) if 'steps' not in g]
segs = [(i, fmtw(g['w']) + chr(10) + (f"{g['base']} ± {g['jitter']} τ" if g['jitter'] else f"{g['base']:,} τ".replace(',', ' '))) for i, g in timed]
if NPATH: segs.insert(0, (None, f"hand path{chr(10)}{sum(g['steps'] for g in CFG['segments'][:NPATH])} steps"))
bounds = [1, *ends]
for i, lab in segs:
    # label at the (log) middle of its segment; the hand path spans tau 1 .. its end
    x = np.sqrt(max(1.5, ends[NPATH - 1])) if i is None else np.sqrt(max(1, bounds[i]) * bounds[i + 1])
    ax1.text(x, 0.505, lab, ha='center', va='bottom', fontsize=9, color=INK)
leg = ax1.legend(loc='upper left', bbox_to_anchor=(0.0, 0.93), frameon=False, fontsize=10)
fig.suptitle(f'TriLife {os.path.basename(os.getcwd())}: family densities, {NS} seeds (thin) and mean (thick)', color=INK, fontsize=13, y=0.995)
fig.text(0.01, 0.005, f"{CFG['N']} × {CFG['N']}, α = {CFG['alpha']}, δ = {CFG['decay']}. Dashed lines: mean segment boundaries (each seed draws its own). Weights are (w_A, w_B, w_C).", fontsize=8.5, color=MUTED)
fig.savefig('trajectory.png', dpi=130, bbox_inches='tight')

# Snapshot sheet: seed 1 through the schedule, then every seed's final grid
import matplotlib.image as mpimg
def pick(seed, pat):
    f = sorted(glob.glob(f'seed{seed:02d}/{pat}')); return f[0] if f else None
s1 = sorted(glob.glob('seed01/snap_tau*.png'))
reg = [f for f in s1 if '_' not in f.split('snap_tau')[1].replace('.png', '')]
# start, end of the hand path (if any), end of each timed segment but the last, ~1000 tau into the last, final
nseg = len(CFG['segments'])
row1 = [('start', pick(1, '*_start.png'))]
if NPATH: row1.append(('end of hand path', pick(1, f'*_end_seg{NPATH}.png')))
row1 += [(f'end seg {k + 1}', pick(1, f'*_end_seg{k + 1}.png')) for k in range(NPATH, nseg - 1)]
if len(reg) > 4: row1.append(('last seg + 1000 τ' if CFG['snapEvery'] == 250 else 'last seg, 5th frame', reg[4]))
row1.append(('final', pick(1, '*_final.png')))
row1 = [r for r in row1 if r[1]][-6:] if len(row1) > 6 else row1
FROWS = -(-NS // 6)
fig, axs = plt.subplots(1 + FROWS, 6, figsize=(15, 2.9 * (1 + FROWS)))
for ax, (lab, f) in zip(axs[0], row1):
    ax.imshow(mpimg.imread(f), interpolation='nearest'); ax.set_title(f'seed 1, {lab}\n{f.split("snap_tau")[1][:6].lstrip("0") or "0"} τ', fontsize=9, color=INK)
for k, ax in enumerate([a for row in axs[1:] for a in row]):
    if k < NS:
        ax.imshow(mpimg.imread(pick(SEEDS[k], '*_final.png')), interpolation='nearest'); ax.set_title(f'seed {SEEDS[k]}, final', fontsize=9, color=INK)
for ax in axs.flat: ax.set_xticks([]); ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()] if not ax.images else None
fig.suptitle(f'TriLife {os.path.basename(os.getcwd())}: seed 1 through the schedule (top), final grids of all {NS} seeds (below)', color=INK, fontsize=12)
fig.tight_layout(); fig.savefig('snapshots.png', dpi=110)
