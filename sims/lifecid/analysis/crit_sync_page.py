"""Compact page data + shots for the synchronous criticality page (viz/critsync).
usage: python crit_sync_page.py   (reads viz/critsync/data.json from crit_sync.py and the final frames)"""
import glob, json, re, os
import numpy as np
from scipy import ndimage as nd
import sys
D = sys.argv[1] if len(sys.argv) > 1 else "D:/TriLife/runs/crit/sync"
OD = sys.argv[2] if len(sys.argv) > 2 else "viz/critsync"
ALPHA = sys.argv[3] if len(sys.argv) > 3 else "1"
full = json.load(open(f"{OD}/data.json"))
rng = np.random.default_rng(1)
E = np.ones((3, 3), int)
tidx = np.unique(np.round(np.geomspace(1, 4999, 70)).astype(int))
out = dict(t=(tidx * 10).tolist(), act={}, T={}, ends={}, clus={}, corr={}, null={})
def cat(lab):
    if re.fullmatch(r"(active\[C\] (enclosed in|with) )?static\[C\]", lab) or lab == "active[C]": return "C ash"
    if lab == "static[G]": return "G crystal"
    if lab.startswith("static[G+O") or lab.startswith("static[O+G"): return "G+O crystal"
    if lab == "static[empty]": return "empty"
    return "other"
for key, a in full["act"].items():
    out["act"][key] = [round(a[i], 6) for i in tidx]
    out["T"][key] = full["T"][key]
    e = {}
    for lab, n in full["ends"][key].items():
        e[cat(lab)] = e.get(cat(lab), 0) + n
    out["ends"][key] = e
    c = full["clusters"][key]; L = int(key.split("|")[1])
    out["clus"][key] = dict(n_frames=c["n_frames"], max=c["max"], mean=c["mean"], tau10=c["tau10"],
                            hist=[h / max(c["n_frames"], 1) / L**2 for h in c["hist"]])
    if key in full["corr"]:
        out["corr"][key] = full["corr"][key][:65]
# shuffled-site null for the cluster tail (same frames, sites permuted)
def tau(s, smin=10):
    s = np.asarray([v for v in s if v >= smin], float)
    return (1 + len(s) / np.log(s / (smin - .5)).sum()) if len(s) >= 30 else None
for fdir in sorted(glob.glob(f"{D}/final_*_L*")):
    name, L = re.search(r"final_(\w+)_L(\d+)$", fdir).groups(); L = int(L)
    sz, hist = [], np.zeros(31); nf = 0
    for fn in sorted(glob.glob(f"{fdir}/*.bin"))[:16]:
        a = np.fromfile(fn, np.uint8).reshape(L, L) > 0
        lab, n = nd.label(rng.permutation(a.ravel()).reshape(L, L), E)
        b = np.bincount(lab.ravel())[1:]; sz += b.tolist(); nf += 1
        hist += np.bincount(np.minimum(np.log2(np.maximum(b, 1)).astype(int), 30), minlength=31)
    if nf:
        out["null"][f"{name}|{L}"] = dict(tau10=tau(sz), hist=(hist / nf / L**2).tolist(), max=int(max(sz)))
# shots: 256x256 crops of one final frame per (config, L) and outcome kind
COL = np.array([[246, 247, 249], [230, 180, 0], [47, 111, 219], [217, 58, 58], [242, 140, 40], [138, 79, 199], [46, 158, 79]], np.uint8)
from PIL import Image
os.makedirs(f"{OD}/shots", exist_ok=True)
shots = []
want = [("P", 128, "C"), ("P", 128, "G"), ("P", 512, "G"), ("P", 1024, "G"), ("life", 512, "C"), ("life", 1024, "C"), ("NA", 512, "G"), ("NC", 512, "G")]
for name, L, kind in want:
    for fn in sorted(glob.glob(f"{D}/final_{name}_L{L}/*.bin"), key=lambda f: int(re.search(r"_s(\d+)_", f)[1])):
        x = np.fromfile(fn, np.uint8).reshape(L, L)
        isG = (x == 6).sum() > 0.3 * (x > 0).sum()
        if (kind == "G") == isG:
            c = x[:256, :256] if L > 256 else x
            s = int(re.search(r"_s(\d+)_", fn)[1]); t = int(re.search(r"_t(\d+)_", fn)[1])
            f = f"shots/{name}_L{L}_{kind}.png"
            Image.fromarray(COL[c]).resize((512, 512) if c.shape[0] == 256 else (512, 512), Image.NEAREST).save(f"{OD}/{f}", optimize=True)
            shots.append(dict(name=name, L=L, kind=kind, seed=s, t=t, file=f, crop=min(L, 256)))
            break
out["shots"] = shots
json.dump(out, open(f"{OD}/page.json", "w"), separators=(",", ":"))
print("ok", len(shots), os.path.getsize(f"{OD}/page.json"))
# page
tpl = open("viz/critsync/page.tpl.html", encoding="utf8").read()
T = {
 "1": dict(
  HEAD="At α = 1 the point does not go critical: large boards freeze into a flickering G crystal",
  LEDE=("Synchronous v7.4 at w = (0.1277, 0.6842, 0.1881), with two neighbours 0.02 away and a Conway Life control, on boards from 128 to 2048. "
        "Small boards can end as Life ash, but from L = 512 every run ends in a G crystal that never settles: a fixed share of cells keeps flickering through the random attack rolls, "
        "independent of board size. The Life control always reaches a periodic ash; its transient grows with L but more and more slowly (about 2,300 steps at L = 128, 10,650 at L = 2048)."),
  ACTH="Activity decays to a floor that does not depend on board size",
  TH="Only Life reaches a periodic state at every size",
  ASET="α = 1 (every cell updates every step; only the attack rolls are random)",
  CFG="configs/crit_sync.sh", ASW='<b>α = 1</b><a href="a099/index.html">α = 0.99</a>'),
 "0.99": dict(
  HEAD="At α = 0.99 nothing changes for the point; only Life now freezes completely",
  LEDE=("The same tests with 1% of cell updates skipped at random. From L = 512 every run at P and its neighbours again ends in a G crystal "
        "that keeps flickering (about 0.15% of cells per step at 50,000 steps, the same on every board). The Life control no longer keeps "
        "its blinkers: every run freezes, after a time that grows with L (median about 3,200 steps at L = 128, 12,300 at L = 1024)."),
  ACTH="At P the activity levels off at the same floor on every board; Life's falls to zero",
  TH="Only Life settles at every size, now by freezing",
  ASET="α = 0.99 (each cell updates with probability 0.99 per step), cap 50,000 steps (τ = 49,500)",
  CFG="configs/crit_sync099.sh", ASW='<a href="../index.html">α = 1</a><b>α = 0.99</b>'),
}[ALPHA]
html = tpl.replace("__DATA__", json.dumps(out, separators=(",", ":")))
for k, v in T.items():
    html = html.replace(f"__{k}__", v)
if ALPHA != "1":   # served as a supporting file: give it the skeleton the main page gets from the artifact
    html = ('<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover">'
            '<style>:root{padding-top:env(safe-area-inset-top,0px);padding-bottom:env(safe-area-inset-bottom,0px)}body{margin:0}img{max-width:100%}'
            '[hidden]{display:none!important}</style></head><body>\n' + html + "\n</body></html>\n")
open(f"{OD}/index.html", "w", encoding="utf8").write(html)
print("page", len(html))
