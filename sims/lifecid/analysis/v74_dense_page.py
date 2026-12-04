"""Build (or refresh) the v7.4 alpha = 0.70 dense-map page from whatever stages have finished so far.
  python analysis/v74_dense_page.py
-> viz/v74dense/{dense070.html, v5_sweep.json, v5_series.json, v5_crops.json}
Stage 0 (runs/v74/dense070.jsonl) gives the base layers, including halt type and phase layers; the 16-seed stages
(runs/v74/seeds070_s1..s3.jsonl, possibly part-written) add the s16_* layers via analysis/v73_seeds_report.py."""
import json
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

import numpy as np

sys.path.insert(0, "analysis")
from v5_sweep import cross  # noqa: E402

A = 0.7


def key(w):
    return tuple(round(x, 6) for x in w)


def build_crops(D):
    """Per-seed final-grid crops (top-left 64x64) and a one-line summary per run. The last stage a run reached wins.
    Crop sources: the record's crop64 (every seed from stage 2 on; before that only the first seed of a point), else
    the saved full frame of a coexistence run, else a crop-only rerun (runs/v74/crops070_*.jsonl) if one exists.
    -> viz/v74dense/crops/s<seed>.json {point index: base64(two cells per byte)}, seedinfo.json"""
    import base64
    import zlib
    idx = {key(w): i for i, w in enumerate(D["points"])}
    final, crop = {}, {}
    files = [R / "dense070.jsonl"] + [R / f"seeds070_{s}.jsonl" for s in ("s1", "s1b", "s2", "s3")]
    extra = sorted(R.glob("crops070_*.jsonl"))
    for f in files + extra:
        if not f.exists():
            continue
        is_extra = f in extra
        for l in open(f):
            r = json.loads(l)
            k = (key(r["w"]), r["seed"])
            if not is_extra:
                final[k] = r
            if r.get("crop64"):
                if not is_extra or k not in crop:
                    crop[k] = np.frombuffer(base64.b64decode(r["crop64"]), np.uint8) & 7
            elif not is_extra and k in crop and final[k] is r:
                del crop[k]  # an older stage's crop is not this run's final grid
    for k, r in final.items():
        if k not in crop and r.get("frame_file"):
            fp = Path(r["frame_file"])
            if fp.exists():
                x = np.fromfile(fp, np.uint8)
                Lr = int(round(len(x) ** 0.5))
                crop[k] = (x.reshape(Lr, Lr)[:64, :64].ravel() & 7)
    by_seed, index, info = {}, {}, {}
    for (w, sd), c in crop.items():
        if w not in idx:
            continue
        p = (c[0::2] | (c[1::2] << 4)).astype(np.uint8).tobytes()
        by_seed.setdefault(sd, {})[idx[w]] = base64.b64encode(p).decode()
    for (w, sd), r in final.items():
        if w not in idx:
            continue
        i = idx[w]
        h = ("one species" if r["mono_step"] is not None else "frozen" if r["absorbed_step"] is not None
             else "quiet" if r["settled_step"] is not None else None)
        stp = r["mono_step"] or r["absorbed_step"] or r["settled_step"]
        txt = f"{h} at step {stp}" if h else f"still moving at {r['n_steps']} steps"
        if r.get("phase"):
            txt += " · " + r["phase"]["label"]
        info.setdefault(str(i), {})[str(sd)] = txt
        if (w, sd) in crop:
            index.setdefault(str(i), []).append(sd)
    (OD / "crops").mkdir(exist_ok=True)
    for sd, m in by_seed.items():
        (OD / "crops" / f"s{sd}.json").write_text(json.dumps({str(k): v for k, v in m.items()}, separators=(",", ":")))
    (OD / "seedinfo.json").write_text(json.dumps(info, separators=(",", ":")))
    for v in index.values():
        v.sort()
    print(f"crops: {len(crop)} runs, seeds {sorted(by_seed)}; runs without a crop: {len(final) - len(crop)}")
    return index
OD = Path("viz/v74dense")
R = Path("runs/v74")
py = sys.executable
# each run's final state: the 4000-step map's runs that stopped, plus the latest stage of every 16-seed rerun; the
# map's runs that only hit the 4000-step cap are left out of the averages (their final frame is not a final state)
stages = [R / "dense070.jsonl"] + [R / f"seeds070_{s}.jsonl" for s in ("s1", "s1b", "s2", "s3") if (R / f"seeds070_{s}.jsonl").exists()]
fm = subprocess.run([py, "analysis/v5_sweep.py", ",".join(map(str, stages)), str(OD), "final"], check=True, capture_output=True, text=True).stdout
dropped = int(re.search(r"(\d+) first-stage runs dropped", fm).group(1)) if "first-stage runs dropped" in fm else 0
rep = ""
if (R / "seeds070_s1.jsonl").exists():
    rep = subprocess.run([py, "analysis/v73_seeds_report.py", str(R / "seeds070_"), str(OD / "v5_sweep.json"), str(A)],
                         check=True, capture_output=True, text=True).stdout
    print(rep)

# ---- stage 0 summary
runs = [json.loads(l) for l in open(R / "dense070.jsonl")]
n = len(runs)
k = Counter("single" if r["mono_step"] is not None else "frozen" if r["absorbed_step"] is not None
            else "quiet" if r["settled_step"] is not None else "moving" for r in runs)
cr = [r for r in runs if r.get("phase") and cross(r["phase"])]
lab = Counter(r["phase"]["label"] for r in cr).most_common(3)
raised = sum(1 for _ in open(R / "raised070_pts.txt")) if (R / "raised070_pts.txt").exists() else None
lede = (f"v7.4 (G not a birth parent), decay 0, α = 0.70. Stage 0, {n} runs ({n // 2} points × 2 seeds, cap 4000 steps): "
        f"{k['frozen']} freeze, {k['quiet']} stop moving, {k['single']} end as one species, {k['moving']} are still moving. "
        f"{len(cr)} final frames hold a gas beside unlike static cells; commonest: "
        + "; ".join(f"{l} ({c})" for l, c in lab) + ".")
# ---- 16-seed stages so far
st = []
exp = {"s1": raised * 16 if raised else None}
for s, cap in (("s1", 25000), ("s2", 80000), ("s3", 150000)):
    p = R / f"seeds070_{s}.jsonl"
    if p.exists():
        m = sum(1 for _ in open(p))
        if s == "s1" and (R / "seeds070_s1b.jsonl").exists():  # stage 1 was stopped, then finished as s1b
            m += sum(1 for _ in open(R / "seeds070_s1b.jsonl"))
            p = R / "seeds070_s1b.jsonl"
        want = exp.get(s)
        nxt = R / f"seeds070_s{int(s[1]) + 1}_runs.txt"
        done = nxt.exists() and nxt.stat().st_mtime >= p.stat().st_mtime - 5  # the runs list is written right after the stage
        st.append(f"stage {s[1]} (cap {cap // 1000}k): {m} runs" + ("" if done else f" of {want}, stopped by request" if (R / "dense070_STOPPED").exists() else f" so far{'' if want is None else f' of {want}'}, running"))
        if done:
            exp[f"s{int(s[1]) + 1}"] = sum(1 for _ in open(nxt))
if (R / "seeds070_s3_runs.txt").exists() and not (R / "seeds070_s3.jsonl").exists():
    st.append(f"stage 3 not run ({exp.get('s3')} runs still moving at 80k are shown by their last frame)")
if raised is not None:
    lede += f" {raised} points had a seed still moving at 4000 steps and get 16 new seeds"
    lede += (": " + "; ".join(st) + "." if st else ", starting.")
m = re.search(r"(\d+) runs at (\d+) points: (.*)", rep)
if m:
    lede += f" Across the 16-seed runs so far: {m.group(3)}."
D = json.load(open(OD / "v5_sweep.json"))
lede += (" Map layers average each run’s final state: the 4000-step runs that stopped, plus the latest stage of every "
         "16-seed rerun; 4000-step runs that only hit the cap are left out"
         + (f" ({dropped} runs)." if dropped else ".")
         + (f" {5151 - len(D['points'])} points have no finished run yet (both 4000-step seeds hit the cap and their reruns have not "
            "run) and are blank until stage 1 reaches them." if len(D["points"]) < 5151 else ""))
D = json.load(open(OD / "v5_sweep.json"))
D["lede"] = lede
crop_index = build_crops(D)
D["crop_seeds"] = crop_index
json.dump(D, open(OD / "v5_sweep.json", "w"), separators=(",", ":"))

# ---- page: the v7.3 dense page with the v7.4 phase layers
s = open("viz/v73dense/dense058.html", encoding="utf-8").read()
t = open("viz/v74/v74_sweep.html", encoding="utf-8").read()


def rep_(a, b):
    global s
    assert a in s, a[:70]
    s = s.replace(a, b)


s = re.sub(r"<title>.*?</title>", "<title>TriLife v7.4 dense map, α 0.70</title>", s, count=1)
s = re.sub(r"<h1>.*?</h1>", "<h1>TriLife v7.4 (no decay) at α = 0.70, dense triangle</h1>", s, count=1)
sys.path.insert(0, "analysis")
from v74_nav import add_nav  # noqa: E402
s = add_nav(s, "dense")
s = re.sub(r'<p class="lede" id="lede">.*?</p>', '<p class="lede" id="lede">Loading…</p>', s, count=1, flags=re.S)
s = re.sub(r'\s*<p class="src">Small hexagons:.*?</p>', "", s, count=1)
s = re.sub(r"<p><b>Runs\.</b>.*?</p>", "<p><b>Runs.</b> v7.4 with decay δ = 0 at α = 0.70: 5151 points on a 100-division triangle, seeds 0 and 1 "
           "(the same starting grids and noise as the 8-seed α scan), L = 256 torus, 40% live start split equally between A, B, C. "
           "Stage 0 stops a run when no cell differs between states 100 steps apart, on true freezing, or when one species is left "
           "with no products; otherwise at 4000 steps (τ = 2800). Every point with a seed still moving then gets 16 new seeds "
           "(2–17) with a looser stop rule (≤ 0.1% of cells differ 100 steps apart), capped at 25 000 steps; runs still moving go on "
           "to 80 000 and then 150 000 steps, repeating the earlier steps exactly. The page is refreshed as stages finish.</p>"
           "\n    <p><b>Averaging.</b> The map layers average each run’s final state over all seeds at a point (2 to 18): runs of the "
           "4000-step map that stopped, and the latest stage of each 16-seed rerun. Runs of the 4000-step map that only hit the cap are "
           "dropped, since their last frame is a snapshot mid-way rather than a final state; reruns still moving at their last cap are kept. "
           "Density histories (lower middle panel) are those of seeds 0 and 1 up to 4000 steps.</p>"
           "\n    <p><b>Phases.</b> Final frames are cut into 8×8 blocks, active if ≥ 10% of cells could change. Static below 2% active "
           "area, active above 95%, coexistence otherwise, “enclosed” when no active patch wraps the torus. “Unlike” = the gas and the "
           "static region differ in make-up (e.g. A gas in a G cage). Coexistence frames: D:/TriLife/frames/v74_dense070.</p>", s, count=1, flags=re.S)
rep_("Runs that never settle use the late window τ = 1160–2320 for densities.", "Runs that never settle use the late window τ = 1400–2800 for densities.")
# phase and halt layer definitions + category colours, taken from the v7.4 sweep page
lay = "\n".join(l for l in t.split("\n") if re.match(r"\s*(halt_|ph_)", l))
lay = (' rho_b:["Order parameter ρ_b (active-block fraction)","Fraction of the lattice in 8×8 blocks where at least 10% of cells could change. Unlike χ it ignores isolated flickers in frozen regions, which cannot spread. Seed mean of each run’s final frame (see the note on averaging).",[0,1]],\n'
       ' rho_b_live:["Seeds with spreading activity at the end","Fraction of seeds whose final frame has ρ_b ≥ 0.02.",[0,1]],\n'
       ' chi_end:["χ of the final frame","All cells that could change, flickers included; compare with ρ_b.",null],\n'
       ' flicker:["Flicker share: χ outside active blocks","Cells that could change but sit in frozen blocks, per lattice cell. Recorded from stage 2 on.",null,"log"],\n'
       ' s16_rho_b:["16 seeds: ρ_b at the end of each run","Mean over the 16 seeds of the final frame’s active-block fraction (0 for runs that froze).",[0,1]],\n'
       ' s16_live:["16 seeds: spreading activity at the end","Fraction of the 16 seeds whose final frame has ρ_b ≥ 0.02; compare with “still moving”, which counts flickers too.",[0,1]],\n') + lay
rep_(" frozen:[\"Frozen fraction\"", lay + "\n frozen:[\"Frozen fraction\"")
cats = re.search(r"const PAL=.*?\n(function cats.*?\n)", t, re.S).group(0)
rep_('let D=null,S=null,CR=null,A0=null,F=["colour","settled"],SEL=null;', 'let D=null,S=null,CR=null,A0=null,F=["rho_b","ph_cross"],SEL=null;\n' + cats)
rep_('if(L[2]==="cat")return OC[v]||"#999";', 'if(L[2]==="cat")return cats(f)[v]||"#bbb";')
rep_('if(L[2]==="cat"){el.innerHTML=Object.entries(OC).map(', 'if(L[2]==="cat"){el.innerHTML=Object.entries(cats(f)).map(')
rep_('["2×2 blocks /1000","blocks"]];', '["2×2 blocks /1000","blocks"],["halt (mode) / τ","halt_mode","halt_tau"],["final frame (mode)","ph_kind"],'
     '["unlike coexistence / enclosed","ph_cross","ph_cross_enc"],["16 seeds: median steps / still moving","s16_med","s16_moving"],["order parameter ρ_b / χ at end","rho_b","chi_end"],["16 seeds: ρ_b at end / spreading","s16_rho_b","s16_live"]];')
rep_("""join(", "))}</td></tr>`;""", """join(", "))}</td></tr>`+`<tr><td>phases over seeds</td><td style="white-space:normal;text-align:left">${esc(Object.entries(v("ph_labels")||{}).map(([k,n])=>k+" ×"+n).join("; ")||"–")}</td></tr>`+((v("ph_frames")||[]).length?`<tr><td>saved frames</td><td style="white-space:normal;text-align:left;font-size:11px">${esc(v("ph_frames").join(" "))}</td></tr>`:"");""")
rep_("cap 4000 steps · lifecid v5sweep --rule v7.3", "cap 4000 steps · lifecid v5sweep --rule v7.4")
s = s.replace("Outcome = families (A+G, B+P, C+O) alive at τ = 4000.", "Outcome = families (A+G, B+P, C+O) alive at the end of the run.")
rep_('<canvas id="crop" width="64" height="64"></canvas><p class="src">Grid of seed 0 where it stopped, top-left 64×64 of 256×256, app colours.</p>',
     '<div class="seg" id="seeds" style="margin:2px 0 8px"></div><canvas id="crop" width="64" height="64"></canvas><p class="src" id="sinfo"></p>'
     '<p class="src">Grid where the chosen seed stopped, top-left 64×64 of 256×256, app colours. Seeds 0–1: 4000-step map; 2–17: the 16-seed reruns. Seeds without a stored grid are greyed out.</p>')
rep_("""const key=A0+"|"+SEL;const cv=$("crop"),cx=cv.getContext("2d");
 if(CR&&CR[key]){const b=atob(CR[key]),im=cx.createImageData(64,64),C=D.colors;for(let k=0;k<4096;k++){const c=C[(b.charCodeAt(k>>1)>>((k&1)*4))&7]||C[0];im.data.set([c[0],c[1],c[2],255],k*4)}cx.putImageData(im,0,0)}else{cx.clearRect(0,0,64,64)}""",
     """seedBar();""")
rep_("function detail(){", """const CS={},CSP={};let SEED=null,SI=null;
function cropFile(sd){if(CS[sd])return Promise.resolve(CS[sd]);if(!CSP[sd])CSP[sd]=fetch("crops/s"+sd+".json").then(r=>{if(!r.ok)throw new Error("HTTP "+r.status);return r.json()}).then(m=>CS[sd]=m);return CSP[sd]}
const unpack=b64=>Uint8Array.from(atob(b64),c=>c.charCodeAt(0));
function seedBar(){const have=(D.crop_seeds||{})[SEL]||[],inf=(SI||{})[SEL]||{},all=[...new Set([...Object.keys(inf).map(Number),...have])].sort((a,b)=>a-b);
 if(SEED==null||!all.includes(SEED))SEED=have.length?have[0]:all[0];
 $("seeds").innerHTML=all.map(s=>`<button aria-pressed="${s===SEED}" data-s="${s}"${have.includes(s)?"":' style="opacity:.45"'}>${s}</button>`).join("");
 drawSeed()}
async function drawSeed(){const cv=$("crop"),cx=cv.getContext("2d"),sel=SEL,sd=SEED;const inf=((SI||{})[SEL]||{})[sd];$("sinfo").textContent=sd==null?"":`seed ${sd}: ${inf||""}`;
 const have=(D.crop_seeds||{})[SEL]||[];if(!have.includes(sd)){cx.clearRect(0,0,64,64);$("sinfo").textContent+=" (no stored grid)";return}
 let m;try{$("sinfo").textContent+=" · loading grid…";m=await cropFile(sd)}catch(err){delete CSP[sd];$("sinfo").textContent=`seed ${sd}: could not load its grids (${err})`;return}
 if(sel!==SEL||sd!==SEED)return;$("sinfo").textContent=`seed ${sd}: ${inf||""}`;const b64=m[SEL];if(!b64){cx.clearRect(0,0,64,64);return}
 const b=unpack(b64);const im=cx.createImageData(64,64),C=D.colors;
 for(let k=0;k<4096;k++){const c=C[(b[k>>1]>>((k&1)*4))&7]||C[0];im.data.set([c[0],c[1],c[2],255],k*4)}cx.putImageData(im,0,0)}
$("seeds").addEventListener("click",e=>{const s=e.target.dataset?.s;if(s==null)return;SEED=+s;[...$("seeds").children].forEach(b=>b.setAttribute("aria-pressed",b.dataset.s===s));drawSeed()});
function detail(){""")
i0 = s.index('fetch("v5_crops.json")')
i1 = s.index('fetch("v5_crops_fine.json")')
j1 = s.index("})}).catch(err=>", i1)
s = s[:i0] + 'fetch("seedinfo.json").then(r=>r.json()).then(m=>{SI=m;seedBar()}).catch(()=>{})' + s[j1 + 2:]
(OD / "dense070.html").write_text(s, encoding="utf-8")
print(lede)
