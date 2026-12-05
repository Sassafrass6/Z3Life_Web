"""Page for the centre-point size test (tab "Centre-point size test"): reads viz/centre_size/summary.json and shots.json
written by analysis/centre_size.py and writes viz/centre_size/index.html.
usage: python centre_size_page.py [viz/centre_size]"""
import json, sys

O = sys.argv[1] if len(sys.argv) > 1 else "viz/centre_size"
S = json.load(open(f"{O}/summary.json"))
shots = json.load(open(f"{O}/shots.json"))
ALS = ["0.9", "0.99", "0.999", "0.9999"]
Ls = sorted({v["L"] for v in S.values()})
Lmax = max(Ls)


def cell(L, a, f):
    v = S.get(f"{L}|{a}")
    return f(v) if v else "–"


def act(v):
    return f"{v['steady']:.4f} ± {v['se']:.4f}" if v["steady"] and v["se"] else (f"{v['steady']:.4f}" if v["steady"] else "–")


def share(v):
    return f"{v['n_froze']} · {v['mono']} / {v['n']}" if v["n_froze"] or v["mono"] else f"0 / {v['n']}"


rows_share = "\n".join(f"<tr><td>{L}</td>" + "".join(f"<td>{cell(L, a, share)}</td>" for a in ALS) + "</tr>" for L in Ls)
rows_act = "\n".join(f"<tr><td>{L}</td>" + "".join(f"<td>{cell(L, a, act)}</td>" for a in ALS) + "</tr>" for L in Ls)
big = [a for a in ALS if f"{Lmax}|{a}" in S]
rows_comp = "\n".join(
    f"<tr><td>{a}</td><td>{S[f'2048|{a}']['rho_gas'][0]:.3f}</td><td>{S[f'2048|{a}']['rho_gas'][5]:.4f}</td>"
    f"<td>{S[f'2048|{a}']['spread']:.1f}</td></tr>" for a in ALS)
crops = [s for s in shots if s["kind"] == "crop"]
whole = [s for s in shots if s["kind"] == "whole"]
Lc = crops[0]["L"] if crops else Lmax
fig_crop = "\n".join(f'<figure><img src="{s["file"]}" alt="Central 256 by 256 cells, L {s["L"]}, alpha {s["alpha"]}, seed 0, last frame">'
                     f'<figcaption>α = {s["alpha"]}: Y {s["comp"][1]:.1%}, G {s["comp"][6]:.1%}</figcaption></figure>' for s in crops)
fig_whole = "\n".join(f'<figure><img src="{s["file"]}" alt="Whole L 256 board, alpha {s["alpha"]}, seed 0, last frame">'
                      f'<figcaption>α = {s["alpha"]}: Y {s["comp"][1]:.1%}, G {s["comp"][6]:.1%}</figcaption></figure>' for s in whole)
st = {a: S[f"2048|{a}"]["steady"] for a in ALS}
n_all = sum(v["n"] for v in S.values())

# lifetime runs (analysis/centre_lifetime.py), optional
import os
LT = json.load(open(f"{O}/lifetime_summary.json")) if os.path.exists(f"{O}/lifetime_summary.json") else {}
LAL = ["0.9", "0.99", "0.9999"]
LLs = sorted({v["L"] for v in LT.values()})


def mega(x):
    return f"{x/1e6:.0f}M" if x >= 1e7 else f"{x/1e6:.1f}M" if x >= 1e6 else f"{x/1e6:.2f}M"


def ltau(L, a):
    v = LT.get(f"{L}|{a}")
    if not v: return "–"
    d = v["death"]
    t = mega(d["tau"]) if d["tau"] else "–"
    return f"~{t} ({d['events']} death{'s' if d['events'] > 1 else ''})" if d["tau"] and d["events"] <= 4 else t


def lgl(L):
    vs = [LT[f"{L}|{a}"] for a in LAL if f"{L}|{a}" in LT]
    return f"{sum(v['gloss']['n_event'] for v in vs) / sum(v['n'] for v in vs):.0%}"


lt_head = "".join(f"<th>{L}</th>" for L in LLs)
lt_rows = (f"<tr><td>runs per α · steps</td>" + "".join(f"<td>{LT[f'{L}|0.9']['n']} · {LT[f'{L}|0.9']['T']//1000}k</td>" for L in LLs) + "</tr>\n"
           + f"<tr><td>lose G (all α)</td>" + "".join(f"<td>{lgl(L)}</td>" for L in LLs) + "</tr>\n"
           + "\n".join(f"<tr><td>τ death, α = {a}</td>" + "".join(f"<td>{ltau(L, a)}</td>" for L in LLs) + "</tr>" for a in LAL))
lt_n = sum(v["n"] for v in LT.values())

page = f"""<title>TriLife v7.4 centre-point size test</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link href="https://fonts.googleapis.com/css2?family=Inter+Tight:wght@600&family=Inter:wght@400;500;600&display=swap" rel="stylesheet">
<style>
/* VOICE work: research note in the v7.4 page family
   IDEA a lab result sheet: the size and alpha figure first, the tables, then the boards
   PICTURE steady activity against alpha per L beside the share of runs that keep a gas
   COLOUR white / night ground, ink; species in app colours
   TYPE Inter Tight 600 + Inter
   LAYOUT title and finding, figure across the width, tables, boards in a row; phone: stacked */
:root{{color-scheme:light dark;--bg:light-dark(#ffffff,#16191c);--ink:light-dark(#111416,#eef1f3);--ink2:light-dark(#5b6369,#9aa4ab);--rule:light-dark(#d5dbe0,#363d43)}}
:root[data-theme=light]{{color-scheme:light}}:root[data-theme=dark]{{color-scheme:dark}}
*{{box-sizing:border-box;min-width:0}}
body{{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 Inter,system-ui,sans-serif;overflow-x:clip}}
.band{{max-width:1240px;margin:0 auto;padding-block:clamp(18px,2.6vw,34px);padding-left:max(4vw,16px,env(safe-area-inset-left,0px));padding-right:max(4vw,16px,env(safe-area-inset-right,0px))}}
h1{{font:600 clamp(28px,3.6vw,42px)/1.06 "Inter Tight",Inter,sans-serif;letter-spacing:-.02em;margin:0 0 10px;max-width:30ch}}
h2{{font:600 20px/1.25 "Inter Tight",Inter,sans-serif;margin:26px 0 6px}}
p{{margin:0 0 12px;max-width:84ch}}
.scroll{{overflow-x:auto}}
figure{{margin:16px 0 0}}.wide img{{display:block;width:100%;min-width:760px;background:#fff;border:1px solid var(--rule);border-radius:4px}}
figcaption{{font-size:14px;color:var(--ink2);margin-top:6px}}
.shots{{display:grid;grid-template-columns:repeat(4,minmax(0,1fr));gap:14px;margin-top:10px}}
.shots figure{{margin:0}}
.shots img{{display:block;width:100%;aspect-ratio:1;image-rendering:pixelated;border:1px solid var(--rule);border-radius:3px;background:#f6f7f9}}
@media(max-width:820px){{.shots{{grid-template-columns:1fr 1fr}}}}
.tables{{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:24px}}
@media(max-width:900px){{.tables{{grid-template-columns:1fr}}}}
table{{border-collapse:collapse;font-size:14px;margin-top:8px}}
th,td{{padding:5px 10px;border-bottom:1px solid var(--rule);text-align:right;font-variant-numeric:tabular-nums;white-space:nowrap}}
th{{border-bottom:1.5px solid var(--ink);vertical-align:bottom}}th:first-child,td:first-child{{text-align:left}}
</style>
<div class="band">
<h1>At the centre point every board of 256 or more ends as a Y Life gas around G, at every α from 0.9 to 0.9999, and its activity stops depending on L from L = 256</h1>
<p>v7.4, decay 0, w = (1/3, 1/3, 1/3), usual even Y/B/R start (density 0.4), 100,000 steps, α = 0.9, 0.99, 0.999 and 0.9999, on L = {", ".join(str(L) for L in Ls)}: 64 seeds at L ≤ 256, 32 at 512, 16 at 1024, 8 at 2048, 4 at 4096 ({n_all} runs). Same stop rules and end burst as the end-2 runs at L = 2048. Y, B, R are the species called A, B, C in the code.</p>
<div class="scroll wide"><figure><img src="activity.png" alt="Left: steady activity of the gas runs against alpha, one line per board size: about 0.057 at alpha 0.9, 0.029 at 0.99, 0.035 at 0.999 and 0.9999 for every L from 256 up; L 128 slightly higher, L 64 much higher. Right: share of runs that froze (solid) and that were stopped when their last G cell went (dashed) against L: both up to about 40 percent at L 64, a few percent at 128, none from 512 up."><figcaption>Left: steady activity (changed cells per cell per step, mean over the last 20,000 steps) of the runs that still hold a gas (above 0.015), ± standard error, against α (placed by 1 − α). Right: share of runs that froze by step 100,000 (solid: absorbed, quiet stop, or below 0.015 at the end) and share stopped by the one-species rule when the last G went (dashed; the board was still a live Y Life gas, so these are not deaths).</figcaption></figure></div>

<h2>What happens</h2>
<p><b>Every run follows the same path, and Y always wins.</b> R rises for the first few steps and is gone by step ~100; G peaks near step 30 as R falls; Y then peaks near step 100 while B fades out by step ~1,000. What is left is a single-colour Y Life gas with a little G (about 0.5% of cells) and no B, R, O or P. Every run that kept an active board ended this way; the only runs that ended with B in the majority are 8 small boards (seven at L = 64, one at 128) that froze before step 12,000. The centre is not a symmetric point for v7.4: the rules carry the breaks found in the symmetry lab (G not a parent, the C pincer), so Y winning is built into the rules, not a spontaneous choice.</p>
<p><b>Small boards end in two different ways; from L = 512 neither happens.</b> Some runs freeze (the board goes still: absorbed or quiet). Others lose their last G cell and are stopped by the one-species rule while the board is still a live Y Life gas (3–13% Y), so those runs were cut off, not killed. At L = 64, α = 0.9, 7 runs froze and 28 lost G; at 0.99–0.9999 23–28 froze and 17–27 lost G. At L = 128 only 0–12 froze and 1–7 lost G; at 256, 3 runs at α = 0.99 were nearly quiet at the end; from 512 up every run kept G and stayed active. How long the gas lives on each size is measured in the next section.</p>
<p><b>The gas is the same from L = 256 to {Lmax}.</b> Steady activity agrees to about ±0.001 across those sizes at each α, and the burst spread R is 4.5–5.2 (a moving gas, not oscillators). The small boards that keep the gas run hotter (L = 64: 0.057–0.073), because a gas on a tiny torus is mostly its own interface.</p>
<p><b>Activity is not monotonic in α.</b> On large boards it is {st['0.9']:.3f} at α = 0.9, drops to {st['0.99']:.3f} at 0.99, and recovers to {st['0.999']:.3f} and {st['0.9999']:.3f} at 0.999 and 0.9999. The Y share follows (table below). The dip at 0.99 is the same at every L from 256 up, so it is not noise or a size effect. A reading consistent with earlier pages: α = 0.9 is below plain asynchronous Life's α<sub>c</sub> ≈ 0.91, where Life is active on its own; at 0.99 and above plain Life freezes, and the gas lives only around the G pieces (visible in the boards below as active Y patches clustered on G), as at the end-2 point. Between 0.999 and 0.9999 nothing changes.</p>

<h2>Numbers</h2>
<div class="tables">
<div class="scroll"><table><thead><tr><th>L</th><th colspan="4">runs that froze · runs stopped when G was lost, at α =<br>0.9 &nbsp;·&nbsp; 0.99 &nbsp;·&nbsp; 0.999 &nbsp;·&nbsp; 0.9999</th></tr></thead><tbody>
{rows_share}
</tbody></table></div>
<div class="scroll"><table><thead><tr><th>L</th><th colspan="4">steady activity of the gas runs at α =<br>0.9 &nbsp;·&nbsp; 0.99 &nbsp;·&nbsp; 0.999 &nbsp;·&nbsp; 0.9999</th></tr></thead><tbody>
{rows_act}
</tbody></table></div>
</div>
<div class="scroll"><table><thead><tr><th>α (L = 2048)</th><th>Y share</th><th>G share</th><th>spread R (median)</th></tr></thead><tbody>
{rows_comp}
</tbody></table></div>

<div class="scroll wide"><figure><img src="species.png" alt="Mean share of cells in Y, B, R and G against step at L 2048, one panel per alpha: R falls first, G peaks near step 30, Y peaks near 100 and settles, B fades by step 1000."><figcaption>Mean share of cells in each species against step at L = 2048 (8 seeds), one panel per α.</figcaption></figure></div>
<div class="scroll wide"><figure><img src="traces.png" alt="Mean activity against step per board size, one panel per alpha, log axes: all sizes coincide until step 1000; L 64 then falls below as runs freeze."><figcaption>Mean activity of all runs (halted runs count as 0) against step, one line per L, one panel per α.</figcaption></figure></div>

<h2>How long the gas lives: τ grows about exponentially with the board area</h2>
<p>{lt_n:,} more runs at L = {", ".join(str(L) for L in LLs)} and α = 0.9, 0.99, 0.9999, same rules and start, <i>without</i> the one-species stop, so each run goes on until it freezes (absorbed or quiet) or reaches its step limit. Two things end the gas, and they behave differently.</p>
<p><b>Losing G is an early accident, not a lifetime.</b> Every run that lost its last G cell did so before about step 5,000, and every one of them then froze: without G the Y gas dies within about 1,000 steps at α ≥ 0.99 (plain Life freezes above α ≈ 0.91), and within 2,000–170,000 steps at α = 0.9. The chance of losing G falls with board size and is the same at every α: about two thirds of runs at L = 48, under a third at 96, a few percent at 128, about 1% at 160–192.</p>
<p><b>Runs that keep G die slowly, and that time grows fast with size.</b> After the start-up the share of runs still active keeps falling slowly. The tail time τ below is a censored exponential fit to deaths after step 5,000 (time in the run per death). Plotted as ln τ against L² the points lie close to a straight line (τ up about e-fold for every ~12,000 cells of area at α = 0.99 and 0.9999), while on log–log axes they bend upward: the local exponent rises from about 0.9 (L 48–96) to about 3 (96–192). That is the signature of an active phase whose lifetime grows as exp(c L²), not of a critical point (power law) or a transient (τ independent of L). It fits the size test above, where no run froze from L = 512 up. α = 0.9 lives longer than 0.99 and 0.9999 at every L, as expected below plain Life's α<sub>c</sub>.</p>
<div class="scroll"><table><thead><tr><th>L</th>{lt_head}</tr></thead><tbody>
{lt_rows}
</tbody></table></div>
<p style="font-size:14px;color:var(--ink2);margin-top:8px">Cautions: the death rate slows with time, so τ rises if the fit starts later (from step 50,000 instead of 5,000 it roughly doubles at small L); read the values as rough sizes, not rates. L = 160–192 rest on 1–4 deaths per α. L = 64 ran 1,000,000 steps (the others 500,000 or less), which inflates its τ by the same slowing. L 48–192 is a factor of 4, enough to rule out a fixed power law, not to prove the exponential.</p>
<div class="scroll wide"><figure><img src="lifetime_tau.png" alt="Left: death tail time against L squared on a log axis, three alphas, roughly straight lines rising from about 0.3 to 0.5 million steps at L 48 to 6 to 25 million at L 192. Middle: the same on log-log axes, curving upward. Right: share of runs that lose G against L, the same for all alphas, from about 0.68 at L 48 to about 0.01 at L 160 and 192."><figcaption>Left and middle: tail time τ of the death of the gas against L² (log y) and against L (log–log). Right: share of runs that lost their last G cell, against L.</figcaption></figure></div>
<div class="scroll wide"><figure><img src="lifetime_death.png" alt="Share of runs not yet frozen against step, log axis, one line per L, one panel per alpha: a drop between about step 500 and 10,000 that shrinks with L (the runs that lost G), then a slow decline; L 160 and 192 stay above 0.9."><figcaption>Share of runs not yet frozen against step, one line per L, one panel per α. The first drop (steps ~500–10,000) is the runs that lost G; the slow decline after it is the tail τ measures.</figcaption></figure></div>

<h2>Boards at the end</h2>
<p>Central 256 × 256 cells of seed 0 at L = {Lc}:</p>
<div class="shots">
{fig_crop}
</div>
<p style="margin-top:14px">Whole L = 256 boards, seed 0:</p>
<div class="shots">
{fig_whole}
</div>
<p style="font-size:14px;color:var(--ink2);margin-top:14px">Runs: configs/centre_size_L64_2048.sh and centre_size_L4096.sh → D:/TriLife/runs/crit/centre_size; lifetime runs configs/centre_lifetime.sh and centre_lifetime_b.sh → D:/TriLife/runs/crit/centre_life. Analysis: analysis/centre_size.py and centre_lifetime.py, page: analysis/centre_size_page.py. Figure scripts: Life_CID/Figures/scripts/centre_size.</p>
</div>
"""
open(f"{O}/index.html", "w", encoding="utf8").write(page)
print("wrote", f"{O}/index.html")
