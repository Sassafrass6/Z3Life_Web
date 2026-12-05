"""Consolidated TriLife page (artifact Bxf3thnQM41ipiXfWmWEdu): a hub index plus each chosen page copied whole into
its own folder, with a shared tab bar injected at the top of every page.
usage: python hub_build.py   -> viz/hub/ (prints the files map for the Artifact publish)"""
import html, json, os, shutil

OUT = "viz/hub"
# slug, source folder, tab label, one-line summary, thumbnail inside the source folder
PAGES = [
    ("hidden", "viz/hidden", "Hidden-order line",
     "v7.4 at α = 0.70 along p = (0.25, 0.05, 1) → (0.16, 0.18, 1): one end keeps a green crystal, the other grows a blue gas out of it, "
     "and the phases settle into a cycle of invasions with measured front speeds.", "shots/e2_s0_t20001_L2048.png"),
    ("critalpha", "viz/critalpha", "Critical α scan",
     "p = (0.05, 0.05, 1): plain asynchronous Life goes critical at α ≈ 0.910 (clean t^-0.451 decay); at this point the A+B gas follows it, "
     "but above 0.910 G crystal patches keep local hotspots alive, smearing the transition.", "lifeA_control.png"),
    ("end2alpha", "viz/end2alpha", "End-2 α sweep",
     "w = (0.1180, 0.1341, 0.7480), the cycling end of the hidden-order line: the gas dies between α = 0.90 and 0.92, every run is "
     "frozen at 0.94, and activity returns from 0.95 toward α = 1.", "sweep.png"),
    ("end2big", "viz/end2_L2048", "End-2 at L 2048",
     "w = (0.1180, 0.1341, 0.7480) on a 2048 board for 100,000 steps: a steady moving A gas holds from α = 1 down to 0.950; "
     "every run freezes at 0.920–0.940; below that a G-armoured three-species gas and a fading Y/B Life gas.", "a1.0_s0_t100000_crop.png"),
    ("centresize", "viz/centre_size", "Centre-point size test",
     "w = (1/3, 1/3, 1/3), α = 0.9–0.9999, L = 64–4096, 100,000 steps: every board of 256 or more ends as a Y Life gas around G; "
     "its activity stops depending on L from 256 and dips at α = 0.99. On small boards its lifetime grows about as exp(c L²).", "L256_a0.99_s0_t100001.png"),
    ("abcoexist", "viz/ab_coexist_tab", "Blue/yellow coexistence",
     "Fixed weights, random starts: yellow and blue coexist only where w_C is the largest weight (36 of 23,368 runs, 0 of 34,934 "
     "elsewhere). On the user's paths, B domains left behind are metastable: fixed size, dying one at a time, half-life ~1,400 steps.",
     "s882_grid.png"),
    ("densecrit", "viz/densecrit", "Dense α map",
     "The whole v7.4 triangle at α = 0.85–1.0 (dense windows 0.900–0.920 and 0.940–0.960): above plain Life's α_c = 0.910 a third of "
     "runs freeze, the mixed gas thins to a minimum at α ≈ 0.94, then grows back toward α = 1 in a pocket near w ≈ (0.5, 0.1, 0.4).", "map_mixed.png"),
    ("sched059", "viz/sched059", "Three-stage schedule",
     "v7.4 at α = 0.59, L = 256: two short weight detours turn the frozen O+G+C crystal of the stage-3 weights into a lasting A gas "
     "walled by O and G (16 of 16 seeds; median active area 57% against 1% for the controls).", "q0.png"),
    ("structures", "viz/structures_tab", "Structures and transitions",
     "The v7.4 structures guide: how the gas and crystal phases are built, the product crystal on each edge, the phase transitions "
     "seen so far by kind, symmetry breaking at the centre, and the kinds of transition not yet studied.", "six_crystal.png"),
    ("phaseborders", "viz/v74c_s8", "Phase borders",
     "Path v74c (the app's 35-segment weight path from seed 329377, browser v7.4 engine, α = 0.70, N = 512): every saved frame with its phases "
     "detected and their borders drawn. The O+C crystal melts into an A gas, then holds.", "f58.png"),
]
# pages whose supporting files are copied server side from the original artifact (only index.html is rebuilt here)
REMOTE = {"phaseborders": ("https://claude.ai/artifact/HKf7yoSS9wNjucoaQW1qEh",
                           ["data.json", "front_arrival.png", "s17/data.json", "zoom/zoom.json"]
                           + [f"f{i:02d}.png" for i in range(59)] + [f"s17/f{i:02d}.png" for i in range(58)]
                           + [f"s17f/sheet{i:02d}.png" for i in range(24)]
                           + [f"zoom/z{i:02d}.png" for i in range(24)])}
TITLE = "TriLife v7.4 collection"
# local files that replace or add to a remote page's files (seed-17 full run: single frames packed into sheets, data.json pointing at them)
LOCAL_EXTRA = {"phaseborders": "viz/pb_packed"}


import re

NAVRE = re.compile(r'<nav class="nav" aria-label="Related pages">.*?</nav>', re.S)
# artifacts that are tabs here (their originals) and the collection itself: not repeated as external links
SELF = {"Jv7ctun2kKpz81bxwmi4FJ", "5kcE1uWYeh1wxEBN2cAThJ", "QNtyCN6bHxGzVQYtigi7fY", "TP7PYmQMcjiUj3WyezyrzG", "HKf7yoSS9wNjucoaQW1qEh", "Bxf3thnQM41ipiXfWmWEdu"}
EXTERNAL = []   # (label, url) gathered from the pages' own "TriLife v7.4 pages" rows, filled before the bar is drawn


def gather_links():
    for slug, src, *_ in PAGES:
        m = NAVRE.search(open(f"{src}/index.html", encoding="utf8").read())
        if not m:
            continue
        for url, lab in re.findall(r'<a href="(https://claude\.ai/artifact/[A-Za-z0-9]+)">([^<]*)</a>', m.group(0)):
            if url.rsplit("/", 1)[1] not in SELF and url not in [u for _, u in EXTERNAL]:
                EXTERNAL.append((lab, url))


def bar(active):
    tabs = [("Overview", "../index.html" if active else "index.html", active is None)]
    tabs += [(lab, (f"../{slug}/index.html" if active else f"{slug}/index.html"), slug == active) for slug, _, lab, _, _ in PAGES]
    links = "".join(f'<a href="{h}"{" aria-current=page" if cur else ""}>{html.escape(l)}</a>' for l, h, cur in tabs)
    if EXTERNAL:
        links += ('<span style="width:1px;height:20px;background:#4a525a;margin:0 8px"></span>'
                  + "".join(f'<a class="ext" href="{u}">{html.unescape(l)} ↗</a>' for l, u in EXTERNAL))
    return ('<nav class="hubbar" aria-label="Pages in this collection" style="position:sticky;top:env(safe-area-inset-top,0px);z-index:20;'
            'display:flex;flex-wrap:wrap;gap:2px 4px;align-items:center;padding:8px max(4vw,16px,env(safe-area-inset-left,0px));'
            'background:light-dark(#111416,#0b0d0f);font:500 14px Inter,system-ui,sans-serif">'
            f'<span style="color:#9aa4ab;margin-right:10px">{TITLE}</span>{links}</nav>'
            '<style>.hubbar a{color:#eef1f3;text-decoration:none;padding:6px 10px;border-radius:4px;min-height:32px}'
            '.hubbar a:hover{background:#2a3036}.hubbar a[aria-current]{background:#eef1f3;color:#111416}.hubbar a.ext{color:#b9c2c9}</style>')


SKEL = ('<!doctype html><html><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1,viewport-fit=cover">'
        '<style>:root{padding-top:env(safe-area-inset-top,0px);padding-bottom:env(safe-area-inset-bottom,0px)}body{margin:0}img{max-width:100%}'
        '[hidden]{display:none!important}</style></head><body>\n')


def inject(page, active):
    """sub-pages are served as written, so they get the same skeleton the artifact wraps the main page in"""
    page = SKEL + page + "\n</body></html>\n"
    page = NAVRE.sub("", page)   # the collection bar replaces each page's own "TriLife v7.4 pages" row
    i = page.index("</style>", len(SKEL)) + len("</style>")
    return page[:i] + "\n" + bar(active) + page[i:]


gather_links()
if os.path.isdir(OUT):
    shutil.rmtree(OUT)
os.makedirs(OUT)
files = {}
remote = {}
for slug, src, lab, summ, thumb in PAGES:
    if slug in REMOTE:
        os.makedirs(f"{OUT}/{slug}")
        url, paths = REMOTE[slug]
        remote.update({f"{slug}/{q}": {"artifact": url, "path": q} for q in paths})
        if slug in LOCAL_EXTRA:
            for root, _, fs in os.walk(LOCAL_EXTRA[slug]):
                for fn in fs:
                    rel = os.path.relpath(os.path.join(root, fn), LOCAL_EXTRA[slug]).replace("\\", "/")
                    os.makedirs(os.path.dirname(f"{OUT}/{slug}/{rel}"), exist_ok=True)
                    shutil.copy(os.path.join(root, fn), f"{OUT}/{slug}/{rel}")
                    files[f"{slug}/{rel}"] = os.path.abspath(f"{OUT}/{slug}/{rel}")
        if os.path.exists(f"{src}/data.json") and slug != "phaseborders":   # local data file next to remote frames
            shutil.copy(f"{src}/data.json", f"{OUT}/{slug}/data.json")
            files[f"{slug}/data.json"] = os.path.abspath(f"{OUT}/{slug}/data.json")
    else:
        shutil.copytree(src, f"{OUT}/{slug}", ignore=shutil.ignore_patterns("page.tpl.html", "*.json"))
        if os.path.exists(f"{src}/data.json"):   # data a page fetches at run time
            shutil.copy(f"{src}/data.json", f"{OUT}/{slug}/data.json")
    p = f"{OUT}/{slug}/index.html"
    open(p, "w", encoding="utf8").write(inject(open(f"{src}/index.html", encoding="utf8").read(), slug))
    if slug in REMOTE:
        files[f"{slug}/index.html"] = p
        continue
    for root, _, fs in os.walk(f"{OUT}/{slug}"):
        for f in fs:
            full = os.path.join(root, f).replace("\\", "/")
            files[full[len(OUT) + 1:]] = full
cards = "".join(
    f'<a class="card" href="{slug}/index.html"><img src="{slug}/{thumb}" alt="" loading="lazy"><span><b>{html.escape(lab)}</b>{html.escape(summ)}</span></a>'
    for slug, _, lab, summ, thumb in PAGES)
index = f"""<title>{TITLE}</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link href="https://fonts.googleapis.com/css2?family=Inter+Tight:wght@600&family=Inter:wght@400;500;600&display=swap" rel="stylesheet">
<style>
/* VOICE work: index of research pages in the v7.4 page family
   IDEA the contents page of a lab notebook: one row per study, its key frame beside its finding
   PICTURE each study's own frame as the thumbnail
   COLOUR white / night ground, ink, dark tab bar
   TYPE Inter Tight 600 + Inter
   LAYOUT tab bar, title, then one card per page (frame left, text right); phone: stacked */
:root{{color-scheme:light dark;--bg:light-dark(#ffffff,#16191c);--ink:light-dark(#111416,#eef1f3);--ink2:light-dark(#5b6369,#9aa4ab);--rule:light-dark(#d5dbe0,#363d43)}}
:root[data-theme=light]{{color-scheme:light}}:root[data-theme=dark]{{color-scheme:dark}}
*{{box-sizing:border-box;min-width:0}}
body{{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 Inter,system-ui,sans-serif;overflow-x:clip}}
.band{{max-width:1240px;margin:0 auto;padding-block:clamp(20px,3vw,40px);padding-left:max(4vw,16px,env(safe-area-inset-left,0px));padding-right:max(4vw,16px,env(safe-area-inset-right,0px))}}
h1{{font:600 clamp(28px,3.6vw,42px)/1.06 "Inter Tight",Inter,sans-serif;letter-spacing:-.02em;margin:0 0 10px}}
p{{max-width:80ch;margin:0 0 18px;color:var(--ink2)}}
.card{{display:grid;grid-template-columns:200px minmax(0,1fr);gap:18px;align-items:center;padding:14px 0;border-top:1px solid var(--rule);color:var(--ink);text-decoration:none}}
.card:hover b{{text-decoration:underline}}
.card img{{width:200px;aspect-ratio:1;object-fit:cover;image-rendering:pixelated;border:1px solid var(--rule);border-radius:3px;display:block}}
.card b{{display:block;font:600 20px/1.25 "Inter Tight",Inter,sans-serif;margin-bottom:4px}}
.card span{{color:var(--ink2)}}
@media(max-width:600px){{.card{{grid-template-columns:96px minmax(0,1fr);gap:12px}}.card img{{width:96px}}.card b{{font-size:17px}}}}
</style>
{bar(None)}
<div class="band">
<h1>{TITLE}</h1>
<p>Study pages gathered in one place. Each tab is the full page; links marked ↗ in the bar open the other TriLife v7.4 pages.</p>
{cards}
</div>
"""
open(f"{OUT}/index.html", "w", encoding="utf8").write(index)
json.dump({k: os.path.abspath(v).replace("\\", "/") for k, v in files.items()}, open(f"{OUT}/../hub_files.json", "w"), indent=0)
print(len(files), "files")
json.dump(remote, open(f"{OUT}/../hub_remote.json", "w"), indent=0)
print(len(remote), "remote files")
