"""Shared nav row of the TriLife v7.4 pages. nav(current) returns the HTML (with its own small style), the current page in bold.
add_nav(html, current) inserts it before the first <h1> (replacing an existing v74 nav row)."""
import re

PAGES = [
    ("collection", "Collection", "https://claude.ai/artifact/Bxf3thnQM41ipiXfWmWEdu"),
    ("quench", "Weight quench", "https://claude.ai/artifact/L8L2UkxXPYHMb4gEtprqpP"),
    ("sched", "Three-stage schedule", "https://claude.ai/artifact/TP7PYmQMcjiUj3WyezyrzG"),
    ("structures", "Structures guide", "https://claude.ai/artifact/QNtyCN6bHxGzVQYtigi7fY"),
    ("dense", "Dense map, α 0.70", "https://claude.ai/artifact/MeyjhBvEGdfC7KypyV8vCG"),
    ("uncertainty", "Outcome uncertainty", "https://claude.ai/artifact/XQo4bikkGppq8WbouP5VZq"),
    ("hidden", "Hidden-order line", "https://claude.ai/artifact/Jv7ctun2kKpz81bxwmi4FJ"),
    ("critsync", "Synchronous criticality", "https://claude.ai/artifact/GXdFwwDuKABAcm1SAzjG5C"),
]
STYLE = ('<style>.v74nav{display:flex;flex-wrap:wrap;gap:4px 16px;font:14px/1.5 Inter,system-ui,sans-serif;padding-bottom:12px;'
         'margin-bottom:18px;border-bottom:1px solid var(--rule,#c9d0d5)}.v74nav span{color:var(--ink2,#5b6369)}'
         '.v74nav a{color:var(--ink,#111416);text-underline-offset:3px}.v74nav b{font-weight:600}</style>')


def nav(current):
    items = "".join(f"<b>{lab}</b>" if key == current else f'<a href="{url}">{lab}</a>' for key, lab, url in PAGES)
    return f'{STYLE}<nav class="v74nav" aria-label="Related pages"><span>TriLife v7.4 pages:</span>{items}</nav>'


def add_nav(html, current):
    html = re.sub(r'<style>\.v74nav\{.*?</nav>', "", html, flags=re.S)
    i = html.index("<h1")
    return html[:i] + nav(current) + "\n  " + html[i:]


if __name__ == "__main__":
    import sys
    p, cur = sys.argv[1], sys.argv[2]
    s = open(p, encoding="utf8").read()
    open(p, "w", encoding="utf8").write(add_nav(s, cur))
    print("nav added to", p)
