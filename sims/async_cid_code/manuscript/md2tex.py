"""Convert the exported article markdown to a REVTeX/article LaTeX manuscript.
Usage: python md2tex.py article_final.md tex/main.tex
"""
import html
import re
import sys

SRC, OUT = sys.argv[1], sys.argv[2]
FIGS = ["fig1_async_survey.png", "fig2_async_life_cid.png", "fig3_life_compress.png", "fig4_rules_compress.png",
        "fig5_seeds.png", "fig6_seeds_compress.png", "fig7_exact_rate.png", "fig8_life_ash.png", "fig9_coarsening.png"]

# ---------- inline math ----------
GREEK = {"α": r"\alpha", "β": r"\beta", "γ": r"\gamma", "δ": r"\delta", "θ": r"\theta", "κ": r"\kappa",
         "λ": r"\lambda", "ν": r"\nu", "ξ": r"\xi", "π": r"\pi", "ρ": r"\rho", "σ": r"\sigma", "τ": r"\tau",
         "χ": r"\chi", "Γ": r"\Gamma", "Δ": r"\Delta", "Π": r"\Pi", "Σ": r"\Sigma", "μ": r"\mu"}
GREEK = {k: v + " " for k, v in GREEK.items()}
SYM = {"≈": r"\approx ", "≤": r"\le ", "≥": r"\ge ", "×": r"\times ", "±": r"\pm ", "→": r"\to ", "∞": r"\infty ",
       "∈": r"\in ", "⊆": r"\subseteq ", "∝": r"\propto ", "⟨": r"\langle ", "⟩": r"\rangle ", "∥": r"\parallel ",
       "⊥": r"\perp ", "−": "-", "′": "'", "𝒦": r"\mathcal{K}", "𝓛": r"\mathcal{L}", "ℤ": r"\mathbb{Z}",
       "𝟙": r"\one ", "ĥ": r"\hat{h}", "½": r"\tfrac{1}{2}", "∑": r"\sum ", "·": r"\cdot ", "∼": r"\sim ",
       "ℓ": r"\ell ", "≡": r"\equiv ", "≠": r"\neq ", "–": r"\text{--}",
       "<": "<", ">": ">", "=": "="}
SUB = dict(zip("₀₁₂₃₄₅₆₇₈₉", "0123456789"))
SUP = dict(zip("⁰¹²³⁴⁵⁶⁷⁸⁹⁻", "0123456789-"))
MATHCH = (set(GREEK) | set(SYM) | set(SUB) | set(SUP)) - set("<>=–")
VARS = set("LNRCTKdhkntxpqzrsfcbmuHPSWDEABFGy") - set("aAI")
OPS = {"=", "<", ">", "+", "/", "−", "-", "±", "×", "≈", "≤", "≥", "~", "∝", "→"}
NUM = re.compile(r"^[−-]?\d[\d.,]*(\(\d+\))?$")


def to_math(tok):
    t = tok
    t = re.sub(r"([νξ])([∥⊥])", lambda m: m.group(1) + "_{" + m.group(2) + "}", t)
    # unicode sub/superscript runs
    t = re.sub("[₀-₉]+", lambda m: "_{" + "".join(SUB[c] for c in m.group(0)) + "}", t)
    t = re.sub("[⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+", lambda m: "^{" + "".join(SUP[c] for c in m.group(0)) + "}", t)
    out = []
    for c in t:
        out.append(GREEK.get(c, SYM.get(c, c)))
    t = "".join(out)
    t = t.replace("~", r"\sim ")
    # multi-letter subscripts become roman; single tokens get braces
    t = re.sub(r"_([A-Za-z][A-Za-z0-9]+)", r"_{\\mathrm{\1}}", t)
    t = re.sub(r"_([A-Za-z0-9])(?![A-Za-z0-9{])", r"_{\1}", t)
    t = re.sub(r"\^(-?[0-9][0-9.]*)", r"^{\1}", t)
    t = re.sub(r"\^([A-Za-z0-9])(?![{])", r"^{\1}", t)
    t = re.sub(r"\^(\\[a-zA-Z]+ ?)", r"^{\1}", t)
    t = re.sub(r"_(\\[a-zA-Z]+ ?)", r"_{\1}", t)
    t = re.sub(r"\{(\\mathrm\{[^}]*\})\}", r"{\1}", t)
    t = re.sub(r"(?<![{\\a-zA-Z])ctx", r"\\mathrm{ctx}", t)
    t = re.sub(r"(?<![\\a-zA-Z])(log|ln)(?![a-zA-Z])", r"\\\1 ", t)
    t = t.replace(r"\Sigma \langle cc'\rangle", r"\sum_{\langle cc'\rangle}")
    t = t.replace("%", r"\%")
    t = re.sub(r" +([_^}),/])", r"\1", t)
    t = re.sub(r"  +", " ", t)
    return t.strip()


def is_math_token(core):
    return any(c in MATHCH for c in core) or "_" in core or "^" in core


TEXT_ESC = [("\\", r"\textbackslash{}"), ("&", r"\&"), ("%", r"\%"), ("#", r"\#"), ("$", r"\$")]


def esc_text(s):
    for a, b in TEXT_ESC:
        s = s.replace(a, b)
    s = s.replace("…", r"\dots{}").replace("—", "---").replace("–", "--")
    s = re.sub(r'"([^"]*)"', r"``\1''", s)
    return s


def split_punct(tok):
    """Peel sentence punctuation (and unbalanced parens) off both ends."""
    pre, post = "", ""
    while tok and tok[0] in "(\"'" and (tok[0] != "(" or tok.count("(") > tok.count(")")):
        pre += tok[0]; tok = tok[1:]
    while tok and (tok[-1] in ".,;:\"'" or (tok[-1] == ")" and tok.count(")") > tok.count("("))):
        post = tok[-1] + post; tok = tok[:-1]
    return pre, tok, post


def inline_plain(s):
    """Text with no markup: classify whitespace-separated tokens, merge math spans."""
    toks = re.split(r"(\s+)", s)
    words = [(i, t) for i, t in enumerate(toks) if t and not t.isspace()]
    kind = {}
    parts = {}
    for i, t in words:
        pre, core, post = split_punct(t)
        parts[i] = (pre, core, post)
        if not core:
            kind[i] = "text"
        elif is_math_token(core):
            m = re.match(r"^(.*?[^A-Za-z])-([A-Za-z]{3,}.*)$", core)
            if m and is_math_token(m.group(1)) and not is_math_token(m.group(2)):
                kind[i] = "mathword"
            else:
                kind[i] = "math"
        elif core in OPS:
            kind[i] = "op"
        elif NUM.match(core):
            kind[i] = "num"
        elif len(core) == 1 and core in VARS and not (IN_BIB and post.startswith(".")):
            kind[i] = "var"
        else:
            kind[i] = "text"
    idx = [i for i, _ in words]
    # a single-letter variable is math if a neighbour is an operator or math
    for k, i in enumerate(idx):
        if kind[i] == "var" and k > 0 and (re.match(r"^\(?(I|II|III|IV|V|VI|VII)$", parts[idx[k - 1]][1])
                                           or parts[idx[k - 1]][1] in ("Appendix", "Appendices")):
            kind[i] = "text"
            continue
        if kind[i] == "var":
            nb = [kind[idx[j]] for j in (k - 1, k + 1) if 0 <= j < len(idx)]
            kind[i] = "math"
    # merge spans: math/op/num runs that contain math and whose tokens have no outer punctuation inside
    out = []
    k = 0
    while k < len(idx):
        i = idx[k]
        if kind[i] in ("math", "op", "num"):
            j = k
            while j + 1 < len(idx) and kind[idx[j + 1]] in ("math", "op", "num") \
                    and not parts[idx[j]][2] and not parts[idx[j + 1]][0] \
                    and not parts[idx[j + 1]][1].startswith("("):
                j += 1
            span = idx[k:j + 1]
            # trim leading/trailing ops and leading nums if no math inside
            if any(kind[x] == "math" for x in span) or any(kind[x] == "op" and parts[x][1] in MATHCH for x in span):
                while span and kind[span[-1]] == "op" and parts[span[-1]][1] not in MATHCH:
                    span = span[:-1]
                pre = parts[span[0]][0]; post = parts[span[-1]][2]
                cores = []
                for x in span:
                    p0, c0, p1 = parts[x]
                    cores.append((p0 if x != span[0] else "") + c0 + (p1 if x != span[-1] else ""))
                out.append((span[0], esc_text(pre) + "$" + to_math(" ".join(cores)) + "$" + esc_text(post)))
                for x in idx[k:j + 1]:
                    if x not in span:
                        out.append((x, inline_tok(x, parts, kind)))
                k = j + 1
                continue
        out.append((i, inline_tok(i, parts, kind)))
        k += 1
    res = dict(out)
    pieces = []
    for i, t in enumerate(toks):
        if i in res:
            pieces.append(res[i])
        elif i in kind:
            continue
        else:
            pieces.append(t)
    return "".join(pieces)


def inline_tok(i, parts, kind):
    pre, core, post = parts[i]
    if kind[i] == "mathword":
        m = re.match(r"^(.*?[^A-Za-z])-([A-Za-z]{3,}.*)$", core)
        return esc_text(pre) + "$" + to_math(m.group(1)) + "$-" + esc_text(m.group(2)) + esc_text(post)
    if kind[i] == "math":
        return esc_text(pre) + "$" + to_math(core) + "$" + esc_text(post)
    if kind[i] == "op" and core in MATHCH:
        return esc_text(pre) + "$" + to_math(core) + "$" + esc_text(post)
    if core == "~" or core.startswith("~"):
        return esc_text(pre) + r"$\sim$" + esc_text(core[1:]) + esc_text(post)
    return esc_text(pre + core + post)


def inline(s):
    """Markup layer: links, citations, bold/italic, then plain text."""
    s = html.unescape(s)
    s = re.sub(r"\\([\[\]_*#&~|`<>()\\.!-])", r"\1", s)
    holders = []

    def hold(x):
        holders.append(x); return f"\x00{len(holders) - 1}\x00"
    s = re.sub(r"\[([^\]]+)\]\(<?([^)>]+(?:\([^)]*\))?[^)>]*)>?\)",
               lambda m: hold(r"\href{" + m.group(2).replace("%", r"\%").replace("#", r"\#") + "}{" + inline(m.group(1)) + "}"), s)
    s = s.replace("Bernoulli(½)", "Bernoulli(1/2)")
    s = re.sub(r"\((W, NW, N, NE|adding WW, NN, NWW, NNE)\)", lambda m: hold("(" + m.group(1) + ")"), s)
    s = re.sub(r"\[(\d+(?:, \d+)*)\]", lambda m: hold(r"~\cite{" + ",".join("ref" + n for n in m.group(1).split(", ")) + "}"), s)
    s = re.sub(r"\*\*(.+?)\*\*", lambda m: hold(r"\textbf{" + inline(m.group(1)) + "}"), s)
    s = re.sub(r"(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", lambda m: hold(r"\emph{" + inline(m.group(1)) + "}"), s)
    segs = re.split("(\x00\\d+\x00)", s)
    res = []
    for g in segs:
        m = re.match("\x00(\\d+)\x00", g)
        res.append(holders[int(m.group(1))] if m else inline_plain(g))
    out = "".join(res)
    out = re.sub(r"\s+~\\cite", r"~\\cite", out)
    return out


# ---------- blocks ----------
def table_tex(rows, caption, label, wide):
    head = [c.strip() for c in rows[0].strip("|").split("|")]
    body = [[c.strip() for c in r.strip("|").split("|")] for r in rows[2:]]
    n = len(head)
    env = "table*" if wide else "table"
    L = [rf"\begin{{{env}}}[tbp]", r"\centering"]
    if caption:
        L.append(r"\caption{" + caption + "}" + (rf"\label{{{label}}}" if label else ""))
    L += [r"\begin{adjustbox}{max width=\linewidth}", r"\begin{tabular}{" + "l" * n + "}", r"\toprule",
          " & ".join(inline(h) for h in head) + r" \\", r"\midrule"]
    L += [" & ".join(inline(c) for c in r) + r" \\" for r in body]
    L += [r"\bottomrule", r"\end{tabular}", r"\end{adjustbox}", rf"\end{{{env}}}"]
    return "\n".join(L)


IN_BIB = False
ROMAN = re.compile(r"^(?:[IVX]+|[A-H])\.\s+")


def convert(md):
    lines = md.split("\n")
    title = lines[0].lstrip("# ").strip()
    i = 1
    out = []
    pending_caption = None
    fig_no = 0
    abstract = None
    in_appendix = False
    bib = []
    while i < len(lines):
        ln = lines[i]
        if not ln.strip() or re.match(r"^\w{3} \d+, \d{4} · @", ln):
            i += 1; continue
        if ln.startswith("## Abstract"):
            i += 1
            buf = []
            while i < len(lines) and not lines[i].startswith("#"):
                if lines[i].strip():
                    buf.append(lines[i].strip())
                i += 1
            abstract = inline(" ".join(buf))
            continue
        if ln.startswith("## References"):
            global IN_BIB
            IN_BIB = True
            i += 1
            while i < len(lines):
                m = re.match(r"^(\d+)\. (.*)$", lines[i])
                if m:
                    bib.append((m.group(1), inline(m.group(2))))
                i += 1
            break
        if ln.startswith("## Appendix"):
            if not in_appendix:
                out.append(r"\appendix"); in_appendix = True
            t = re.sub(r"^## Appendix [A-Z]: ", "", ln)
            out.append(r"\section{" + inline(t) + "}")
            i += 1; continue
        if ln.startswith("## "):
            out.append(r"\section{" + inline(ROMAN.sub("", ln[3:])) + "}")
            i += 1; continue
        if ln.startswith("### "):
            out.append(r"\subsection{" + inline(ROMAN.sub("", ln[4:])) + "}")
            i += 1; continue
        if ln.startswith("```latex"):
            i += 1
            eq = []
            while not lines[i].startswith("```"):
                eq.append(lines[i]); i += 1
            body = "\n".join(eq).replace(r"\mathbb{1}", r"\one")
            out.append("\\begin{equation}\n" + body + "\n\\end{equation}")
            i += 1; continue
        if ln.startswith("&#91;image: Fig."):
            fig_no += 1
            # caption = next italic paragraph
            j = i + 1
            while not lines[j].strip():
                j += 1
            cap = lines[j].strip().strip("*")
            cap = re.sub(r"^Fig\. \d+\.\s*", "", cap)
            out.append("\n".join([r"\begin{figure*}[tbp]", r"\centering",
                                  rf"\includegraphics[width=\linewidth]{{figs/{FIGS[fig_no - 1]}}}",
                                  r"\caption{" + inline(cap) + "}" + rf"\label{{fig:{fig_no}}}", r"\end{figure*}"]))
            i = j + 1; continue
        if re.match(r"^\*Fig\. \d+\.", ln):  # caption with image elsewhere (should not happen)
            i += 1; continue
        if re.match(r"^\*Table [IVX]+\.", ln) or ln.startswith("| "):
            cap, label = None, None
            if ln.startswith("*Table"):
                m = re.match(r"^\*Table ([IVX]+)\.\s*(.*)\*$", ln.strip())
                cap, label = inline(m.group(2)), "tab:" + m.group(1)
                i += 1
                while not lines[i].strip():
                    i += 1
            rows = []
            while i < len(lines) and lines[i].startswith("|"):
                rows.append(lines[i]); i += 1
            ncol = rows[0].count("|") - 1
            out.append(table_tex(rows, cap, label, wide=ncol >= 5))
            continue
        if re.match(r"^- ", ln):
            items = []
            while i < len(lines) and re.match(r"^- ", lines[i]):
                items.append(lines[i][2:]); i += 1
            out.append("\\begin{itemize}\n" + "\n".join(r"\item " + inline(t) for t in items) + "\n\\end{itemize}")
            continue
        if re.match(r"^\d+\. ", ln):
            items = []
            while i < len(lines) and re.match(r"^\d+\. ", lines[i]):
                items.append(re.sub(r"^\d+\. ", "", lines[i])); i += 1
            out.append("\\begin{enumerate}\n" + "\n".join(r"\item " + inline(t) for t in items) + "\n\\end{enumerate}")
            continue
        # paragraph
        buf = [ln.strip()]
        i += 1
        while i < len(lines) and lines[i].strip() and not re.match(r"^(#|```|\||- |\d+\. |&#91;)", lines[i]):
            buf.append(lines[i].strip()); i += 1
        para = " ".join(buf)
        # a paragraph ending with ':' or 'is'/'are'/'by' before an equation continues it: mark with %
        out.append(inline(para))
    return title, abstract, out, bib


title, abstract, body, bib = convert(open(SRC, encoding="utf-8").read())

# a paragraph immediately before an equation should run into it (no blank line), and the one after should not indent
joined = []
for k, blk in enumerate(body):
    if blk.startswith("\\begin{equation}") and joined:
        joined[-1] = joined[-1] + "\n" + blk
    elif k > 0 and body[k - 1].startswith("\\begin{equation}") and not blk.startswith("\\") \
            and re.match(r"^[a-z]", blk):
        joined[-1] = joined[-1] + "\n" + blk
    else:
        joined.append(blk)

PRE = r"""%% Manuscript generated from the working draft. Compiles with pdflatex.
%% For submission to APS (PRE/PRX), switch the two \documentclass lines below:
%% REVTeX handles sections, title block and bibliography in APS style.
%\documentclass[aps,pre,twocolumn,superscriptaddress,floatfix]{revtex4-2}
\documentclass[11pt]{article}

\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage{amsmath,amssymb}
\usepackage{graphicx}
\usepackage{booktabs}
\usepackage{adjustbox}
\usepackage[colorlinks=true,linkcolor=blue,citecolor=blue,urlcolor=blue]{hyperref}
\usepackage{microtype}

\makeatletter
\@ifclassloaded{revtex4-2}{}{%
  \usepackage[margin=1in]{geometry}
  \usepackage[numbers,sort&compress]{natbib}
  \renewcommand{\thesection}{\Roman{section}}
  \renewcommand{\thesubsection}{\Alph{subsection}}
  \renewcommand{\thetable}{\Roman{table}}
  \newcommand{\affiliation}[1]{}
}
\makeatother

% Indicator function. With the bbm package installed, prefer \newcommand{\one}{\mathbbm{1}}.
\providecommand{\one}{\mathrm{1\hspace{-0.25em}l}}

\begin{document}

"""

tex = [PRE]
tex.append(r"\title{" + inline(title) + "}")
tex.append(r"\author{Crank Iloscari}")
tex.append(r"\affiliation{Affiliation to be added}")
tex.append(r"\date{\today}")
tex.append("")
tex.append(r"\makeatletter\@ifclassloaded{revtex4-2}{\begin{abstract}" + "\n" + abstract + "\n" + r"\end{abstract}\maketitle}{\maketitle\begin{abstract}" + "\n" + abstract + "\n" + r"\end{abstract}}\makeatother")
tex.append("")
tex += [b + "\n" for b in joined]
tex.append(r"\begin{thebibliography}{99}")
for n, t in bib:
    tex.append(rf"\bibitem{{ref{n}}} {t}")
tex.append(r"\end{thebibliography}")
tex.append("")
tex.append(r"\end{document}")
open(OUT, "w", encoding="utf-8").write("\n".join(tex))
print("figures", sum(b.startswith("\\begin{figure") for b in body), "tables", sum("tabular" in b for b in body),
      "equations", sum("equation" in b for b in body), "refs", len(bib))
