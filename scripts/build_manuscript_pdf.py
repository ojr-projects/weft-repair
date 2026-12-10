#!/usr/bin/env python3
"""Stage M6.5 — deterministic single-PDF typesetting of the converged manuscript.

    python3 scripts/build_manuscript_pdf.py            # -> manuscript/weft_repair_manuscript.pdf
    python3 scripts/build_manuscript_pdf.py --tex out.tex   # also keep the generated LaTeX

Source of truth: ``manuscript/draft.md`` (prose, equations, tables, references,
Supplementary Tables, Extended Data Note 1) and ``figures/*.pdf`` (main + Extended
Data figures, each with its full legend baked in beneath the image).

Pipeline: a small, dependency-free Markdown -> LaTeX converter written for the exact
Markdown subset used by draft.md (headings, paragraphs, numbered lists, pipe tables,
$...$ / $$...$$ math, *italic*, **bold** reference volumes, `code`, bare URLs), then
XeLaTeX via ``tectonic``. Output is byte-reproducible: SOURCE_DATE_EPOCH is pinned to
the last git commit touching draft.md.

Typography (MANUSCRIPT_PROTOCOL §2.2): one serif family throughout (TeX Gyre Termes
text + TeX Gyre Termes Math), Roman + italic only in body prose; bold only for
headings, table/figure labels and table header rows (plus reference volume numbers,
the standard bibliographic convention); monospace only for file paths, commands and
code identifiers. Back-ticked plain numbers / genome builds / cell-line names (which
§2.2 Rule 2 says must not be monospace) are set in Roman automatically.

Only typesetting decisions live here; no manuscript wording is rewritten, except that
the §6 pointer sentence to FIGURE_SPEC.md is replaced by the figures themselves.
"""
from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DRAFT = ROOT / "manuscript" / "draft.md"
OUT_PDF = ROOT / "manuscript" / "weft_repair_manuscript.pdf"
FIGDIR = ROOT / "figures"

FIGURES = [  # (bookmark label, file stem) — legends are baked into each PDF canvas
    ("Fig. 1", "fig1_discovery"),
    ("Fig. 2", "fig2_polbar"),
    ("Fig. 3", "fig3_germline"),
    ("Fig. 4", "fig4_somatic"),
    ("Fig. 5", "fig5_normal_yeast"),
    ("Extended Data Fig. 1", "edfig1_pancancer_atlas"),
    ("Extended Data Fig. 2", "edfig2_exploratory_ko"),
    ("Extended Data Fig. 3", "edfig3_governance"),
]

# back-ticked tokens that are data values, not code: set them in Roman (§2.2 Rule 2)
ROMAN_CODE = re.compile(r"[\d,]+|chr\d+|GRCh3[78]|hg19|IMR90|GM06990|K562|HeLa_S3|1000G|SBS\d+")

PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage[a4paper,top=25mm,bottom=25mm,left=25mm,right=25mm]{geometry}
\usepackage{fontspec}
\usepackage{unicode-math}
\setmainfont{texgyretermes}[Extension=.otf,UprightFont=*-regular,ItalicFont=*-italic,
  BoldFont=*-bold,BoldItalicFont=*-bolditalic]
\setmathfont{texgyretermes-math.otf}
\setmonofont{lmmono10-regular.otf}[Scale=MatchLowercase]
\linespread{1.18}
\usepackage{xcolor,colortbl}
\usepackage{graphicx,xltabular,booktabs,array,enumitem,caption,titlesec,lineno}
\usepackage[hidelinks,bookmarksnumbered=false]{hyperref}
\urlstyle{same}
\setlength{\emergencystretch}{3em}
\clubpenalty=10000 \widowpenalty=10000
\titleformat{\section}{\normalfont\large\bfseries\raggedright}{}{0pt}{}
\titleformat{\subsection}{\normalfont\normalsize\bfseries\raggedright}{}{0pt}{}
\titlespacing*{\section}{0pt}{16pt plus 4pt minus 2pt}{6pt plus 2pt}
\titlespacing*{\subsection}{0pt}{12pt plus 3pt minus 2pt}{4pt plus 2pt}
\setlist[enumerate]{leftmargin=1.6em,itemsep=2pt,topsep=4pt}
\captionsetup[table]{font=small,labelformat=empty,justification=raggedright,singlelinecheck=false,skip=4pt}
\newcolumntype{Y}{>{\raggedright\arraybackslash}X}
\renewcommand{\arraystretch}{1.15}
\setlength{\tabcolsep}{3.5pt}
\renewcommand{\linenumberfont}{\normalfont\tiny\color{black!45}}
\hypersetup{pdftitle={%(title)s},pdfauthor={weft-repair},pdfcreator={scripts/build_manuscript_pdf.py (tectonic/XeLaTeX)}}
\begin{document}
"""


# ---------------------------------------------------------------- inline conversion
def esc_text(s: str) -> str:
    out = []
    for ch in s:
        out.append({
            "\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "#": r"\#", "_": r"\_",
            "{": r"\{", "}": r"\}", "~": r"$\sim$", "^": r"\^{}",
            "′": r"\ensuremath{'}",
        }.get(ch, ch))
    return "".join(out)


def esc_code(s: str) -> str:
    """Monospace with line-break opportunities after path/identifier separators."""
    out = []
    for ch in s:
        e = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "#": r"\#", "_": r"\_",
             "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\^{}", "$": r"\$"}.get(ch, ch)
        out.append(e + (r"\allowbreak{}" if ch in "/_,.{-" else ""))
    return r"\texttt{" + "".join(out) + "}"


def inline(s: str) -> str:
    """Convert one line/cell of Markdown inline syntax to LaTeX."""
    keep: list[str] = []

    def stash(tex: str) -> str:
        keep.append(tex)
        return f"\x00{len(keep) - 1}\x00"

    def code(m):
        body = m.group(1)
        if ROMAN_CODE.fullmatch(body):
            return stash(esc_text(body.replace("HeLa_S3", "HeLa S3")))
        return stash(esc_code(body))

    s = re.sub(r"`([^`]+)`", code, s)
    s = re.sub(r"\$\$(.+?)\$\$", lambda m: stash(r"\[" + m.group(1) + r"\]"), s)
    s = re.sub(r"\$(.+?)\$", lambda m: stash("$" + m.group(1) + "$"), s)
    s = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", lambda m: m.group(1), s)  # links -> text
    s = re.sub(r"https?://\S+?(?=[\s)]*$|\s)", lambda m: stash(r"\url{" + m.group(0) + "}"), s)
    s = esc_text(s)
    s = re.sub(r"\b(Figs?\.|Tables?|Table S\d|§|Methods §) (?=[\dS])", r"\1~", s)
    s = re.sub(r"(Extended Data|Supplementary) (?=(Fig|Table|Note))", r"\1~", s)
    s = re.sub(r"(\d) (bp|nt|kb|df|donors\b)", r"\1~\2", s)
    s = re.sub(r"(?<![\w*\\])\*\*(?!\s)(.+?)(?<!\s)\*\*(?![\w*])", r"\\textbf{\1}", s)
    s = re.sub(r"(?<![\w*\\])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"\\textit{\1}", s)
    s = re.sub(r"\x00(\d+)\x00", lambda m: keep[int(m.group(1))], s)
    return s


def plain(s: str) -> str:
    """PDF-bookmark text: strip Markdown/math markup."""
    s = re.sub(r"\\mathbb\{(\w)\}", r"\1", s)
    s = s.replace(r"\otimes", "⊗").replace("$", "")
    s = re.sub(r"\\[A-Za-z]+", "", s)
    return re.sub(r"[{}*`_^]", "", s).strip()


# ---------------------------------------------------------------- block conversion
def table(rows: list[str], small: str, cap: str, rules: bool = False) -> str:
    cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
    head, body = cells[0], [r for r in cells[2:]]
    n = len(head)
    # column widths ~ sqrt of the longest cell (capped), normalised so they sum to n
    raw = [max(len(re.sub(r"\$[^$]*\$|`|\\\w+", "xx", r[j])) for r in [head] + body) for j in range(n)]
    w = [min(max(x, 6), 70) ** 0.5 for x in raw]
    w = [n * x / sum(w) for x in w]
    spec = "".join(rf">{{\hsize={x:.3f}\hsize}}Y" for x in w)
    hdr = " & ".join(r"\textbf{" + inline(c) + "}" for c in head) + r" \\"
    capr = rf"\multicolumn{{{n}}}{{@{{}}p{{\linewidth}}@{{}}}}{{\small {cap}}}\\[3pt]"
    lab = cap.split("}")[0] + "}"
    contr = r"\multicolumn{%d}{@{}l@{}}{\small %s (continued)}\\[3pt]" % (n, lab)
    lines = [rf"\par\medskip{{{small}\begin{{xltabular}}{{\linewidth}}{{@{{}}{spec}@{{}}}}", capr, r"\toprule", hdr,
             r"\midrule", r"\endfirsthead", contr, r"\toprule", hdr, r"\midrule", r"\endhead",
             r"\bottomrule", r"\endlastfoot"]
    keep_whole = len(body) <= 10  # short tables never split: move whole to next page instead
    for k, r in enumerate(body):
        end = r" \\*" if keep_whole and k < len(body) - 1 else r" \\"
        lines.append(" & ".join(inline(c) for c in r) + end)
        if rules and k < len(body) - 1:  # thin grey row separators (main tables are dense)
            lines.append(r"\arrayrulecolor{black!30}\specialrule{0.3pt}{2pt}{2pt}\arrayrulecolor{black}")
    lines.append(r"\end{xltabular}}")
    return "\n".join(lines)


def figures_block() -> str:
    out = [r"\clearpage\nolinenumbers",
           r"\newgeometry{top=12mm,bottom=14mm,left=15mm,right=15mm,footskip=7mm}"]
    for label, stem in FIGURES:
        pdf = FIGDIR / f"{stem}.pdf"
        if not pdf.exists():
            sys.exit(f"missing figure {pdf}")
        out += [r"\clearpage\phantomsection" + rf"\pdfbookmark[2]{{{label}}}{{{stem}}}",
                r"\noindent\makebox[\textwidth][c]{\includegraphics[width=180mm,height=\textheight,keepaspectratio]{"
                + pdf.as_posix() + "}}"]
    out += [r"\clearpage\restoregeometry\linenumbers"]
    return "\n".join(out)


def convert(md: str) -> tuple[str, str]:
    lines = md.splitlines()
    out: list[str] = []
    title = ""
    pending_caption = None
    table_no = 0
    in_supp = False
    i = 0
    bm = 0
    while i < len(lines):
        ln = lines[i]
        st = ln.strip()
        if not st or st == "---":
            i += 1
            continue
        if st.startswith("# "):
            title = st[2:].strip()
            out += [r"\begin{center}", r"{\LARGE\bfseries\raggedright " + inline(title) + r"\par}", r"\end{center}",
                    r"\vspace{4pt}\linenumbers"]
            i += 1
            continue
        if st.startswith("### Supplementary Table"):
            pending_caption = st[4:].strip()
            i += 1
            continue
        if st.startswith("## ") or st.startswith("### "):
            lvl = "section" if st.startswith("## ") else "subsection"
            txt = st.lstrip("#").strip()
            bm += 1
            depth = 0 if lvl == "section" else 1
            out.append(rf"\{lvl}*{{\texorpdfstring{{{inline(txt)}}}{{{plain(txt)}}}}}"
                       + rf"\pdfbookmark[{depth}]{{{plain(txt)}}}{{s{bm}}}")
            in_supp = txt.startswith("7.") or in_supp and not txt.startswith("8.")
            if txt.startswith("6. Figure Legends"):
                # replace the FIGURE_SPEC pointer paragraph by the figures themselves
                i += 1
                while i < len(lines) and lines[i].strip() in ("",):
                    i += 1
                i += 1  # skip the pointer paragraph
                out.append(r"\noindent Main Figures 1--5 and Extended Data Figures 1--3 follow, one per page; each "
                           r"full legend is rendered directly beneath its image (verbatim copies in "
                           r"\texttt{manuscript/FIGURE\_SPEC.md}, Section 2).")
                out.append(figures_block())
                continue
            if txt.startswith("8."):
                out.insert(len(out) - 1, r"\clearpage")
            i += 1
            continue
        if st.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append(lines[i])
                i += 1
            if pending_caption:
                lab, _, rest = pending_caption.partition("|")
                cap = r"\textbf{" + inline(lab.strip()) + r"} \textbar{} \textbf{" + inline(rest.strip()) + "}"
                pending_caption = None
            else:
                table_no += 1
                cap = rf"\textbf{{Table {table_no}}}"
            out.append(table(rows, r"\scriptsize" if in_supp else r"\footnotesize", cap, rules=not in_supp))
            out.append(r"\medskip")
            continue
        if re.match(r"\d+\. ", st):
            items = []
            while i < len(lines):
                s2 = lines[i].strip()
                if re.match(r"\d+\. ", s2):
                    num, _, body = s2.partition(". ")
                    items.append((num, body))
                    i += 1
                elif not s2 and i + 1 < len(lines) and re.match(r"\d+\. ", lines[i + 1].strip()):
                    i += 1
                elif s2 and not s2.startswith(("#", "|", "---")) and items and lines[i - 1].strip():
                    items[-1] = (items[-1][0], items[-1][1] + " " + s2)  # lazy continuation
                    i += 1
                else:
                    break
            refs = out and "References" in out[-1]
            env = r"\begin{enumerate}" + ("[leftmargin=2.2em,itemsep=1pt]" if refs else "")
            out.append((r"{\small" if refs else "{") + env)
            for num, body in items:
                out.append(rf"\item[{num}.] " + inline(body))
            out.append(r"\end{enumerate}}")
            continue
        # paragraph: gather consecutive plain lines (display math stays inside the paragraph)
        para = []
        while i < len(lines):
            s2 = lines[i].strip()
            if not s2 or s2 == "---" or s2.startswith(("#", "|")) or (para and re.match(r"\d+\. ", s2)):
                break
            para.append(inline(s2))
            i += 1
        out.append("\n".join(para) + "\n")
    return title, "\n".join(out)


def source_date_epoch() -> str:
    try:
        t = subprocess.run(["git", "log", "-1", "--format=%ct", "--", str(DRAFT)], cwd=ROOT,
                           capture_output=True, text=True, check=True).stdout.strip()
        return t or "1796083200"
    except Exception:
        return "1796083200"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tex", help="also write the generated LaTeX here")
    ap.add_argument("--out", default=str(OUT_PDF))
    a = ap.parse_args()
    title, body = convert(DRAFT.read_text(encoding="utf-8"))
    tex = PREAMBLE.replace("%(title)s", plain(title)) + body + "\n\\end{document}\n"
    if a.tex:
        Path(a.tex).write_text(tex, encoding="utf-8")
    tectonic = shutil.which("tectonic") or os.path.expanduser("~/.local/bin/tectonic")
    env = dict(os.environ, SOURCE_DATE_EPOCH=source_date_epoch())
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "weft_repair_manuscript.tex"
        src.write_text(tex, encoding="utf-8")
        r = subprocess.run([tectonic, "--keep-logs", "-c", "minimal", str(src)], cwd=td, env=env,
                           capture_output=True, text=True)
        log = (Path(td) / "weft_repair_manuscript.log")
        logtxt = log.read_text(errors="replace") if log.exists() else ""
        if r.returncode != 0:
            sys.stderr.write(r.stdout[-4000:] + r.stderr[-4000:])
            sys.exit("tectonic failed")
        missing = sorted(set(re.findall(r"There is no (.) \(U\+([0-9A-F]+)\)", logtxt)))
        over = re.findall(r"Overfull \\hbox \((\d+\.\d+)pt too wide\)[^\n]*lines? (\d+)", logtxt)
        bad = [o for o in over if float(o[0]) > 1.0]
        vbad = re.findall(r"Overfull \\vbox \((\d+\.\d+)pt too high\)[^\n]*", logtxt)
        shutil.copyfile(Path(td) / "weft_repair_manuscript.pdf", a.out)
    print(f"wrote {a.out}")
    print(f"missing glyphs: {missing or 'none'}")
    print(f"overfull hboxes > 1pt: {len(bad)}" + (f" {bad[:12]}" if bad else ""))
    print(f"overfull vboxes: {vbad or 0}")
    if missing:
        sys.exit("missing glyphs — fix font coverage")


if __name__ == "__main__":
    main()
