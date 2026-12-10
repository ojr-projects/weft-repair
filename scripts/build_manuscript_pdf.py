#!/usr/bin/env python3
"""Stage M6.5 — deterministic single-PDF typesetting of the converged manuscript.

    python3 scripts/build_manuscript_pdf.py                 # -> manuscript/weft_repair_manuscript.pdf
    python3 scripts/build_manuscript_pdf.py --tex out.tex   # also keep the generated LaTeX
    python3 scripts/build_manuscript_pdf.py --lint-only     # run the §2.3 pre-typeset lint gate only

Sources of truth: ``manuscript/draft.md`` (title block, structured abstract, prose, equations,
tables, references, Extended Data Note 1, Supplementary Tables) and ``figures/*.pdf`` (main and
Extended Data figures, each carrying its canonical ``Fig. N | Title`` + ``a)``/``b)`` legend).

Pipeline (MANUSCRIPT_PROTOCOL §2.3):
  1. Pre-typeset lint gate (author, structured abstract <= 275 words, zero process tokens in the
     Abstract and Results, zero body backticks / bold-for-emphasis, no duplicate figure-legend
     section, numbered citations in order of first appearance). Any failure aborts the build.
  2. A small dependency-free Markdown -> LaTeX converter for the exact Markdown subset used by
     draft.md (headings, paragraphs, numbered lists, pipe tables, $...$/$$...$$ math, *italic*,
     **bold** abstract labels and reference volumes, `code`, bare URLs).
  3. The canonical preamble ``docs/templates/MANUSCRIPT_PREAMBLE.tex`` (Latin Modern Roman/Math/
     Mono, 24 mm margins, 1.12 leading, booktabs, navy links, no line numbers), compiled with
     XeLaTeX via ``tectonic``. SOURCE_DATE_EPOCH is pinned to the last git commit touching
     draft.md, so the PDF is byte-reproducible.

Layout: main figures are full-page floats placed right after the Results paragraph that first
cites them (180 mm wide, overhanging the 162 mm text block to 15 mm side margins); Extended Data
figures use the template's ``\\fullpagefigure``. Only typesetting decisions live here.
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
PREAMBLE = ROOT / "docs" / "templates" / "MANUSCRIPT_PREAMBLE.tex"
OUT_PDF = ROOT / "manuscript" / "weft_repair_manuscript.pdf"
FIGDIR = ROOT / "figures"
AUTHOR = "Oliver J. Rimington"

MAIN_FIGS = {1: "fig1_discovery", 2: "fig2_polbar", 3: "fig3_germline", 4: "fig4_somatic", 5: "fig5_normal_yeast"}
ED_FIGS = {1: "edfig1_governance", 2: "edfig2_pancancer_atlas", 3: "edfig3_exploratory_ko"}

# tectonic resolves fonts from its bundle by file name, not by family name: same Latin Modern
# families as the canonical template, addressed by their OpenType file names.
FONT_OVERRIDE = {
    r"\setmainfont{Latin Modern Roman}":
        r"\setmainfont{lmroman10}[Extension=.otf,UprightFont=*-regular,ItalicFont=*-italic,"
        r"BoldFont=*-bold,BoldItalicFont=*-bolditalic]",
    r"\setmathfont{Latin Modern Math}": r"\setmathfont{latinmodern-math.otf}",
    r"\setmonofont{Latin Modern Mono}[Scale=MatchLowercase]": r"\setmonofont{lmmono10-regular.otf}[Scale=MatchLowercase]",
    # amssymb redefines symbols unicode-math already provides (fatal "\eth already defined" under XeLaTeX)
    r"\usepackage{amsmath,amssymb}": r"\usepackage{amsmath}",
}

EXTRA_PREAMBLE = r"""
% ---- build-script additions (tables, URLs, page breaking) ----
\usepackage{colortbl}
\newcolumntype{Y}{>{\raggedright\arraybackslash}X}
\renewcommand{\arraystretch}{1.15}
\setlength{\tabcolsep}{3.5pt}
\urlstyle{same}
\setlength{\emergencystretch}{3em}
\clubpenalty=10000 \widowpenalty=10000
\setcounter{totalnumber}{4}\renewcommand{\floatpagefraction}{0.5}
% The template's \fullpagefigure wraps the image in a center environment whose extra vertical
% space overflows the page for figures taller than ~262 mm, leaving a blank page before them.
% Same geometry and centring, without the list-environment slack:
\renewcommand{\fullpagefigure}[1]{%
  \clearpage
  \newgeometry{top=12mm,bottom=14mm,left=15mm,right=15mm,footskip=6mm}%
  \thispagestyle{plain}%
  \vspace*{\fill}%
  \noindent\makebox[\textwidth][c]{\includegraphics[width=180mm,height=\dimexpr\textheight-4mm\relax,keepaspectratio]{#1}}\par
  \vspace*{\fill}%
  \clearpage
  \restoregeometry
}
"""

# ---------------------------------------------------------------- §2.3 lint gate
PROCESS_TOKENS = r"pre-regist|cryptograph|single-shot|one-shot|single-pass|unseal|VAL_DEV|VAULT_FINAL|" \
                 r"intermediate validation|post-audit|retir.*hypothesis|post-unblind|validation holdout|locked test set"
ABSTRACT_MAX_WORDS = 275
LABELS = ("**Motivation:**", "**Results:**", "**Conclusion:**")


def section(md: str, start: str, end: str) -> str:
    i = md.index(start)
    j = md.index(end, i + len(start))
    return md[i:j]


def abstract_text(md: str) -> str:
    return section(md, "## Abstract", "## 1. Introduction").split("\n", 1)[1].replace("---", "")


def words(text: str) -> int:
    text = re.sub(r"\$[^$]+\$", " X ", text)
    text = re.sub(r"[*#`]", "", text)
    return len([w for w in text.split() if re.search(r"\w", w)])


def cite_order(text: str) -> list[int]:
    seen: list[int] = []
    for grp in re.findall(r"\[(\d+(?:\s*[–,-]\s*\d+)*)\]", text):
        for part in re.split(r"\s*,\s*", grp):
            ab = re.split(r"\s*[–-]\s*", part)
            for k in range(int(ab[0]), int(ab[-1]) + 1):
                if k not in seen:
                    seen.append(k)
    return seen


def lint(md: str) -> list[str]:
    errs = []
    if AUTHOR not in md[: md.index("## Abstract")]:
        errs.append(f"author '{AUTHOR}' missing from title block")
    if re.search(r"placeholder", md, re.I):
        errs.append("'placeholder' string present")
    abstract = abstract_text(md)
    for lab in LABELS:
        if abstract.count(lab) != 1:
            errs.append(f"abstract label {lab} must appear exactly once")
    if "Availability:" in abstract:
        errs.append("abstract carries an 'Availability:' block")
    if words(abstract) > ABSTRACT_MAX_WORDS:
        errs.append(f"abstract has {words(abstract)} words > {ABSTRACT_MAX_WORDS}")
    results = section(md, "## 2. Results", "## 3. Discussion")
    for name, txt in (("Abstract", abstract), ("Results", results)):
        for m in re.finditer(PROCESS_TOKENS, txt, re.I):
            errs.append(f"process token '{m.group(0)}' in {name}: …{txt[max(0, m.start() - 40):m.end() + 20]}…")
    body = section(md, "## Abstract", "## Code and Data Availability") + \
        section(md, "### Extended Data Note 1", "## Supplementary Material")
    for ln in body.splitlines():
        if ln.startswith(("|", "#")):
            continue
        if "`" in ln:
            errs.append(f"inline backtick in body prose: {ln[:80]}…")
        bold = [b for b in re.findall(r"\*\*[^*]+\*\*", ln) if b not in LABELS]
        if bold:
            errs.append(f"bold-for-emphasis in body prose: {bold}")
    if re.search(r"^##+ .*Figure (Captions|Legends)", md, re.M | re.I):
        errs.append("duplicate '## Figure Captions/Legends' section present")
    cited = section(md, "# ", "## References") + section(md, "## Extended Data", "## Supplementary Material")
    seen = cite_order(cited)
    if seen != list(range(1, len(seen) + 1)):
        errs.append(f"citations not numbered by first appearance: {seen}")
    nref = len(re.findall(r"^\d+\. ", section(md, "## References", "## Extended Data"), re.M))
    if nref != len(seen):
        errs.append(f"{nref} references listed but {len(seen)} cited")
    return errs


# ---------------------------------------------------------------- inline conversion
def esc_text(s: str) -> str:
    return "".join({
        "\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "#": r"\#", "_": r"\_",
        "{": r"\{", "}": r"\}", "~": r"$\sim$", "^": r"\^{}", "′": r"\ensuremath{'}",
        # Latin Modern text fonts lack these glyphs: set them from Latin Modern Math (same family)
        "γ": r"\ensuremath{\gamma}", "ρ": r"\ensuremath{\rho}", "≈": r"\ensuremath{\approx}",
        "≤": r"\ensuremath{\le}", "≥": r"\ensuremath{\ge}",
    }.get(ch, ch) for ch in s)


def esc_code(s: str) -> str:
    """Monospace with line-break opportunities after path/identifier separators."""
    out = []
    for ch in s:
        e = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "#": r"\#", "_": r"\_",
             "{": r"\{", "}": r"\}", "~": r"\textasciitilde{}", "^": r"\^{}", "$": r"\$"}.get(ch, ch)
        out.append(e + (r"\allowbreak{}" if ch in "/_,.{-" else ""))
    if out and out[-1].endswith(r"\allowbreak{}"):  # never break between a path and its closing punctuation
        out[-1] = out[-1][: -len(r"\allowbreak{}")]
    return r"\texttt{" + "".join(out) + "}"


def inline(s: str, cell: bool = False) -> str:
    keep: list[str] = []

    def stash(tex: str) -> str:
        keep.append(tex)
        return f"\x00{len(keep) - 1}\x00"

    s = re.sub(r"`([^`]+)`", lambda m: stash(esc_code(m.group(1))), s)
    s = re.sub(r"\$\$(.+?)\$\$", lambda m: stash(r"\[" + m.group(1) + r"\]"), s)
    s = re.sub(r"\$(.+?)\$", lambda m: stash("$" + m.group(1) + "$"), s)
    s = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", lambda m: m.group(1), s)  # links -> text
    s = re.sub(r"https?://\S+?(?=[\s)]*$|\s)", lambda m: stash(r"\url{" + m.group(0) + "}"), s)
    s = esc_text(s)
    if cell:  # table cells: allow line breaks after slashes in long slash-joined names
        s = s.replace("/", r"/\allowbreak{}")
    s = re.sub(r"\b(Figs?\.|Tables?|Table S\d|§|Methods §) (?=[\dS])", r"\1~", s)
    s = re.sub(r"(Extended Data|Supplementary) (?=(Fig|Table|Note))", r"\1~", s)
    s = re.sub(r"(\d) (bp|nt|kb|df|donors\b)", r"\1~\2", s)
    s = re.sub(r"(?<![\w*\\])\*\*(?!\s)(.+?)(?<!\s)\*\*(?![\w*])", r"\\textbf{\1}", s)
    s = re.sub(r"(?<![\w*\\])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])", r"\\textit{\1}", s)
    return re.sub(r"\x00(\d+)\x00", lambda m: keep[int(m.group(1))], s)


def plain(s: str) -> str:
    """PDF-bookmark text: strip Markdown/math markup."""
    s = re.sub(r"\\mathbb\{(\w)\}", r"\1", s).replace(r"\otimes", "⊗").replace("$", "")
    s = re.sub(r"\\[A-Za-z]+", "", s)
    return re.sub(r"[{}*`_^]", "", s).strip()


# ---------------------------------------------------------------- figures
def figpath(stem: str) -> Path:
    pdf = FIGDIR / f"{stem}.pdf"
    if not pdf.exists():
        sys.exit(f"missing figure {pdf}")
    return pdf


def fig_height_mm(pdf: Path) -> float:
    m = re.search(rb"/MediaBox\s*\[\s*[\d.]+\s+[\d.]+\s+([\d.]+)\s+([\d.]+)\s*\]", pdf.read_bytes())
    if not m:
        sys.exit(f"cannot read MediaBox of {pdf}")
    return float(m.group(2)) / 72 * 25.4


def main_figure_float(n: int) -> str:
    """Full-page float; figures taller than ~240 mm are lifted into the top margin so they clear
    the page number (each figure carries its own legend, so there is no LaTeX caption)."""
    pdf = figpath(MAIN_FIGS[n])
    lift = r"\vspace*{-14mm}" if fig_height_mm(pdf) > 240 else ""
    return (r"\begin{figure}[p]" + lift + rf"\phantomsection\pdfbookmark[2]{{Fig. {n}}}{{fig{n}}}"
            r"\makebox[\textwidth][c]{\includegraphics[width=180mm,height=\dimexpr\textheight+12mm\relax,"
            r"keepaspectratio]{" + pdf.as_posix() + r"}}\end{figure}")


def ed_figures() -> str:
    return "\n".join(rf"\fullpagefigure{{{figpath(stem).as_posix()}}}" for stem in ED_FIGS.values())


def fig_mentions(text: str) -> set[int]:
    out: set[int] = set()
    for a, b in re.findall(r"(?<!Data )Figs?\.? (\d)(?:–(\d)(?![a-z]))?", text):
        out |= set(range(int(a), int(b or a) + 1))
    return out


# ---------------------------------------------------------------- block conversion
def table(rows: list[str], small: str, cap: str, rules: bool = False) -> str:
    cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
    head, body = cells[0], cells[2:]
    n = len(head)
    raw = [max(len(re.sub(r"\$[^$]*\$|`|\\\w+", "xx", r[j])) for r in [head] + body) for j in range(n)]
    w = [min(max(x, 6), 70) ** 0.5 for x in raw]
    w = [n * x / sum(w) for x in w]
    spec = "".join(rf">{{\hsize={x:.3f}\hsize}}Y" for x in w)
    hdr = " & ".join(r"\textbf{" + inline(c, cell=True) + "}" for c in head) + r" \\"
    capr = rf"\multicolumn{{{n}}}{{@{{}}p{{\linewidth}}@{{}}}}{{\small {cap}}}\\[3pt]"
    lab = cap.split("}")[0] + "}"
    contr = r"\multicolumn{%d}{@{}l@{}}{\small %s (continued)}\\[3pt]" % (n, lab)
    keep_whole = len(body) <= 15  # short tables are one unbreakable block that moves whole to the next page
    if keep_whole:
        lines = [rf"\par\medskip\noindent{{{small}\begin{{tabularx}}{{\linewidth}}{{@{{}}{spec}@{{}}}}", capr,
                 r"\toprule", hdr, r"\midrule"]
    else:
        lines = [rf"\par\medskip{{{small}\begin{{xltabular}}{{\linewidth}}{{@{{}}{spec}@{{}}}}", capr, r"\toprule",
                 hdr, r"\midrule", r"\endfirsthead", contr, r"\toprule", hdr, r"\midrule", r"\endhead",
                 r"\bottomrule", r"\endlastfoot"]
    for k, r in enumerate(body):
        lines.append(" & ".join(inline(c, cell=True) for c in r) + r" \\")
        if rules and k < len(body) - 1:  # thin grey row separators (main tables are dense)
            lines.append(r"\arrayrulecolor{black!30}\specialrule{0.3pt}{2pt}{2pt}\arrayrulecolor{black}")
    lines.append(r"\bottomrule\end{tabularx}}\par\medskip" if keep_whole else r"\end{xltabular}}\par\medskip")
    return "\n".join(lines)


def caption(txt: str) -> str:
    lab, _, rest = txt.partition("|")
    return r"\textbf{" + inline(lab.strip()) + r"} \textbar{} \textbf{" + inline(rest.strip()) + "}"


def convert(md: str) -> tuple[str, str, str]:
    lines = md.splitlines()
    out: list[str] = []
    title = date = ""
    pending_caption = None
    zone = "front"  # front | results | back | supp
    placed: set[int] = set()
    i = bm = 0
    while i < len(lines):
        st = lines[i].strip()
        if not st or st == "---":
            i += 1
            continue
        if st.startswith("# "):
            title = st[2:].strip()
            i += 1
            meta = []
            while not lines[i].startswith("## "):
                if lines[i].strip():
                    meta.append(lines[i].strip())
                i += 1
            assert meta and meta[0] == AUTHOR, meta
            date = meta[1] if len(meta) > 1 else ""
            out.append(rf"\preprinttitleblock{{{inline(title)}}}{{{inline(date)}}}")
            continue
        if re.match(r"### (Supplementary )?Table ", st):
            pending_caption = caption(st[4:])
            i += 1
            continue
        if st.startswith("## ") or st.startswith("### "):
            lvl = "section" if st.startswith("## ") else "subsection"
            txt = st.lstrip("#").strip()
            bm += 1
            if lvl == "section":
                zone = "results" if txt == "2. Results" else "supp" if txt == "Supplementary Material" else \
                    "back" if zone == "results" else zone
                if txt == "Supplementary Material":
                    out.append(r"\clearpage")
            if txt.startswith("Extended Data Note"):
                out.append(r"\clearpage")
            out.append(rf"\{lvl}*{{\texorpdfstring{{{inline(txt)}}}{{{plain(txt)}}}}}"
                       + rf"\pdfbookmark[{0 if lvl == 'section' else 1}]{{{plain(txt)}}}{{s{bm}}}")
            i += 1
            if txt == "Extended Data":  # intro sentence, then the Extended Data figure pages
                while not lines[i].strip():
                    i += 1
                out.append(inline(lines[i].strip()) + "\n")
                i += 1
                out.append(ed_figures())
            continue
        if st.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append(lines[i])
                i += 1
            assert pending_caption, f"table without a '### Table N | Title' caption near line {i}"
            out.append(table(rows, r"\scriptsize" if zone == "supp" else r"\footnotesize", pending_caption,
                             rules=zone != "supp"))
            pending_caption = None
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
                else:
                    break
            refs = "References" in out[-1]
            out.append((r"{\small" if refs else "{") + r"\begin{enumerate}"
                       + ("[leftmargin=2.2em,itemsep=1pt]" if refs else ""))
            out += [rf"\item[{num}.] " + inline(body) for num, body in items]
            out.append(r"\end{enumerate}}")
            continue
        para = []
        while i < len(lines):
            s2 = lines[i].strip()
            if not s2 or s2 == "---" or s2.startswith(("#", "|")) or (para and re.match(r"\d+\. ", s2)):
                break
            para.append(s2)
            i += 1
        out.append("\n".join(inline(p) for p in para) + "\n")
        if zone == "results":  # main figures float right after the paragraph that first cites them
            for n in sorted(fig_mentions(" ".join(para)) - placed):
                if n in MAIN_FIGS:
                    out.append(main_figure_float(n))
                    placed.add(n)
    missing = set(MAIN_FIGS) - placed
    if missing:
        sys.exit(f"main figures never cited in Results: {sorted(missing)}")
    return title, date, "\n".join(out)


def source_date_epoch() -> str:
    try:
        t = subprocess.run(["git", "log", "-1", "--format=%ct", "--", str(DRAFT)], cwd=ROOT,
                           capture_output=True, text=True, check=True).stdout.strip()
        return t or "1796083200"
    except Exception:
        return "1796083200"


def preamble(title: str, date: str) -> str:
    pre = PREAMBLE.read_text(encoding="utf-8")
    for a, b in FONT_OVERRIDE.items():
        assert a in pre, f"template font line changed: {a}"
        pre = pre.replace(a, b)
    return pre.replace("__TITLE__", plain(title)).replace("__DATE__", date) + EXTRA_PREAMBLE + "\n\\begin{document}\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tex", help="also write the generated LaTeX here")
    ap.add_argument("--out", default=str(OUT_PDF))
    ap.add_argument("--lint-only", action="store_true")
    a = ap.parse_args()
    md = DRAFT.read_text(encoding="utf-8")
    errs = lint(md)
    print(f"lint gate (§2.3): {'PASS' if not errs else 'FAIL'}  (abstract {words(abstract_text(md))} words)")
    for e in errs:
        print("  -", e)
    if errs:
        sys.exit(1)
    if a.lint_only:
        return
    title, date, body = convert(md)
    tex = preamble(title, date) + body + "\n\\end{document}\n"
    if a.tex:
        Path(a.tex).write_text(tex, encoding="utf-8")
    tectonic = shutil.which("tectonic") or os.path.expanduser("~/.local/bin/tectonic")
    env = dict(os.environ, SOURCE_DATE_EPOCH=source_date_epoch())
    with tempfile.TemporaryDirectory() as td:
        src = Path(td) / "weft_repair_manuscript.tex"
        src.write_text(tex, encoding="utf-8")
        r = subprocess.run([tectonic, "--keep-logs", "-c", "minimal", str(src)], cwd=td, env=env,
                           capture_output=True, text=True)
        log = Path(td) / "weft_repair_manuscript.log"
        logtxt = log.read_text(errors="replace") if log.exists() else ""
        if r.returncode != 0:
            sys.stderr.write(r.stdout[-4000:] + r.stderr[-4000:])
            sys.exit("tectonic failed")
        missing = sorted(set(re.findall(r"There is no (.) \(U\+([0-9A-F]+)\)", logtxt)))
        over = re.findall(r"Overfull \\hbox \((\d+\.\d+)pt too wide\)[^\n]*lines? (\d+)", logtxt)
        bad = [o for o in over if float(o[0]) > 1.0]
        vbad = re.findall(r"Overfull \\vbox \((\d+\.\d+)pt too high\)", logtxt)
        big = re.findall(r"Float too large for page by ([\d.]+)pt", logtxt)
        shutil.copyfile(Path(td) / "weft_repair_manuscript.pdf", a.out)
    print(f"wrote {a.out}")
    print(f"missing glyphs: {missing or 'none'}")
    print(f"overfull hboxes > 1pt: {len(bad)}" + (f" {bad[:12]}" if bad else ""))
    print(f"overfull vboxes: {vbad or 0}; oversize floats: {big or 0}")
    if missing:
        sys.exit("missing glyphs — fix font coverage")


if __name__ == "__main__":
    main()
