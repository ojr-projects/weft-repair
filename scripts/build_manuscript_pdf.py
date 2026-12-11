#!/usr/bin/env python3
"""Stage M6.5 — deterministic single-PDF typesetting of the converged manuscript.

    python3 scripts/build_manuscript_pdf.py                 # -> manuscript/weft_repair_manuscript.pdf
    python3 scripts/build_manuscript_pdf.py --tex out.tex   # also keep the generated LaTeX
    python3 scripts/build_manuscript_pdf.py --lint-only     # run the §2.3 + §2.4 pre-typeset lint gate only

Sources of truth: ``manuscript/draft.md`` (title block, structured abstract, prose, equations,
tables, references, Supplementary Note 1, Supplementary Tables) and ``figures/*.pdf`` (main and
Extended Data figures, each carrying its canonical ``Fig. N | Title`` + ``a)``/``b)`` legend).
``figures/process_governance.*`` is repository documentation and is never embedded.

Pipeline (MANUSCRIPT_PROTOCOL §2.3 + §2.4):
  1. Pre-typeset lint gate. §2.3: author, structured abstract <= 275 words, zero process tokens
     anywhere in the manuscript, exact model versions in the closing AI declaration, zero body backticks / bold-for-emphasis, no duplicate figure-legend
     section, numbered citations in order of first appearance. §2.4: GitHub URL in Code and data
     availability, zero computer e-notation, zero raw underscores outside math/code/URLs and the
     traceability table, monotonic Table 1, 2 / S1, S2 ... order, a "Supplementary Note 1 |"
     header, vertically centred (m-type) table columns, bracketed [n] references with https://doi.org/ links, zero US spellings in the prose
     and in the figure scripts' strings, and no process labels or development-benchmark words
     (Stage-0, PASS, guardrails, arms, anchor, ledger, benchmark) in figure text; withdrawn phrases
     (WITHDRAWN) and citations of Extended Data figures that do not exist. Any failure
     aborts the build.
  2. A small dependency-free Markdown -> LaTeX converter for the exact Markdown subset used by
     draft.md (headings, paragraphs, numbered lists, pipe tables, $...$/$$...$$ math, *italic*,
     **bold** abstract labels and reference volumes, `code`, bare URLs).
  3. The canonical preamble ``docs/templates/MANUSCRIPT_PREAMBLE.tex`` (Latin Modern Roman/Math/
     Mono, 24 mm margins, 1.12 leading, booktabs, navy links, no line numbers), compiled with
     XeLaTeX via ``tectonic``. SOURCE_DATE_EPOCH is pinned to the last git commit touching
     draft.md, so the PDF is byte-reproducible.

House style (§2.4): table captions "Table N | Title." in bold with the last two words tied; bold
column headers; automatic \\busyrowsep grey rules whenever any body row wraps; italic statistical
symbols and no-break spaces inside short relational / numeric / unit expressions; references in the
template's preprintrefs list, with DOIs that break only at "/" boundaries.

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

MAIN_FIGS = {1: "fig1_discovery", 2: "fig2_effect_sizes", 3: "fig3_replication", 4: "fig4_normal_yeast"}
ED_FIGS = {1: "edfig1_pancancer_atlas", 2: "edfig2_exploratory_ko", 3: "edfig3_germline"}

# Canonical template loads Latin Modern by OpenType filename and omits amssymb natively.

EXTRA_PREAMBLE = r"""
% ---- build-script additions (tables, URLs, page breaking) ----
\usepackage{colortbl}
\newcolumntype{Y}{>{\raggedright\arraybackslash}X}
\renewcommand{\arraystretch}{1.15}
\setlength{\tabcolsep}{3.5pt}
\urlstyle{same}
\setlength{\emergencystretch}{3em}
\clubpenalty=10000 \widowpenalty=10000
\relpenalty=10000 \binoppenalty=10000  % never split a short inline relation such as $p = 0.04$
\setcounter{totalnumber}{4}\renewcommand{\floatpagefraction}{0.5}
% The template's \fullpagefigure wraps the image in a center environment whose extra vertical
% space overflows the page for figures taller than ~262 mm, leaving a blank page before them.
% Same geometry and centring, without the list-environment slack:
\renewcommand{\fullpagefigure}[1]{%
  \clearpage
  \newgeometry{top=12mm,bottom=14mm,left=15mm,right=15mm,footskip=6mm}%
  \thispagestyle{plain}%
  \vspace*{\fill}%
  \noindent\makebox[\textwidth][c]{\includegraphics[width=180mm,height=\dimexpr\textheight-12mm\relax,keepaspectratio]{#1}}\par
  \vspace*{\fill}%
  \clearpage
  \restoregeometry
}
% Same fix for the banner variant (the Extended Data heading atop Extended Data Fig. 1).
\renewcommand{\fullpagefigurebanner}[2]{%
  \clearpage
  \newgeometry{top=12mm,bottom=14mm,left=15mm,right=15mm,footskip=6mm}%
  \thispagestyle{plain}%
  \phantomsection\pdfbookmark[0]{#1}{edbanner}%
  {\normalfont\large\bfseries #1\par}\vspace{4pt}%
  \vspace*{\fill}%
  \noindent\makebox[\textwidth][c]{\includegraphics[width=180mm,height=\dimexpr\textheight-14mm\relax,keepaspectratio]{#2}}\par
  \vspace*{\fill}%
  \clearpage
  \restoregeometry
}
"""

# ---------------------------------------------------------------- §2.3 lint gate
PROCESS_TOKENS = (r"\bvaults?\b|unseal|sha-?256|cryptograph|single-shot|one-shot|single-pass|pre-regist|hill-?climb|"
                  r"goodhart|sandbag|VAL_DEV|VAULT_FINAL|post-audit|post-unblind|adversarial audit|audit pass|\bsteers?\b|"
                  r"intermediate validation|validation holdout|locked test|retir.*hypothesis|Extended Data Note|"
                  r"process_governance|edfig1_governance|Google Gemini models|Anthropic Claude models")
AI_VERSIONS = ("Gemini Neon", "Claude Fable 5.2", "Claude Opus 5.5")
ABSTRACT_MAX_WORDS = 275
# §2.4.5 / §2.4.8(viii): common US spellings; quoted external identifiers (reference titles, code
# paths, URLs, matplotlib keywords) are exempt.
US_SPELLING = (r"\b(?:tumors?|colors?|colored|analyz\w*|model(?:ing|ed)|localiz\w*|artifacts?|generaliz\w*|"
               r"regulariz\w*|characteriz\w*|standardiz\w*|favor(?:s|ed|ing|able)?|neighbor\w*|cent(?:er|ered|ers)|"
               r"summariz\w*|organiz\w*|normaliz\w*|stabiliz\w*|optimiz\w*|minimiz\w*|maximiz\w*|recogniz\w*|"
               r"esophag\w*|behavior\w*|label(?:ed|ing)|randomiz\w*|parameteriz\w*|utiliz\w*|emphasiz\w*|"
               r"polariz\w*|visualiz\w*|prioritiz\w*|harmoniz\w*|catalogs?|"
               r"\w{3,}(?<![sS])iz(?:e|ed|es|ing|ations?)|\w+yz(?:e|ed|es|ing))\b")  # generic -ize / -yze
MPL_KEYWORDS = {"center", "lower center", "upper center", "center left", "center right", "center_baseline"}
DOI_EXEMPT = {16: "arxiv.org", 17: "arxiv.org", 26: "ISBN", 51: "jstor.org"}  # preprints, a book, a 1979 article
MAIN_FIG_PROCESS = r"pre-regist|locked test|VAULT_FINAL|VAL_DEV|validation holdout|unseal|Extended Data Note|Stage[ -]0"
# development-benchmark vocabulary that must not reach a rendered legend, label or annotation
FIG_BENCH_WORDS = r"\bStage[ -]?0\b|\bPASS(?:ED)?\b|\bguardrails?\b|\barms?\b|\banchor(?:s|ed)?\b|\bledgers?\b|\bbenchmark\w*"
# phrases withdrawn from the paper: refused in the draft and anywhere in the plotting scripts (comments and
# docstrings included; file paths exempt). "mechanism" is refused in the title only.
WITHDRAWN = (r"plain-language|\bround-\d|minor-groove|replicated: signature classes|signature classes 6/7|"
             r"confirmatory tallies|pre-specified confirmatory counts|\bbenchmark(?:s|ed|ing)?\b(?!/)")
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


def strip_exempt(text: str) -> str:
    """Drop math, code spans and URLs: identifiers exempt from the prose checks."""
    text = re.sub(r"\$\$.+?\$\$|\$[^$]+\$", " ", text)
    text = re.sub(r"`[^`]*`", " ", text)
    return re.sub(r"https?://\S+", " ", text)


def figure_script_strings() -> list[tuple[str, int, str]]:
    """Every string literal in the figure scripts (legends, labels, annotations), minus docstrings."""
    import io
    import tokenize
    out = []
    for p in sorted((ROOT / "scripts").glob("plot_*.py")) + [ROOT / "scripts" / "figstyle.py"]:
        prev = None
        for t in tokenize.generate_tokens(io.StringIO(p.read_text(encoding="utf-8")).readline):
            if t.type == tokenize.STRING:
                body = re.sub(r"^[rRfFbBuU]*(\"\"\"|'''|\"|')|(\"\"\"|'''|\"|')$", "", t.string)
                docstring = t.string.lstrip("rRfFbBuU").startswith(('"""', "'''")) and \
                    (prev is None or prev.type in (tokenize.NEWLINE, tokenize.INDENT, tokenize.NL))
                if body not in MPL_KEYWORDS and not docstring:
                    out.append((p.name, t.start[0], body))
            if t.type not in (tokenize.COMMENT, tokenize.NL):
                prev = t
    return out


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
    if not re.search(r"^### Supplementary Note 1 \| \S", md, re.M):
        return errs + ["missing 'Supplementary Note 1 | Title' pipe header"]
    note = section(md, "### Supplementary Note 1", "### Supplementary Table S1")
    body = section(md, "## Abstract", "## Code and data availability") + note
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
    cited = section(md, "# ", "## References") + md[md.index("## Supplementary material"):]
    seen = cite_order(cited)
    if seen != list(range(1, len(seen) + 1)):
        errs.append(f"citations not numbered by first appearance: {seen}")
    # ---- §2.4.8 extended gate
    refs = section(md, "## References", "## Supplementary material")
    if re.search(r"^\d+\. ", refs, re.M):
        errs.append("references must be bracketed '[n]' entries, not '1.'")
    entries = re.findall(r"^\[(\d+)\] (.+)$", refs, re.M)
    if [int(n) for n, _ in entries] != list(range(1, len(seen) + 1)):
        errs.append(f"{len(entries)} '[n]' references listed for {len(seen)} cited, or out of order")
    for n, ref in entries:
        if not re.match(r".+? \(\d{4}\)\. \S", ref):
            errs.append(f"reference [{n}] not in the 'Authors (Year). Title.' house format")
        if "https://doi.org/" not in ref and DOI_EXEMPT.get(int(n), "\x00") not in ref:
            errs.append(f"reference [{n}] lacks an https://doi.org/ link")
    cda = section(md, "## Code and data availability", "## References")
    if "https://github.com/ojr-projects/" not in cda:
        errs.append("Code and data availability lacks the https://github.com/ojr-projects/<repo> URL")
    for v in AI_VERSIONS:
        if v not in cda:
            errs.append(f"closing AI declaration does not name '{v}'")
        if v in md.replace(cda, ""):
            errs.append(f"'{v}' named outside Code and data availability")
    # whole-paper process-free rule; literal code paths, URLs and reference titles are exempt
    txt = strip_exempt(md.replace(refs, ""))
    for m in re.finditer(PROCESS_TOKENS, txt, re.I):
        errs.append(f"process token '{m.group(0)}': …{txt[max(0, m.start() - 40):m.end() + 20]}…")
    trace = md[md.index("### Supplementary Table S5"):]  # the provenance / traceability table (last block)
    prose = strip_exempt(md.replace(refs, "").replace(trace, ""))
    for m in re.finditer(r"\b\d+(?:\.\d+)?e[-+]?\d+\b", prose):
        errs.append(f"computer e-notation '{m.group(0)}'")
    for ln in prose.splitlines():
        if "_" in ln:
            errs.append(f"raw underscore outside math/code/URLs: {ln.strip()[:80]}…")
    for kind, rx, head in (("main", r"\bTable (\d+)\b", r"^### Table (\d+) \| \S"),
                           ("supplementary", r"\bTable S(\d+)\b", r"^### Supplementary Table S(\d+) \| \S")):
        first: list[int] = []
        for m in re.finditer(rx, md):
            if int(m.group(1)) not in first:
                first.append(int(m.group(1)))
        if first != list(range(1, len(first) + 1)):
            errs.append(f"{kind} tables not cited/placed in monotonic order: {first}")
        heads = [int(k) for k in re.findall(head, md, re.M)]
        if heads != list(range(1, len(heads) + 1)):
            errs.append(f"{kind} table captions not '... N | Title' in order: {heads}")
    if r"\renewcommand{\tabularxcolumn}[1]{m{#1}}" not in PREAMBLE.read_text(encoding="utf-8"):
        errs.append("preamble does not vertically centre table columns (tabularxcolumn m{#1})")
    for m in re.finditer(US_SPELLING, strip_exempt(md.replace(refs, "")), re.I):
        errs.append(f"US spelling '{m.group(0)}' in manuscript prose")
    for name, line, txt in figure_script_strings():
        for m in re.finditer(US_SPELLING, txt, re.I):
            errs.append(f"US spelling '{m.group(0)}' in {name}:{line}")
        if name.startswith(("plot_fig", "plot_edfig")) and ".json" not in txt and \
                re.search(MAIN_FIG_PROCESS, txt):
            errs.append(f"process label in figure text {name}:{line}: {txt[:60]}")
        # prose strings only (those with a space): bare identifiers such as JSON keys are never rendered
        if name.startswith(("plot_fig", "plot_edfig")) and " " in txt and ".json" not in txt:
            for m in re.finditer(FIG_BENCH_WORDS, txt):
                errs.append(f"benchmark word '{m.group(0)}' in figure text {name}:{line}: {txt[:60]}")
    title = re.match(r"# (.+)", md).group(1)
    if re.search(r"mechanis", title, re.I):
        errs.append(f"'mechanism' in the title: {title}")
    scan = [("draft.md", strip_exempt(md.replace(refs, "")))] + \
        [(p.name, p.read_text(encoding="utf-8")) for p in sorted((ROOT / "scripts").glob("plot_*.py"))
         if p.name != "plot_process_governance.py"]  # repository-only diagram: it quotes the audit logs
    for name, t in scan:
        for m in re.finditer(WITHDRAWN, t, re.I):
            errs.append(f"withdrawn phrase '{m.group(0)}' in {name}:{t.count(chr(10), 0, m.start()) + 1}")
    cited_ed = {int(k) for k in re.findall(r"Extended Data Fig\. (\d)", md + " ".join(x for n_, _, x in figure_script_strings() if n_ != "plot_process_governance.py"))}
    if not cited_ed <= set(ED_FIGS):
        errs.append(f"reference to a non-existent Extended Data figure: {sorted(cited_ed - set(ED_FIGS))}")
    for stem in list(MAIN_FIGS.values()) + list(ED_FIGS.values()):
        if not (ROOT / "scripts" / f"plot_{stem}.py").exists():
            errs.append(f"no plotting script scripts/plot_{stem}.py for embedded figure {stem}")
    if any("process_governance" in st or "governance" in st for st in list(MAIN_FIGS.values()) + list(ED_FIGS.values())):
        errs.append("the repository process diagram must never be embedded in the manuscript PDF")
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
        out.append(e + (r"\allowbreak{}" if ch in "/_," else ""))  # §2.4.3: never strand ".json" alone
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
    # §2.4.6 italic statistical symbols (p, r, n, N, Z, R, t, q, K, M, T, P) before a relation and a number
    s = re.sub(r"(?<![\w*\\{$|])([prnNZRtqKMTP])(?=\s*[=<>≤≥]\s*[−+\-\d.\x00])", "\x02\\1\x03", s)
    # §2.4.3 bind short relational / numeric / unit expressions with no-break spaces
    s = re.sub(r"(?<=\S) ([=<>≤≥≈±×]) (?=\S)", "\x01\\1\x01", s)
    s = re.sub(r"(\d%?) (CI\b)", "\\1\x01\\2", s)
    s = re.sub(r"(?<![\w\x01])([<>≤≥≈]) (?=\d)", "\\1\x01", s)  # "(≤ 2 kb)": sign with no left operand
    if cell:  # a long word tied to its relation would overflow a narrow column: let it break before the sign
        s = re.sub(r"([\w−-]{12,})\x01(?=[=<>≤≥]\x01)", r"\1 ", s)
    s = esc_text(s)
    s = s.replace("\x01", "~").replace("\x02", r"\textit{").replace("\x03", "}")
    if cell:  # table cells: allow line breaks after slashes in long slash-joined names
        s = re.sub(r"/(?![\d ])", r"/\\allowbreak{}", s)  # never inside "5/5" fractions
    s = re.sub(r"\b(Figs?\.|Figs|Tables?|Table S\d|§|Methods|Methods §) (?=[\dS])", r"\1~", s)
    s = re.sub(r"(Extended Data|Supplementary) (?=(Fig|Table|Note))", r"\1~", s)
    s = re.sub(r"(\d) (bp|nt|kb|df|nats|SNVs|donors\b|samples\b|clones\b)", r"\1~\2", s)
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
    """Extended Data heading atop ED Fig. 1 (no orphan stub page), then the other ED figures."""
    stems = list(ED_FIGS.values())
    return "\n".join([rf"\fullpagefigurebanner{{Extended Data}}{{{figpath(stems[0]).as_posix()}}}"]
                     + [rf"\fullpagefigure{{{figpath(st).as_posix()}}}" for st in stems[1:]])


def doi_link(url: str) -> str:
    """Clickable navy DOI that can break only at its '/' boundaries, so no 2-4 trailing characters
    ever strand on a new line (§2.4.3)."""
    parts = re.split(r"(?<=/)", url.replace("https://", ""))
    shown = r"\allowbreak{}".join(r"\mbox{\nolinkurl{" + ("https://" if k == 0 else "") + p + "}}"
                                  for k, p in enumerate(parts) if p)
    return r"\href{" + url.replace("%", r"\%").replace("#", r"\#") + "}{" + shown + "}"


def reference(item: str) -> str:
    body = re.sub(r"^\[\d+\] ", "", item)
    m = re.search(r" (https?://\S+)$", body)
    if not m:
        return inline(body)
    return inline(body[: m.start()]) + " " + doi_link(m.group(1))


def fig_mentions(text: str) -> set[int]:
    out: set[int] = set()
    for a, b in re.findall(r"(?<!Data )Figs?\.? (\d)(?:–(\d)(?![a-z]))?", text):
        out |= set(range(int(a), int(b or a) + 1))
    return out


# ---------------------------------------------------------------- block conversion
TEXT_MM = 162.0                                         # 210 mm A4 minus 2 x 24 mm margins
CHAR_MM = {r"\footnotesize": 1.30, r"\scriptsize": 1.13}  # mean Latin Modern glyph advance at 8 / 7 pt


def cell_len(c: str) -> int:
    """Approximate rendered character count (math by its visible glyphs, e.g. 5.058 x 10^-36 = 11)."""
    def math_len(m: re.Match) -> str:
        vis = re.sub(r"\\mathrm|\\mathbb|[{}^_ ]", "", m.group(0)[1:-1])
        return "x" * len(re.sub(r"\\[A-Za-z]+", "x", vis))
    return len(re.sub(r"\$[^$]*\$", math_len, c).replace("`", "").replace("*", ""))


def wrapped_lines(cell: str, col_mm: float, char_mm: float) -> int:
    per_line = max(1, int((col_mm - 2 * 1.23) / char_mm))  # minus 3.5 pt tabcolsep each side
    return -(-cell_len(cell) // per_line)


def bold_word_mm(word: str, char_mm: float) -> float:
    """Approximate width of a bold header word: capitals and relation signs are far wider than the mean glyph."""
    em = char_mm / 0.46
    return 1.05 * em * sum(0.56 if ch.islower() else 0.83 if ch.isupper() else 0.575 if ch.isdigit() else
                           0.89 if ch in "<>=+" else 0.45 for ch in word)


def table(rows: list[str], small: str, cap: str) -> str:
    cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
    head, body = cells[0], cells[2:]
    n = len(head)
    raw = [max(cell_len(r[j]) for r in [head] + body) for j in range(n)]
    w = [min(max(x, 6), 70) ** 0.5 for x in raw]
    w = [n * x / sum(w) for x in w]
    # a long main-text table is set whole as a top-of-page float (the text flows past it) instead of breaking
    # after the paragraph that cites it and stranding a row or two on the next page
    long_main = small == r"\footnotesize" and len(body) > 15
    if long_main:
        # one size down, with every column wide enough for its typical (median) row on one line; the
        # row-label column takes what is left
        small = r"\scriptsize"
        need = [sorted(cell_len(r[j]) for r in body)[len(body) // 2] * CHAR_MM[small] * 1.2 + 3.0 for j in range(n)]
        floor = [max(bold_word_mm(x, CHAR_MM[small]) for x in re.sub(r"[*$`]", "", h).split()) + 2.8 for h in head]
        mm = [max(a, b) for a, b in zip(need, floor)]
        mm[0] += TEXT_MM - sum(mm)
        assert mm[0] >= floor[0], f"long table too wide: {mm}"
        w = [x * n / TEXT_MM for x in mm]
    spec = "".join(rf">{{\hsize={x:.3f}\hsize}}Y" for x in w)
    # §2.4.2: thin grey \busyrowsep between body rows whenever any body row wraps to > 1 line
    body_lines = [max(wrapped_lines(r[j], w[j] * TEXT_MM / n, CHAR_MM[small]) for j in range(n)) for r in body]
    busy = max(body_lines) > 1
    assert "p{" not in spec, "body columns must be vertically centred (X -> m), never p{...}"
    hdr = " & ".join(r"\textbf{" + inline(c, cell=True) + "}" for c in head) + r" \\"
    capr = (rf"\multicolumn{{{n}}}{{@{{}}p{{\linewidth}}@{{}}}}{{\small\raggedright\hyphenpenalty=10000\exhyphenpenalty=10000 "
            rf"{cap}}}\\[3pt]")
    lab = re.match(r"\\textbf\{(.*?) \\textbar", cap).group(1)  # "Table~1" / "Supplementary~Table~S2"
    lab = r"\textbf{" + lab + "}"
    contr = r"\multicolumn{%d}{@{}l@{}}{\small %s (continued)}\\[3pt]" % (n, lab)
    keep_whole = len(body) <= 15 or long_main  # one unbreakable block: short tables move whole to the next page
    if keep_whole:
        lines = [rf"\par\medskip\noindent{{{small}\begin{{tabularx}}{{\linewidth}}{{@{{}}{spec}@{{}}}}", capr,
                 r"\toprule", hdr, r"\midrule"]
    else:
        lines = [rf"\par\medskip{{{small}\begin{{xltabular}}{{\linewidth}}{{@{{}}{spec}@{{}}}}", capr, r"\toprule",
                 hdr, r"\midrule", r"\endfirsthead", contr, r"\toprule", hdr, r"\midrule", r"\endhead",
                 r"\bottomrule", r"\endlastfoot"]
    for k, r in enumerate(body):
        lines.append(" & ".join(inline(c, cell=True) for c in r) + r" \\")
        if busy and k < len(body) - 1:
            lines.append(r"\busyrowsep")
    lines.append(r"\bottomrule\end{tabularx}}\par\medskip" if keep_whole else r"\end{xltabular}}\par\medskip")
    if long_main:
        lines = [r"\begin{table}[!tp]"] + lines + [r"\end{table}"]
    BUSY_LOG.append((lab, max(body_lines), busy))
    return "\n".join(lines)


BUSY_LOG: list[tuple[str, int, bool]] = []


def tie_last(md_text: str) -> str:
    """§2.4.3: tie the last two words of a title / heading / caption unless the last is >= 12 chars."""
    head, sep, last = md_text.rstrip().rpartition(" ")
    if not sep or len(re.sub(r"[*$\\{}]", "", last)) >= 12 or "$" in head.rsplit(" ", 1)[-1] + last:
        return md_text
    return head + "\x01" + last


def caption(txt: str) -> str:
    """'Table 1 | Title' -> bold 'Table 1 | Title.' (trailing period), last two words tied."""
    lab, _, rest = txt.partition("|")
    rest = rest.strip()
    rest = rest if rest.endswith(".") else rest + "."
    return (r"\textbf{" + inline(lab.strip()) + r" \textbar{} " + inline(tie_last(rest)).replace("\x01", "~") + "}")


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
            out.append(rf"\preprinttitleblock{{{inline(tie_last(title))}}}{{{inline(date)}}}")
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
                zone = "results" if txt == "2. Results" else "supp" if txt == "Supplementary material" else \
                    "back" if zone == "results" else zone
                if txt == "Supplementary material":  # Extended Data figures sit between References and here
                    out.append(ed_figures())
                    out.append(r"\clearpage")
            i += 1
            out.append(rf"\{lvl}*{{\texorpdfstring{{{inline(tie_last(txt))}}}{{{plain(txt)}}}}}"
                       + rf"\pdfbookmark[{0 if lvl == 'section' else 1}]{{{plain(txt)}}}{{s{bm}}}")
            continue
        if st.startswith("|"):
            rows = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                rows.append(lines[i])
                i += 1
            assert pending_caption, f"table without a '### Table N | Title' caption near line {i}"
            out.append(table(rows, r"\scriptsize" if zone == "supp" else r"\footnotesize", pending_caption))
            pending_caption = None
            continue
        if re.match(r"\[\d+\] ", st):  # bracketed reference list -> template preprintrefs (§2.4.4)
            items = []
            while i < len(lines) and (re.match(r"\[\d+\] ", lines[i].strip()) or not lines[i].strip()):
                if lines[i].strip():
                    items.append(lines[i].strip())
                i += 1
            out.append(r"\begin{preprintrefs}\raggedright")
            out += [r"\item " + reference(it) for it in items]
            out.append(r"\end{preprintrefs}")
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
            out.append(r"{\begin{enumerate}")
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
        tex = "\n".join(inline(p) for p in para)
        if tex.count(r"\texttt{") >= 3:  # path-dense paragraphs cannot justify without gaping word spaces
            tex = r"{\raggedright " + tex + r"\par}"
        out.append(tex + "\n")
        if zone == "results":  # main figures float right after the paragraph that first cites them
            for n in sorted(fig_mentions(" ".join(para)) - placed):
                # never float a figure ahead of a lower-numbered one
                if n in MAIN_FIGS and n == len(placed) + 1:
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
    assert "lmroman10" in pre and "latinmodern-math.otf" in pre and "amsmath,amssymb" not in pre and r"\usepackage{amssymb}" not in pre
    return pre.replace("__TITLE__", plain(title)).replace("__DATE__", date) + EXTRA_PREAMBLE + "\n\\begin{document}\n"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tex", help="also write the generated LaTeX here")
    ap.add_argument("--out", default=str(OUT_PDF))
    ap.add_argument("--lint-only", action="store_true")
    a = ap.parse_args()
    md = DRAFT.read_text(encoding="utf-8")
    errs = lint(md)
    print(f"lint gate (§2.3 + §2.4): {'PASS' if not errs else 'FAIL'}  (abstract {words(abstract_text(md))} words)")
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
    for lab, mx, busy in BUSY_LOG:
        print(f"  {plain(lab):<26} max body lines {mx}: {'busyrowsep' if busy else 'open booktabs'}")
    if missing:
        sys.exit("missing glyphs — fix font coverage")


if __name__ == "__main__":
    main()
