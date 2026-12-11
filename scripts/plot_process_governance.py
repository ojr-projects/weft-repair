"""Repository process diagram — the research and audit cycle, drawn as three swim lanes.

Repository documentation only: never embedded in or cited by the manuscript (MANUSCRIPT_PROTOCOL §1.4).

  a  WEFT v1 engine and discovery (28–30 Nov) -> weft-hillclimb sandbox triage (3–5 Dec)
  b  Track 03 WEFT-Repair: sandbox -> AUDIT 1 (5 passes) -> VAL_DEV -> VAULT_FINAL -> Phase 3 -> AUDIT 4
  c  Track 11 WEFT-PolBar: F01 intake -> sandbox -> AUDIT 1 (3 passes) -> VAL_DEV -> VAULT_FINAL -> handoff
  All three lanes join at the unified flagship merge (8 Dec 2026).

Procedural context only; not an empirical claim. Deterministic.

What is read from committed files (and asserted):
  * every external-audit steer (ID, [BLOCKING]/[WORDING] tag, audit pass that raised it) is parsed from
      docs/audit/AUDIT_LOG_TRACK03_ARCHIVE.md, docs/audit/AUDIT_LOG_TRACK11_ARCHIVE.md,
      docs/audit/AUDIT_LOG_AUDIT_4_PHASE3.md
  * the O.J.R. partial waivers (T03-S5, S8, S10, S18): AUDIT_LOG_TRACK03_ARCHIVE.md (Pass 2 header)
  * every confirmatory pass/fail dot:
      results/v03_dev_dryrun_confirmatory.json, results/v03_val_dev_confirmatory.json,
      results/v04_vault_final_confirmatory.json, polbar/results/val_dev_audit2_results.json,
      polbar/results/vault_final_audit3_results.json, and the four Phase 3 result JSONs.

What is transcribed by hand (sources named inline, checked 2026-12-08):
  * stage sequence, dates, closed paths and arms of investigation: LAB_NOTEBOOK.md (Entries 000–015),
    polbar/LAB_NOTEBOOK_TRACK11_ARCHIVE.md, polbar/PRE_MERGE_DETAILS.md, docs/PHASE3_DATA_HUNT_AND_TRIAGE.md
  * WEFT v1 audit passes 1–7 and steers 1–19 (untagged): ../WEFT/docs/interim_audit.md (read-only parent repo)
  * 8-hill triage, tiers and 12-item graveyard: ../weft-hillclimb/TRIAGE.md §1, §3
  * F01–F11 ideation fates: ../weft-hillclimb/workspaces/tier2_lab/IDEATION_INTAKE_2026-12-05_FABLE.md:20-30
  * the steer "kind" classes are the figure author's own reading of each steer title (Claude Opus, M2).
"""
from __future__ import annotations

import re

import numpy as np
from matplotlib.patches import Circle, FancyBboxPatch, PathPatch, Polygon, Rectangle
from matplotlib.path import Path as MPath

import figstyle as fs
from figstyle import C, ROOT

INK, MUTED, FAINT = C["ink"], C["muted"], C["faint"]
VERM, BLUE, SKY, GREEN, ORANGE, PINK = "#D55E00", "#0072B2", "#56B4E9", "#009E73", "#E69F00", "#CC79A7"
PURPLE, TEAL, AMBER = "#6A3D9A", "#1B7F86", "#9A5B00"
F_LAB, F_TINY, F_HEAD = 4.3, 3.9, 5.4

# =============================================================================== data
# ---- steers, parsed from the committed audit logs ---------------------------------
STEER_RE = re.compile(r'^[-* ]*\*\*`?\[?((?:T03|T11|A4)-S\d+)\]?`?\s*`?\[?(BLOCKING|WORDING)')


def parse_steers(rel, prefix, section_key):
    out, sec = [], None
    for line in open(ROOT / rel, encoding="utf-8"):
        if line.startswith("## "):
            sec = section_key(line)
        m = STEER_RE.match(line)
        if m and m.group(1).startswith(prefix):
            out.append((m.group(1), m.group(2), sec))
    return out


def key03(h):
    if "Track 03" not in h:
        return None
    for pat, k in [("Pass 1 Addendum", "1+"), ("Pass 1", "1"), ("Pass 2", "2"), ("Pass 3", "3"), ("Pass 4", "4"),
                   ("AUDIT 2", "A2"), ("Pre-Unseal", "PU"), ("AUDIT 3", "A3")]:
        if pat in h:
            return k


def key11(h):
    for pat, k in [("Pass 1", "1"), ("Pass 2", "2"), ("Pass 3", "3"), ("AUDIT 2", "A2"), ("Pre-Unseal", "PU"),
                   ("AUDIT 3", "A3")]:
        if pat in h:
            return k


S03 = parse_steers("docs/audit/AUDIT_LOG_TRACK03_ARCHIVE.md", "T03", key03)
S11 = parse_steers("docs/audit/AUDIT_LOG_TRACK11_ARCHIVE.md", "T11", key11)
SA4 = [(s, t, "A4") for s, t, _ in parse_steers("docs/audit/AUDIT_LOG_AUDIT_4_PHASE3.md", "A4", lambda h: "A4")]
assert len(S03) == 32 and len(S11) == 32 and len(SA4) == 11, (len(S03), len(S11), len(SA4))


def by_pass(lst):
    d = {}
    for sid, tag, k in lst:
        d.setdefault(k, []).append((sid, tag))
    return d


P03, P11, PA4 = by_pass(S03), by_pass(S11), by_pass(SA4)
assert [len(P03[k]) for k in ["1", "1+", "2", "3", "4", "A2", "PU", "A3"]] == [11, 8, 5, 2, 1, 3, 1, 1]
assert [len(P11[k]) for k in ["1", "2", "3", "A2", "PU", "A3"]] == [11, 6, 4, 4, 4, 3]
N_TAGGED = len(S03) + len(S11) + len(SA4)
N_BLOCK = sum(t == "BLOCKING" for _, t, _ in S03 + S11 + SA4)
assert N_BLOCK == 24, N_BLOCK  # 21 pre-unseal + 3 post-promotion

waiver_line = [ln for ln in open(ROOT / "docs/audit/AUDIT_LOG_TRACK03_ARCHIVE.md", encoding="utf-8")
               if ln.startswith("- **Waivers:**")][0]
WAIVED = {"T03-S5", "T03-S8", "T03-S10", "T03-S18"}
assert all(f"S{s.split('-S')[1]} " in waiver_line for s in WAIVED), waiver_line

# ---- steer "kind" (figure author's classification of each steer title) --------------
#  P held-out & pre-registration · S statistical inference · K controls, nulls & mixtures
#  R provenance & reproducibility · B selective / incomplete reporting · W claim wording
VAR = dict(
    P=("held-out data & pre-registration", BLUE), S=("statistical inference", SKY),
    K=("controls, nulls & mixtures", GREEN), R=("provenance & reproducibility", ORANGE),
    B=("selective or incomplete reporting", PINK), W=("claim wording", "#8A8A8A"))
CLS = {}
CLS.update({f"T03-S{i}": c for i, c in enumerate(
    "P R W S K W S W W S W S K K R B W W R P S S P W S S R W W W P W".split(), start=1)})
CLS.update({f"T11-S{i}": c for i, c in enumerate(
    "K S P P S B W W S R R K W P S B R W W B P P W R R W W P B R R W".split(), start=1)})
CLS.update({f"A4-S{i}": c for i, c in enumerate("W S R P W S S B B W R".split(), start=1)})
assert len(CLS) == 75 and all(s in CLS for s, _, _ in S03 + S11 + SA4)
# WEFT v1 steers 1-19 (untagged), ../WEFT/docs/interim_audit.md: pass -> kinds of its steers
V1_PASSES = {1: "S W K K S", 2: "S W W W W", 3: "S S W W W", 4: "B S P", 5: "B", 6: ""}
assert sum(len(v.split()) for v in V1_PASSES.values()) == 19


# ---- confirmatory pass/fail ledgers --------------------------------------------------
def fam(rel, *keys):
    d = fs.load(rel)
    out = []
    for k1, k2 in keys:
        out += list(d[k1][k2].values())
    return out


T03_DRY = fam("results/v03_dev_dryrun_confirmatory.json", ("family1_pcawg_somatic", "family1_pass_at_005"),
              ("family2_1000g_germline", "family2_pass_at_005"))
T03_VAL = fam("results/v03_val_dev_confirmatory.json", ("family1_pcawg_somatic", "family1_pass_at_005"),
              ("family2_1000g_germline", "family2_pass_at_005"))
T03_VLT = fam("results/v04_vault_final_confirmatory.json", ("family1_nonpcawg_wgs", "family1_pass_at_005"),
              ("family2_1000g_chr20", "family2_pass_at_005"))
assert (sum(T03_DRY), sum(T03_VAL), sum(T03_VLT)) == (9, 9, 9) and len(T03_VLT) == 9


def polbar_arms(rel, top, sub_h2, h4):
    d = fs.load(rel)
    p = d[top]
    rows = [("H1a", [a["pass"] for a in p["H1a_class_arms"]["arms"].values()])]
    h1b = p["H1b_purity_arms"]
    rows.append(("H1b", [a["pass"] for a in (h1b.get("claim_arms") or h1b["arms"]).values()]))
    rows.append(("H1c", [a["pass"] for a in p["H1c_single_trinuc_arms"]["arms"].values()]))
    rows.append(("H2", [a["pass"] for a in p[sub_h2]["pairs"].values()]))
    if "pass" in p.get("H3_polarity_correlation", {}):
        rows.append(("H3", [p["H3_polarity_correlation"]["pass"]]))
    rows.append(("H4", [c["pass"] for c in d[h4]["cells"].values()]))
    return rows


PB_VAL = polbar_arms("polbar/results/val_dev_audit2_results.json", "pcawg", "H2_unseen_donor_gamma_te",
                     "H4_1000g_sbs5_transfer")
PB_VLT = polbar_arms("polbar/results/vault_final_audit3_results.json", "nonpcawg", "H2_unseen_sample_gamma_te",
                     "H4_1000g_chr20_sbs5_transfer")
assert [sum(v) for _, v in PB_VAL] == [7, 3, 5, 4, 0, 5] and [len(v) for _, v in PB_VAL] == [7, 4, 5, 4, 1, 5]
assert [sum(v) for _, v in PB_VLT] == [6, 3, 5, 4, 5] and [len(v) for _, v in PB_VLT] == [7, 3, 5, 4, 5]


def p3fam(rel):
    d = fs.load(rel)
    out = []

    def walk(o):
        if isinstance(o, dict):
            for k, v in o.items():
                if k == "family_pass_at_005" and isinstance(v, dict):
                    out.extend(bool(x) for x in v.values())
                elif isinstance(v, dict):
                    walk(v)
    walk(d)
    return out


P3A = p3fam("results/p3a_germline_dnm_hgdp_confirmatory.json")
P3B1 = p3fam("results/p3b_pog570_somatic_confirmatory.json")
P3B2 = p3fam("results/p3b_pog570_somatic_confirmatory_v2_strandfix.json")
P3C = p3fam("results/p3c_normal_tissue_confirmatory.json")
P3E = p3fam("results/p3e_causal_yeast_aid_confirmatory.json")
assert [sum(x) for x in (P3A, P3B1, P3B2, P3C, P3E)] == [8, 4, 5, 9, 5]
assert [len(x) for x in (P3A, P3B1, P3B2, P3C, P3E)] == [12, 5, 5, 16, 10]
P3_FIRST = sum(map(sum, (P3A, P3B1, P3C, P3E)))
P3_FIXED = sum(map(sum, (P3A, P3B2, P3C, P3E)))
P3_N = sum(map(len, (P3A, P3B2, P3C, P3E)))
assert (P3_FIRST, P3_FIXED, P3_N) == (26, 27, 43)


# =============================================================================== legend
LEG = [
    ("", "How the work was actually done, with every audit request and every dropped idea; read each row left to right, and all three rows join at "
         "the merge on the right. Search and model-building were AI-assisted (Gemini Neon), every audit was by a separate read-only model (Claude Fable), "
         "and repository names (DEV, VAL_DEV, VAULT_FINAL) are kept here so the logs can be traced."),
    ("a)", f"The WEFT v1 engine and discovery scan, then sandbox triage of new ideas. Circles are audit passes; the small squares under each are "
         f"the auditor's numbered requests ('steers': 19 untagged in this row, {N_TAGGED} tagged in rows b–c). Square colour = the kind of problem "
         f"raised (our own grouping); filled = BLOCKING, the next step could not go ahead until it was fixed ({N_BLOCK} in all); outline = "
         "WORDING, a change to how a result may be described; black dot = partly waived by O.J.R. Lines above each row are separate arms of "
         "investigation (dashed = exploratory only); red × = failed on data; orange × = claim withdrawn or narrowed after an audit; grey ring = "
         "dropped or never run; labels hanging under each row list further claims closed at that point."),
    ("b)", f"Track 03, the biophysical repair arm. Rows b and c share one column grid: free exploration on the development set (DEV); an external, "
         "read-only audit (AUDIT 1) that must say GO before the validation holdout (VAL_DEV) may be opened; one locked look at VAL_DEV; one locked "
         "look at the final test set (VAULT_FINAL), after which it counts as spent; then new pre-registered data. Dots by each one-shot run are its "
         f"pre-registered tests (filled = passed, open red = failed); Phase 3 boxes show all {P3_N} Phase 3 tests, with P3-B before (top) and after "
         f"(bottom) the post-unblinding strand fix ({P3_FIRST}/{P3_N} → {P3_FIXED}/{P3_N})."),
    ("c)", "Track 11, the pan-signature arm, ending in the merge packet. Lanes under rows b and c show each data tier sealed (hatched), looked at "
         "once (white dot) and spent (black). Rows b and c use the same PCAWG, external-tumour (nonPCAWG) and 1000 Genomes data, so their "
         "agreement is not independent replication."),
]

PH = 210.0
cv = fs.Canvas(panel_h_mm=PH, legend=LEG,
               title="Repository Process Diagram | Research, audit and split timeline.")
A = cv.blank(0, 0, 180, PH)

from matplotlib.font_manager import FontProperties  # noqa: E402
from matplotlib.textpath import TextPath  # noqa: E402


def tw(s, size, bold=False):
    fp = FontProperties(family=fs.FONT, size=size, weight="bold" if bold else "normal")
    bb = TextPath((0, 0), s, prop=fp).get_extents()
    return (bb.x1 - bb.x0) / 72 * 25.4


# =============================================================================== primitives
F_NODE = 4.3


def node_w(lines, fsz=F_NODE):
    return max(tw(s, fsz, bold=(i == 0)) for i, s in enumerate(lines)) + 1.5


def node(x, y, lines, kind="step", w=None, h=5.2, fsz=F_NODE):
    w = w or max(node_w(lines, fsz), 4.6)
    sty = dict(step=("white", INK, INK), sandbox=("#FFF3D9", "#C98A00", INK), vault=("#2A2A2A", "#2A2A2A", "white"),
               p3=("#E7F0FA", BLUE, INK), merge=("#EAF5EE", GREEN, INK))[kind]
    A.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=0.7",
                               fc=sty[0], ec=sty[1], lw=0.55, zorder=6))
    n = len(lines)
    for i, s in enumerate(lines):
        A.text(x, y + (i - (n - 1) / 2) * 1.75, s, ha="center", va="center", fontsize=fsz, color=sty[2],
               fontweight="bold" if i == 0 else "normal", zorder=7)
    return w


def diamond(x, y, r, fc, ec, label=None, lc=INK):
    A.add_patch(Polygon([(x - r, y), (x, y - r), (x + r, y), (x, y + r)], closed=True, fc=fc, ec=ec, lw=0.7, zorder=6))
    if label:
        A.text(x, y, label, ha="center", va="center", fontsize=F_TINY, color=lc, zorder=7, fontweight="bold")


def audit(x, y, label, verdict, r=1.85):
    fc, ec, tc = dict(nogo=(VERM, VERM, "white"), go=(INK, INK, "white"), cond=(INK, VERM, "white"),
                      none=("white", MUTED, INK))[verdict]
    A.add_patch(Circle((x, y), r, fc=fc, ec=ec, lw=1.2 if verdict == "cond" else 0.6, zorder=8))
    if label:
        A.text(x, y + 0.05, label, ha="center", va="center", fontsize=F_TINY + 0.2, color=tc, fontweight="bold", zorder=9)


def lock(x, y, c=ORANGE):
    A.add_patch(FancyBboxPatch((x - 0.85, y - 0.2), 1.7, 1.3, boxstyle="round,pad=0,rounding_size=0.25", fc=c, ec="none",
                               zorder=9))
    A.plot([x - 0.5, x - 0.5, x + 0.5, x + 0.5], [y - 0.2, y - 0.95, y - 0.95, y - 0.2], color=c, lw=0.6, zorder=9)


def waffle(xc, ytop, steers, ncol_max=4, s=1.3, g=0.3):
    n = len(steers)
    if n == 0:
        A.text(xc, ytop - 0.1, "none", ha="center", va="top", fontsize=F_TINY - 0.5, color=MUTED)
        return
    ncol = min(n, ncol_max)
    x0 = xc - (ncol * (s + g) - g) / 2
    for i, (cls, tag, waived) in enumerate(steers):
        cx, cy = x0 + (i % ncol) * (s + g), ytop + (i // ncol) * (s + g)
        col = VAR[cls][1]
        if tag == "BLOCKING":
            A.add_patch(Rectangle((cx, cy), s, s, fc=col, ec=col, lw=0.3, zorder=7))
        elif tag == "WORDING":
            A.add_patch(Rectangle((cx + 0.15, cy + 0.15), s - 0.3, s - 0.3, fc="white", ec=col, lw=0.7, zorder=7))
        else:
            A.add_patch(Rectangle((cx, cy), s, s, fc=col, ec=col, lw=0.3, alpha=0.45, zorder=7))
        if waived:
            A.add_patch(Circle((cx + s / 2, cy + s / 2), 0.3, fc=INK, ec="none", zorder=8))


def steer_list(passmap, key):
    return [(CLS[sid], tag, sid in WAIVED) for sid, tag in passmap.get(key, [])]


def dot(cx, cy, v, d, color=INK):
    A.add_patch(Circle((cx, cy), d / 2, fc=color if v else "white", ec=color if v else VERM, lw=0.45, zorder=8))


def dot_row(xc, y, groups, d=0.72, g=0.17, gg=0.55, color=INK):
    """One centred row of pass/fail dots, small gaps between hypothesis groups."""
    n = sum(len(v) for v in groups)
    width = n * (d + g) - g + (len(groups) - 1) * gg
    x = xc - width / 2
    for gi, vals in enumerate(groups):
        for v in vals:
            dot(x + d / 2, y, v, d, color)
            x += d + g
        x += gg
    return xc - width / 2, xc + width / 2


def strand(x0, y0, yl, x1, color, ls="-", lw=0.9, z=4):
    dx = min(3.0, max(1.2, abs(yl - y0) * 0.45))
    verts = [(x0, y0), (x0 + dx * 0.55, y0), (x0 + dx * 0.45, yl), (x0 + dx, yl), (x1, yl)]
    codes = [MPath.MOVETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4, MPath.LINETO]
    A.add_patch(PathPatch(MPath(verts, codes), fc="none", ec=color, lw=lw, ls=ls, zorder=z, capstyle="round"))


def join(x0, yl, x1, y1, color, ls="-", lw=0.9, z=4):
    dx = min(3.0, max(1.2, abs(yl - y1) * 0.45))
    verts = [(x0, yl), (x1 - dx, yl), (x1 - dx * 0.45, yl), (x1 - dx * 0.55, y1), (x1, y1)]
    codes = [MPath.MOVETO, MPath.LINETO, MPath.CURVE4, MPath.CURVE4, MPath.CURVE4]
    A.add_patch(PathPatch(MPath(verts, codes), fc="none", ec=color, lw=lw, ls=ls, zorder=z))


def xmark(x, y, kind, s=0.7):
    if kind == "ring":
        A.add_patch(Circle((x, y), s * 0.95, fc="white", ec=C["ctrl_dark"], lw=0.7, zorder=9))
        return
    col = VERM if kind == "fail" else ORANGE
    A.add_patch(Circle((x, y), s * 1.2, fc="white", ec="none", zorder=8))
    A.plot([x - s, x + s], [y - s, y + s], color=col, lw=1.0, zorder=9, solid_capstyle="round")
    A.plot([x - s, x + s], [y + s, y - s], color=col, lw=1.0, zorder=9, solid_capstyle="round")


def stext(x, y, s, color=INK, ha="left", va="bottom", fsz=F_LAB, **kw):
    return A.text(x, y, s, ha=ha, va=va, fontsize=fsz, color=color, zorder=10, **kw)


def above(x, yl, s, color, fsz=F_TINY, **kw):   # text sitting on top of a horizontal line at yl
    return stext(x, yl - 0.45, s, color=color, va="bottom", fsz=fsz, **kw)


def below(x, yl, s, color, fsz=F_TINY, **kw):   # text hanging under a horizontal line at yl
    return stext(x, yl + 0.55, s, color=color, va="top", fsz=fsz, **kw)


CL_FS = 3.75


def comb(items, y_rail, x_min, x_max, pitch=1.95, depth=15.5):
    """Closed-claim comb: marker on the rail at the true x, rotated label hanging below at a de-collided x."""
    items = sorted(items, key=lambda t: t[0])
    pos = [it[0] for it in items]
    for _ in range(500):
        moved = False
        for i in range(1, len(pos)):
            if pos[i] - pos[i - 1] < pitch - 1e-6:
                mid = (pos[i] + pos[i - 1]) / 2
                pos[i - 1], pos[i] = mid - pitch / 2, mid + pitch / 2
                moved = True
        pos = [min(max(p, x_min), x_max) for p in pos]
        if not moved:
            break
    ly = y_rail + 1.9
    for (x, kind, lab), px in zip(items, pos):
        assert tw(lab, CL_FS) < depth - 2.0, (lab, tw(lab, CL_FS))
        xmark(x, y_rail, kind, s=0.55)
        A.plot([x, px], [y_rail + 0.75, ly - 0.25], color=FAINT, lw=0.35, zorder=3)
        A.text(px, ly, lab, rotation=90, ha="center", va="top", fontsize=CL_FS,
               color=VERM if kind == "fail" else (C["ctrl_dark"] if kind == "ring" else AMBER), zorder=10)


def connector(x, y, n, r=1.45):
    A.add_patch(Circle((x, y), r, fc=INK, ec="none", zorder=9))
    A.text(x, y + 0.05, n, ha="center", va="center", fontsize=F_TINY + 0.4 * r / 1.45, color="white", fontweight="bold",
           zorder=10)


def date(x, y, s):
    A.text(x, y, s, ha="center", va="bottom", fontsize=F_TINY - 0.2, color=MUTED, zorder=10, style="italic")


def seal_lanes(y0, events, x_start, x_end, p3_from=None):
    lh, g = 1.7, 0.42
    for i, name in enumerate(["DEV", "VAL_DEV", "VAULT_FINAL"]):
        y = y0 + i * (lh + g)
        if name == "DEV":
            A.add_patch(Rectangle((x_start, y), x_end - x_start, lh, fc="#E2E2E2", ec="none", zorder=2))
            A.text(x_start + 0.8, y + lh / 2, "DEV · open throughout", va="center", fontsize=F_TINY - 0.3, color=INK, zorder=3)
            continue
        xs = events[name]
        A.add_patch(Rectangle((x_start, y), xs - x_start, lh, fc="white", ec=C["ctrl"], lw=0.3, hatch="//////", zorder=2))
        A.add_patch(Rectangle((xs, y), x_end - xs, lh, fc="#1E1E1E", ec="none", zorder=2))
        A.text(x_start + 0.8, y + lh / 2, f"{name} · sealed", va="center", fontsize=F_TINY - 0.3, color=INK, zorder=3,
               bbox=dict(fc="white", ec="none", pad=0.05))
        A.text(xs + 1.8, y + lh / 2, "looked at once, then spent", va="center", fontsize=F_TINY - 0.3, color="white", zorder=3)
        A.add_patch(Circle((xs, y + lh / 2), 0.95, fc="white", ec=INK, lw=0.6, zorder=4))
    if p3_from is not None:
        y = y0 + 3 * (lh + g)
        A.add_patch(Rectangle((p3_from, y), x_end - p3_from, lh, fc=BLUE, ec="none", zorder=2))
        A.text(p3_from + 0.8, y + lh / 2, "Phase 3 · new pre-registered datasets", va="center", fontsize=F_TINY - 0.3,
               color="white", zorder=3)


# =============================================================================== grid
XS, XE = 3.0, 162.5
COLS = [(XS, 39.5, "SANDBOX", "open climbing on DEV"),
        (39.5, 83.5, "AUDIT 1", "read-only review; GO needed to open VAL_DEV"),
        (83.5, 101.5, "VAL_DEV", "one locked look"),
        (101.5, 124.0, "VAULT_FINAL", "one look, then spent"),
        (124.0, XE, "PHASE 3  /  HANDOFF", "new data (b) · merge packet (c)")]
YB0, YC1 = 54.5, 199.0
for i, (x0, x1, h, sub) in enumerate(COLS):
    A.add_patch(Rectangle((x0, YB0), x1 - x0, YC1 - YB0, fc="#F4F4F4" if i % 2 == 0 else "white", ec="none", zorder=0))
    A.text((x0 + x1) / 2, YB0 + 1.0, h, ha="center", va="top", fontsize=F_HEAD, fontweight="bold", color=INK, zorder=1)
    A.text((x0 + x1) / 2, YB0 + 3.4, sub, ha="center", va="top", fontsize=F_TINY, color=MUTED, zorder=1)

SX0, SX1 = 165.0, 179.0
A.add_patch(FancyBboxPatch((SX0, 3.0), SX1 - SX0, YC1 - 3.0, boxstyle="round,pad=0,rounding_size=1.2",
                           fc="#EAF5EE", ec=GREEN, lw=0.7, zorder=1))
SM = (3.0 + YC1) / 2
A.text(SX0 + 3.6, SM, "Unified flagship merge · 8 Dec 2026", rotation=90, ha="center", va="center",
       fontsize=F_HEAD + 0.8, fontweight="bold", color=INK, zorder=2)
A.text(SX0 + 7.0, SM, "byte-identical imports; archive parity checks 57/57 · 105/105 · 179/179 · 85/85",
       rotation=90, ha="center", va="center", fontsize=F_TINY + 0.3, color=INK, zorder=2)
A.text(SX0 + 10.4, SM, "→ Mode C manuscript: M1 outline → M2 figures (this figure)",
       rotation=90, ha="center", va="center", fontsize=F_TINY + 0.3, color=GREEN, zorder=2, fontweight="bold")


def into_spine(x, y, color=INK, lw=0.9):
    fs.arrow(A, x, y, SX0 - 0.2, y, color=color, lw=lw, ms=4.5)


# =============================================================================== row a
cv.label("a", 0, 0)
stext(4.5, 0.4, "WEFT v1 engine and discovery (28–30 Nov) → weft-hillclimb sandbox triage (3–5 Dec)", va="top",
      fsz=fs.AX_LABEL_PT, fontweight="bold")
TA = 25.0
seq = [("n", ["theory", "Day 0"], "sandbox"), ("n", ["pilot", "P1–P7"], "sandbox"), ("n", ["engine", "100 nulls"], "step"),
       ("n", ["split", "50/50"], "step"), ("n", ["P5", "244/275"], "step"), ("a", "1"), ("n", ["fix", "strat. dd"], "step"),
       ("n", ["A1", "252/275"], "step"), ("n", ["A2", "stems"], "step"), ("a", "2"), ("a", "3"), ("a", "4"), ("a", "5"),
       ("a", "6"), ("n", ["v1.0.0", "release"], "merge"), ("a", "7")]
xcur, GAP, XA = 5.4, 0.85, {}
for it in seq:
    w = 3.4 if it[0] == "a" else max(node_w(it[1]), 4.4)
    xc = xcur + w / 2
    XA[it[1][0] if it[0] == "n" else "a" + it[1]] = xc
    xcur += w + GAP
assert xcur < 102.5, xcur
A.plot([5.5, xcur - GAP], [TA, TA], color=INK, lw=1.4, zorder=5, solid_capstyle="round")
for it in seq:
    if it[0] == "n":
        node(XA[it[1][0]], TA, it[1], kind=it[2])
    else:
        audit(XA["a" + it[1]], TA, it[1], "none", r=1.7)
date(XA["theory"], TA - 4.3, "28 Nov")
stext(XA["v1.0.0"], TA + 3.0, "29 Nov", ha="center", va="top", fsz=F_TINY - 0.2, color=MUTED, style="italic")
stext(XA["a7"], TA + 2.2, "30 Nov", va="top", ha="center", fsz=F_TINY - 0.2, color=MUTED, style="italic")
lock(XA["split"], TA - 4.0)
YWA = TA + 3.0
for p in range(1, 7):
    waffle(XA[f"a{p}"], YWA, [(c, None, False) for c in V1_PASSES[p].split()], ncol_max=3 if p == 1 else 2)
stext((XA["a2"] + XA["a6"]) / 2, YWA + 5.4, "19 steers in passes 1–5; pass 6 clean; pass 7 mop-up, no new fault",
      ha="center", va="top", fsz=F_TINY, color=MUTED)
# v1 closures: horizontal list under pass 1 and pass 2
for i, s in enumerate(["pooled factorial contrast", "'15 cohorts beyond ±2 bp' gate", "replication as confound control"]):
    xmark(XA["a1"] - 6.0, YWA + 5.6 + i * 2.0, "audit", s=0.5)
    stext(XA["a1"] - 5.0, YWA + 5.6 + i * 2.0, s, color=AMBER, va="center", fsz=CL_FS)
xmark(XA["a2"] - 1.2, YWA + 9.6, "audit", s=0.5)
stext(XA["a2"] - 0.2, YWA + 9.6, "APOBEC (−4,−3,+2) '3-body' hit = 2-bp stem", color=AMBER, va="center", fsz=CL_FS)
# v1 arms
L = {"res": 9.8, "s17": 13.2, "pole": 16.6, "s2": 20.0}
strand(XA["engine"], TA - 2.6, L["res"], XA["a3"], C["ctrl"], ls=(0, (2.2, 1.2)))
above(XA["engine"] + 3.6, L["res"], "residual-audit & splicing arms (audits of published models)", C["ctrl_dark"])
xmark(XA["a3"], L["res"], "audit")
above(XA["a3"] + 1.3, L["res"] + 0.9, "excised from this paper", AMBER)
strand(XA["P5"], TA - 2.6, L["s17"], XA["a2"], C["ctrl"], ls=(0, (2.2, 1.2)))
above(XA["P5"] + 3.4, L["s17"], "SBS17 10.3-bp periodicity", C["ctrl_dark"])
xmark(XA["a2"], L["s17"], "audit")
above(XA["a2"] + 1.3, L["s17"] + 0.9, "'nucleosome phasing' → hypothesis; to weft-phase", AMBER)
strand(XA["A1"], TA - 2.6, L["pole"], 100.0, MUTED, ls=(0, (0.8, 1.0)), lw=0.8)
above(XA["A1"] + 3.4, L["pole"], "POLE SBS10a scan (PolBar link stated only at merge)", MUTED)
strand(XA["A2"], TA - 2.6, L["s2"], 113.0, VERM, lw=1.1)
above(XA["A2"] + 3.4, L["s2"], "SBS2 vs SBS13 (+2,+3) pair → salvaged as Track 03", VERM, fsz=F_TINY + 0.2,
      fontweight="bold")
# v1 -> merge (top rail)
XR = 102.8
A.plot([XA["a7"] + 1.6, XR, XR], [TA, TA, 4.8], color=GREEN, lw=0.7, ls=(0, (2, 1)), zorder=3)
A.plot([XR, 163.0], [4.8, 4.8], color=GREEN, lw=0.7, ls=(0, (2, 1)), zorder=3)
fs.arrow(A, 163.0, 4.8, SX0 - 0.2, 4.8, color=GREEN, lw=0.7, ms=4)
above(XR + 1.5, 4.8, "v1 engine + discovery imported as the Stage-0 prologue", GREEN)

# ---- hillclimb sandbox (right of row a)
HB0 = 103.6
A.add_patch(FancyBboxPatch((HB0, 7.2), XE - HB0, 44.8, boxstyle="round,pad=0,rounding_size=1.0", fc="#FFF9EC",
                           ec="#C98A00", lw=0.5, ls=(0, (3, 1.5)), zorder=1))
stext(HB0 + 1.4, 8.2, "weft-hillclimb SANDBOX", color="#8A5E00", va="top", fsz=F_HEAD, fontweight="bold")
stext(HB0 + 2.4 + tw("weft-hillclimb SANDBOX", F_HEAD, True), 8.6, "free climbing, then self-submit to audit",
      color=MUTED, va="top", fsz=F_TINY)
node(HB0 + 4.4, 25.0, ["cross-feed", "5 findings"], h=5.0)
stext(HB0 + 4.4, 28.2, "weft-phase +", color=MUTED, va="top", fsz=F_TINY - 0.3, ha="center")
stext(HB0 + 4.4, 29.9, "weft-audit", color=MUTED, va="top", fsz=F_TINY - 0.3, ha="center")
TX = HB0 + 10.2
fs.arrow(A, HB0 + 8.6, 23.0, TX - 0.4, 20.4, ms=3.5, lw=0.5)
TIER = {1: BLUE, 2: SKY, 3: "#BDBDBD"}
stext(TX, 12.4, "8-hill triage · 3 Dec", va="top", fsz=F_LAB + 0.2, fontweight="bold")
for i, (h, t) in enumerate([("01", 1), ("02", 1), ("03", 1), ("04", 2), ("05", 2), ("06", 2), ("07", 2), ("08", 3)]):
    x, y = TX + (i % 4) * 3.6, 15.6 + (i // 4) * 3.6
    A.add_patch(Rectangle((x, y), 3.1, 3.1, fc=TIER[t], ec=VERM if h == "03" else "none", lw=1.2, zorder=6))
    A.text(x + 1.55, y + 1.6, h, ha="center", va="center", fontsize=F_TINY, color="white" if t < 3 else INK,
           fontweight="bold", zorder=7)
connector(TX + 15.6, 17.15, "1", r=1.3)
for i, (lab, c) in enumerate([("tier 1: climb now", BLUE), ("tier 2: 48-h toy gate", SKY), ("tier 3: defer", "#BDBDBD")]):
    y = 24.0 + i * 1.9
    A.add_patch(Rectangle((TX, y - 0.6), 1.2, 1.2, fc=c, ec="none", zorder=6))
    stext(TX + 1.7, y, lab, va="center", fsz=F_TINY - 0.2)
stext(TX, 30.6, "graveyard:", va="top", fsz=F_LAB, color=INK, fontweight="bold")
stext(TX + tw("graveyard:", F_LAB, True) + 0.9, 30.6, "12 sub-ideas killed", va="top", fsz=F_LAB, color=INK)
for i in range(12):
    xmark(TX + 0.6 + i * 1.6, 34.4, "fail", s=0.5)
stext(TX, 36.2, "e.g. short-read gnomAD non-B", va="top", fsz=F_TINY - 0.3, color=MUTED)
stext(TX, 37.9, "indels (Illumina stall artefacts);", va="top", fsz=F_TINY - 0.3, color=MUTED)
stext(TX, 39.6, "dual-code CpG-ZAP (published)", va="top", fsz=F_TINY - 0.3, color=MUTED)
FX = TX + 22.4
stext(FX, 12.4, "Fable ideation intake · 5 Dec", va="top", fsz=F_LAB + 0.2, fontweight="bold")
FATE = {"gate": INK, "park": ORANGE, "route": SKY, "drop": VERM, "out": "#BDBDBD"}
for i, f in enumerate(["gate", "park", "park", "route", "route", "park", "park", "out", "drop", "drop", "drop"]):
    x, y = FX + (i % 6) * 3.6, 15.6 + (i // 6) * 3.6
    A.add_patch(Rectangle((x, y), 3.1, 3.1, fc=FATE[f], ec=VERM if i == 0 else "none", lw=1.2, zorder=6))
    A.text(x + 1.55, y + 1.6, "F01" if i == 0 else f"{i + 1:02d}", ha="center", va="center",
           fontsize=F_TINY - (0.7 if i == 0 else 0.3), color="white" if f != "out" else INK, fontweight="bold", zorder=7)
connector(FX + 23.0, 20.75, "2", r=1.3)
for i, (k, lab) in enumerate([("gate", "run 48-h gate"), ("park", "parked"), ("route", "routed elsewhere"),
                              ("drop", "dropped"), ("out", "out of scope")]):
    x, y = FX + (i % 2) * 11.8, 24.0 + (i // 2) * 1.9
    A.add_patch(Rectangle((x, y - 0.6), 1.2, 1.2, fc=FATE[k], ec="none", zorder=6))
    stext(x + 1.7, y, lab, va="center", fsz=F_TINY - 0.2)
stext(FX, 30.6, "F01 'polymerase barcode'", va="top", fsz=F_LAB, color=INK, fontweight="bold")
stext(FX, 32.5, "extends Track 03's RC-odd algebra;", va="top", fsz=F_TINY - 0.3, color=MUTED)
stext(FX, 34.2, "P(headline survives) scored 12%", va="top", fsz=F_TINY - 0.3, color=MUTED)
fs.arrow(A, TX + 9.0, 15.5, FX - 0.2, 16.6, color=VERM, lw=0.5, ms=3, cs="arc3,rad=-0.18")
stext(HB0 + 1.4, 42.6, "Tracks 01–08 climbed in parallel workspaces; only 03 and the later 11 (from F01) feed this paper",
      va="top", fsz=F_TINY - 0.2, color=MUTED)
stext(HB0 + 1.4, 44.3, "(05 became a separate paper; the others continue elsewhere or are parked).", va="top",
      fsz=F_TINY - 0.2, color=MUTED)
connector(HB0 + 2.6, 48.6, "1", r=1.1)
stext(HB0 + 4.2, 48.6, "continues in row b", va="center", fsz=F_LAB, fontweight="bold")
connector(HB0 + 22.6, 48.6, "2", r=1.1)
stext(HB0 + 24.2, 48.6, "continues in row c", va="center", fsz=F_LAB, fontweight="bold")

# =============================================================================== row b
cv.label("b", 0, 49.0)
stext(4.5, 49.4, "Track 03  WEFT-Repair  (4–8 Dec)", va="top", fsz=fs.AX_LABEL_PT, fontweight="bold")
TB = 93.0
connector(4.3, TB, "1")
A.plot([5.8, 124.8], [TB, TB], color=INK, lw=1.4, zorder=5, solid_capstyle="round")
node(10.0, TB, ["v0.1", "V4 engine"], kind="sandbox")
date(10.0, TB - 4.3, "4 Dec")
diamond(17.2, TB, 2.6, "white", INK, "A-0")
stext(17.2, TB + 2.9, "kill gate", ha="center", va="top", fsz=F_TINY, color=MUTED)
stext(17.2, TB + 4.5, "passed", ha="center", va="top", fsz=F_TINY, color=GREEN, fontweight="bold")
node(24.4, TB, ["v0.2", "KO · RFD"], kind="sandbox")
node(32.2, TB, ["v0.2b", "freeze"], kind="sandbox")
lock(37.0, TB + 3.6)
node(53.4, TB, ["fix", "S1–19"], w=5.0)
node(72.6, TB, ["DEV", "dry run"])
YWB = TB + 3.0
for x, lab, v, k in [(42.5, "1", "nogo", "1"), (48.3, "1+", "nogo", "1+"), (58.6, "2", "nogo", "2"),
                     (66.0, "3", "nogo", "3"), (79.2, "4", "go", "4")]:
    audit(x, TB, lab, v)
    waffle(x, YWB, steer_list(P03, k), ncol_max=4)
fam_split = lambda v: [v[:5], v[5:]]  # noqa: E731  (family 1: H1a,H1b,H2a,H2b,H3 · family 2: H4a,H4b,H5a,H5b)
dot_row(72.6, TB - 3.9, fam_split(T03_DRY))
node(88.6, TB, ["VAL_DEV", "9/9"], kind="vault")
lock(83.6, TB + 3.6)
dot_row(88.6, TB - 3.9, fam_split(T03_VAL))
audit(96.6, TB, "A2", "go")
waffle(96.6, YWB, steer_list(P03, "A2"), ncol_max=3)
node(105.0, TB, ["v04", "lock"])
audit(110.4, TB, "PU", "go")
waffle(110.4, YWB, steer_list(P03, "PU"), ncol_max=2)
node(116.2, TB, ["VAULT", "9/9"], kind="vault")
dot_row(116.2, TB - 3.9, fam_split(T03_VLT))
stext(116.2, TB + 3.1, "27/27", ha="center", va="top", fsz=F_TINY, color=INK, fontweight="bold")
stext(116.2, TB + 4.8, "all tiers", ha="center", va="top", fsz=F_TINY - 0.4, color=MUTED)
audit(121.8, TB, "A3", "go")
waffle(121.8, YWB, steer_list(P03, "A3"), ncol_max=2)
node(127.4, TB, ["P3", "triage"], kind="p3")
stext(127.4, TB + 3.0, "6 Dec", ha="center", va="top", fsz=F_TINY - 0.4, color=MUTED, style="italic")
stext(127.4, TB + 4.6, "promoted", ha="center", va="top", fsz=F_TINY - 0.4, color=MUTED)
P3BOX = [("P3-A", "germline DNM + HGDP", P3A, None, 64.6), ("P3-B", "POG570 + OK-seq", P3B1, P3B2, 70.7),
         ("P3-E", "yeast Ung1 + AID", P3E, None, 76.8), ("P3-C", "normal tissue", P3C, None, 82.9),
         ("P3-D", "lesion intermediates", None, None, 89.0), ("P3-F", "tier-3 sets", None, None, 95.1)]
BX0, BW, BH = 131.4, 23.0, 5.0
BXE = BX0 + BW
for name, sub, v1, v2, yc in P3BOX:
    ghost = v1 is None
    A.add_patch(FancyBboxPatch((BX0, yc - BH / 2), BW, BH, boxstyle="round,pad=0,rounding_size=0.6",
                               fc="white" if ghost else "#E7F0FA", ec=FAINT if ghost else BLUE, lw=0.5,
                               ls=(0, (2, 1)) if ghost else "-", zorder=6))
    if ghost:
        title = name
    elif v2 is None:
        title = f"{name}  {sum(v1)}/{len(v1)}"
    else:
        title = f"{name}  {sum(v1)}→{sum(v2)}/{len(v2)}"
    A.text(BX0 + 0.8, yc - 0.9, title, ha="left", va="center", fontsize=F_LAB, fontweight="bold",
           color=MUTED if ghost else INK, zorder=7)
    A.text(BX0 + 0.8, yc + 1.15, sub, ha="left", va="center", fontsize=F_TINY - 0.5, color=MUTED, zorder=7)
    if ghost:
        A.text(BXE - 2.4, yc, "not run", ha="right", va="center", fontsize=F_TINY, color=MUTED, zorder=7)
        xmark(BXE - 1.3, yc, "ring", s=0.5)
        join(130.2, TB, BX0, yc, FAINT, lw=0.5, ls=(0, (2, 1)))
        continue
    d, g = 0.86, 0.2
    if v2 is None:
        per = 8 if len(v1) > 10 else (6 if len(v1) > 6 else 5)
        nrow = int(np.ceil(len(v1) / per))
        x0 = BXE - 0.7 - per * (d + g) + g
        for i, v in enumerate(v1):
            dot(x0 + (i % per) * (d + g) + d / 2, yc + (i // per - (nrow - 1) / 2) * (d + g + 0.12), v, d, BLUE)
    else:
        x0 = BXE - 0.7 - 5 * (d + g) + g
        for r, vals in enumerate((v1, v2)):
            for i, v in enumerate(vals):
                dot(x0 + i * (d + g) + d / 2, yc + (r - 0.5) * (d + g + 0.12), v, d, BLUE)
    join(130.2, TB, BX0, yc, BLUE, lw=0.5)
    join(BXE, yc, 156.7, TB, BLUE, lw=0.5)
stext(BX0 + BW / 2, 61.0, f"Phase 3 · {P3_FIRST}/{P3_N} as first run, {P3_FIXED}/{P3_N} after fix", ha="center",
      va="bottom", fsz=F_TINY, fontweight="bold", color=BLUE)
audit(158.5, TB, "A4", "cond")
waffle(158.5, YWB, [(CLS[s], t, False) for s, t in PA4["A4"]], ncol_max=4)
date(158.5, TB - 4.3, "8 Dec")
into_spine(160.4, TB)
# row-b arms
LB = {"germ": 65.4, "rfd": 69.6, "ko": 73.8, "zou": 78.0, "nonapo": 82.2, "xena": 86.4}
strand(17.2, TB - 2.6, LB["germ"], 124.5, BLUE, lw=1.0)
join(124.5, LB["germ"], BX0, 64.6, BLUE, lw=1.0)
above(20.4, LB["germ"], "germline arm · 1000G chr22 (kill gate) → chr18 → chr20 (H4, H5)", BLUE, fsz=F_TINY + 0.2,
      fontweight="bold")
for x, lab in [(88.6, f"chr18 {sum(T03_VAL[5:])}/4"), (116.2, f"chr20 {sum(T03_VLT[5:])}/4")]:
    A.add_patch(Circle((x, LB["germ"]), 0.75, fc=BLUE, ec="white", lw=0.4, zorder=6))
    above(x + 1.1, LB["germ"], lab, BLUE)
strand(24.4, TB - 2.6, LB["rfd"], 124.5, PURPLE, lw=1.0)
join(124.5, LB["rfd"], BX0, 70.7, PURPLE, lw=1.0)
above(27.6, LB["rfd"], "replication arm (H3)", PURPLE, fsz=F_TINY + 0.2, fontweight="bold")
above(60.0, LB["rfd"], "OK-seq lagging vs leading strand → POG570 multi-lineage OK-seq", PURPLE)
xmark(42.5, LB["rfd"], "audit")
below(43.7, LB["rfd"], "data-chosen strand sign → fixed sign + equivalence test", AMBER)
strand(24.4, TB - 2.6, LB["ko"], 124.5, TEAL, ls=(0, (3, 1.4)), lw=0.9)
join(124.5, LB["ko"], BX0, 76.8, TEAL, ls=(0, (3, 1.4)), lw=0.9)
above(27.6, LB["ko"], "knockout arm", TEAL, fsz=F_TINY + 0.2, fontweight="bold")
above(60.0, LB["ko"], "Petljak UNG2/REV1 clones, DEV only → causal test moves to yeast", TEAL)
xmark(42.5, LB["ko"], "audit")
xmark(48.3, LB["ko"], "audit")
below(43.7, LB["ko"], "'UNG2 necessary & sufficient', 'REV1 keeps full shift': withdrawn", AMBER)
strand(24.4, TB - 2.6, LB["zou"], 53.4, C["ctrl"], ls=(0, (3, 1.4)), lw=0.9)
above(27.6, LB["zou"], "small-N rescue · Zou 2021", C["ctrl_dark"])
xmark(48.3, LB["zou"], "audit")
below(49.5, LB["zou"], "'6.0× rescue' (unequal thresholds), 'ATP2B4 0/11' (post hoc) → exploratory only", AMBER)
strand(32.2, TB - 2.6, LB["nonapo"], 42.5, C["ctrl"], ls=(0, (3, 1.4)), lw=0.9)
above(33.6, LB["nonapo"], "Stone's throw", C["ctrl_dark"], fsz=F_TINY - 0.4)
xmark(42.5, LB["nonapo"], "fail")
below(43.7, LB["nonapo"], "'universal Pyr>G law' contradicted by its own table; germline part kept as H5", VERM)
strand(24.4, TB - 2.6, LB["xena"], 42.5, C["ctrl"], ls=(0, (1, 1)), lw=0.9)
above(26.6, LB["xena"], "expression", C["ctrl_dark"], fsz=F_TINY - 0.4)
xmark(42.5, LB["xena"], "audit")
below(43.7, LB["xena"], "Xena n = 11 dropped → POG570 RNA-seq in P3-B", AMBER)
strand(105.0, TB - 2.6, LB["nonapo"], 113.0, C["ctrl"], ls=(0, (1, 1)), lw=0.8)
above(107.6, LB["nonapo"], "LOO-Radon hairpin (DEV, not promoted)", C["ctrl_dark"], fsz=F_TINY - 0.4)
RB = TB + 10.8
A.plot([7, 158], [RB, RB], color=FAINT, lw=0.4, zorder=2)
comb([(10.0, "fail", "A3A vs A3B mixture"), (10.4, "fail", "indirect Markov chain"),
      (42.5, "audit", "'REV1 primer grip'"), (42.9, "audit", "'algebraically polar'"),
      (43.3, "audit", "'C>A vs C>T dead null'"), (43.7, "audit", "v1 burn → scope ruling"),
      (48.3, "audit", "'4.65× rescue' factored"), (58.6, "audit", "few-cluster donor test"),
      (66.0, "audit", "model-SE equivalence"),
      (121.8, "audit", "post hoc 86/14 split"), (122.2, "audit", "DEV 0.93 as the size"),
      (131.0, "fail", "P3-B v1 strand bug"), (135.0, "audit", "unpenalised NNLS QC"),
      (138.0, "audit", "'NanoSeq replicates'"), (141.0, "audit", "Moore as independent"),
      (144.0, "fail", "YTCW > RTCW"), (147.0, "audit", "'specificity boundary'"),
      (150.0, "audit", "'proves' post-Ung1"), (153.0, "ring", "quarantined datasets")],
     y_rail=RB, x_min=7, x_max=158)
seal_lanes(RB + 17.6, {"VAL_DEV": 88.6, "VAULT_FINAL": 116.2}, 5.8, XE, p3_from=127.4)

# =============================================================================== row c
YC0 = 135.0
cv.label("c", 0, YC0 - 0.6)
stext(4.5, YC0 - 0.2, "Track 11  WEFT-PolBar  (5–8 Dec)", va="top", fsz=fs.AX_LABEL_PT, fontweight="bold")
TC = 162.0
connector(4.3, TC, "2")
A.plot([5.8, 143.0], [TC, TC], color=INK, lw=1.4, zorder=5, solid_capstyle="round")
node(10.0, TC, ["splits", "locked"], kind="sandbox")
lock(10.0, TC - 3.9)
stext(10.0, TC + 2.9, "6 Dec", ha="center", va="top", fsz=F_TINY - 0.2, color=MUTED, style="italic")
diamond(17.2, TC, 2.6, "white", ORANGE, "v0.1")
stext(17.2, TC + 2.9, "48-h gate", ha="center", va="top", fsz=F_TINY, color=MUTED)
stext(17.2, TC + 4.5, "parked", ha="center", va="top", fsz=F_TINY, color=AMBER, fontweight="bold")
A.add_patch(Circle((22.8, TC), 0.9, fc="white", ec=INK, lw=0.6, zorder=7))
stext(23.2, TC + 1.4, "O.J.R.", ha="center", va="top", fsz=F_TINY - 0.4, color=MUTED)
stext(23.2, TC + 2.9, "picks", ha="center", va="top", fsz=F_TINY - 0.4, color=MUTED)
stext(23.2, TC + 4.4, "option b", ha="center", va="top", fsz=F_TINY - 0.4, color=MUTED)
node(30.2, TC, ["v0.2b", "POLE pivot"], kind="sandbox")
lock(36.2, TC + 3.6)
node(49.1, TC, ["v0.3", "oracle"])
node(62.7, TC, ["v0.3b", "runner"])
YWC = TC + 3.0
for x, lab, v, k in [(42.5, "1", "nogo", "1"), (55.8, "2", "nogo", "2"), (69.6, "3", "go", "3")]:
    audit(x, TC, lab, v)
    waffle(x, YWC, steer_list(P11, k), ncol_max=4)
node(88.6, TC, ["VAL_DEV", "H3 fails"], kind="vault")
lock(83.6, TC + 3.6)


def pb_rows(rows):
    a = [v for n, v in rows if n in ("H1a", "H1b", "H1c")]
    b = [v for n, v in rows if n not in ("H1a", "H1b", "H1c")]
    return a, b


for xv, rows, lab2 in [(88.6, PB_VAL, "H2 · H3 · H4"), (116.2, PB_VLT, "H2 · H4")]:
    r1, r2 = pb_rows(rows)
    lo, _ = dot_row(xv, TC - 5.0, r1, d=0.66, g=0.15, gg=0.5)
    dot_row(xv, TC - 3.95, r2, d=0.66, g=0.15, gg=0.5)
    stext(lo - 0.4, TC - 5.0, "H1a–c", ha="right", va="center", fsz=F_TINY - 0.9, color=MUTED)
    stext(lo - 0.4, TC - 3.95, lab2, ha="right", va="center", fsz=F_TINY - 0.9, color=MUTED)
audit(96.6, TC, "A2", "go")
waffle(96.6, YWC, steer_list(P11, "A2"), ncol_max=2)
node(104.9, TC, ["packet", "no I/O"])
audit(110.4, TC, "PU", "go")
waffle(110.4, YWC, steer_list(P11, "PU"), ncol_max=2)
node(116.2, TC, ["VAULT", "H1a 6/7"], kind="vault")
audit(121.8, TC, "A3", "go")
waffle(121.8, YWC, steer_list(P11, "A3"), ncol_max=2)
node(129.4, TC, ["Mode C", "graduated"], kind="merge")
node(139.0, TC, ["PRE_MERGE", "handoff"], kind="merge")
date(134.2, TC - 4.3, "8 Dec")
into_spine(143.6, TC)
below(126.0, TC + 3.0, "byte-identical import, 85/85 archive parity;", MUTED, fsz=F_TINY - 0.2)
below(126.0, TC + 4.7, "shared cohorts with row b: not independent", MUTED, fsz=F_TINY - 0.2)
LC = {"stageb": 139.4, "pole": 143.0, "mix": 146.6, "pol": 150.2, "auc": 153.8}
strand(17.2, TC - 2.6, LC["stageb"], 21.0, C["ctrl"], ls=(0, (3, 1.4)))
xmark(21.0, LC["stageb"], "fail")
above(22.2, LC["stageb"] + 0.9, "Stage B TLS-polymerase knockouts underpowered (144–850 SNVs per class)", VERM)
strand(22.8, TC - 0.9, LC["pole"], 60.0, C["ctrl"], ls=(0, (3, 1.4)))
above(25.4, LC["pole"], "POLE vs POLD1", C["ctrl_dark"])
xmark(42.5, LC["pole"], "audit")
below(43.7, LC["pole"], "'causal barcode' → DEV-only contrast (POLD1 ≈ 1 patient)", AMBER)
strand(42.5, TC - 1.9, LC["mix"], 124.0, VERM, lw=1.0)
above(74.0, LC["mix"], "anti-mixture arm → H1b", VERM, fsz=F_TINY + 0.2, fontweight="bold")
xmark(55.8, LC["mix"], "audit")
below(57.0, LC["mix"], "M_mix2 discriminator withdrawn → purity strata", AMBER)
above(97.4, LC["mix"], "floor M ≥ 7, K_eff ≥ 3", VERM)
xmark(121.8, LC["mix"], "audit")
below(120.6, LC["mix"], "H1b = 2 signals, not 3", AMBER, ha="right")
strand(30.2, TC - 2.6, LC["pol"], 88.6, PURPLE, lw=1.0)
above(33.0, LC["pol"], "polarity → H3", PURPLE, fsz=F_TINY + 0.2, fontweight="bold")
xmark(42.5, LC["pol"], "audit")
below(44.6, LC["pol"], "'theorem' → exploratory", AMBER)
xmark(88.6, LC["pol"], "fail")
below(89.8, LC["pol"], "ρ 0.62 → 0.33, p = 0.11: withdrawn", VERM)
strand(30.2, TC - 2.6, LC["auc"], 124.0, TEAL, lw=1.0)
above(33.0, LC["auc"], "AUC arm → H2", TEAL, fsz=F_TINY + 0.2, fontweight="bold")
xmark(42.5, LC["auc"], "fail")
below(43.7, LC["auc"], "'strictly RC-odd' AUC: no-interaction donors separate", VERM)
xmark(69.6, LC["auc"], "audit")
above(70.8, LC["auc"], "Z_te dropped; γ_te only", AMBER)
RC = TC + 10.8
A.plot([7, 128], [RC, RC], color=FAINT, lw=0.4, zorder=2)
comb([(42.5, "audit", "'orthogonal to shape'"), (42.9, "audit", "'FWER = 0' (20 reps)"),
      (43.3, "audit", "LOPO omits inversions"),
      (55.8, "audit", "nohd oracle numbers"), (56.2, "audit", "SBS17a anti-mixture"),
      (62.7, "audit", "P ≥ 0.99 stratum"), (88.6, "fail", "SBS7a purity R 0.71"),
      (96.6, "audit", "unnested benchmark"), (110.4, "audit", "'0/32 mixture FPR'"),
      (116.2, "fail", "SBS40 C>A 3/5 folds")],
     y_rail=RC, x_min=7, x_max=128)
seal_lanes(RC + 17.6, {"VAL_DEV": 88.6, "VAULT_FINAL": 116.2}, 5.8, XE)

# =============================================================================== key strip
KF = F_TINY + 0.2


def key_row(y, entries, x=3.0):
    """entries: (glyph_fn or None, text, bold?)"""
    for fn, text, bold in entries:
        if fn is not None:
            fn(x + 0.7, y)
            x += 2.0
        stext(x, y, text, va="center", fsz=F_LAB + 0.2 if bold else KF, fontweight="bold" if bold else "normal")
        x += tw(text, F_LAB + 0.2 if bold else KF, bold) + (1.2 if bold else 2.6)
    return x


def sq(col, mode="fill"):
    def f(x, y):
        if mode == "fill":
            A.add_patch(Rectangle((x - 0.65, y - 0.65), 1.3, 1.3, fc=col, ec=col, lw=0.3, zorder=7))
        elif mode == "open":
            A.add_patch(Rectangle((x - 0.5, y - 0.5), 1.0, 1.0, fc="white", ec=col, lw=0.7, zorder=7))
        elif mode == "fade":
            A.add_patch(Rectangle((x - 0.65, y - 0.65), 1.3, 1.3, fc=col, ec=col, lw=0.3, alpha=0.45, zorder=7))
        elif mode == "waive":
            A.add_patch(Rectangle((x - 0.5, y - 0.5), 1.0, 1.0, fc="white", ec=MUTED, lw=0.7, zorder=7))
            A.add_patch(Circle((x, y), 0.3, fc=INK, ec="none", zorder=8))
    return f


KY = YC1 + 2.6
key_row(KY, [(None, "Steer kind:", True)] + [(sq(VAR[k][1]), VAR[k][0], False) for k in "PSKRBW"])
key_row(KY + 2.9, [(None, "Steer tag:", True), (sq(INK), "BLOCKING", False), (sq(INK, "open"), "WORDING", False),
                   (sq(INK, "fade"), "untagged (v1)", False), (sq(INK, "waive"), "partly waived", False),
                   (None, "Closed:", True), (lambda x, y: xmark(x, y, "fail", 0.55), "failed on data", False),
                   (lambda x, y: xmark(x, y, "audit", 0.55), "withdrawn / narrowed after audit", False),
                   (lambda x, y: xmark(x, y, "ring", 0.55), "dropped or never run", False)])
key_row(KY + 5.8, [(None, "Audit:", True)] + [(lambda x, y, v=v: audit(x, y, "", v, r=0.85), lab, False) for v, lab in
                   [("nogo", "NO-GO"), ("go", "GO"), ("cond", "conditional GO"), ("none", "no gate (v1)")]] +
        [(lambda x, y: lock(x, y + 0.3), "SHA256 freeze before a gate", False),
         (lambda x, y: (dot(x - 0.4, y, True, 0.9), dot(x + 0.7, y, False, 0.9)), "  test passed / failed", False),
         (lambda x, y: connector(x, y, "1", r=0.9), "off-row link", False)])

cv.save("process_governance")
