"""Extended Data Figure 1 — Governance architecture (Methods §4.1): how three
tracks converged on one symmetry operator, the sealed data tiers, and the full
Phase 3 ledger including failures and the one post-unblinding correction.
Procedural context only; not an empirical claim. Deterministic; the Phase 3
ledger is read from the committed result JSONs.

Inputs
  results/p3a_germline_dnm_hgdp_confirmatory.json
  results/p3b_pog570_somatic_confirmatory.json               (v1, as first executed)
  results/p3b_pog570_somatic_confirmatory_v2_strandfix.json  (v2, post-unblinding fix)
  results/p3c_normal_tissue_confirmatory.json
  results/p3e_causal_yeast_aid_confirmatory.json
"""
from __future__ import annotations

from matplotlib.patches import FancyBboxPatch, Rectangle

import figstyle as fs
from figstyle import ANNOT_PT, C, SMALL_PT


def families(path):
    d = fs.load(path)
    out = []

    def walk(o, p):
        if isinstance(o, dict):
            for k, v in o.items():
                if k == "family_pass_at_005" and isinstance(v, dict):
                    out.append((p, v))
                elif isinstance(v, dict):
                    walk(v, p + "/" + k)
    walk(d, "")
    return out


P3A = families("results/p3a_germline_dnm_hgdp_confirmatory.json")
P3B1 = families("results/p3b_pog570_somatic_confirmatory.json")
P3B2 = families("results/p3b_pog570_somatic_confirmatory_v2_strandfix.json")
P3C = families("results/p3c_normal_tissue_confirmatory.json")
P3E = families("results/p3e_causal_yeast_aid_confirmatory.json")


def nice(path):
    tail = [s for s in path.split("/") if s and s != "confirmatory"][-1]
    m = {"family_p3a_1_decode_2025": "deCODE 2025 de novo", "family_p3a_2_ceph_2019": "CEPH 2019 de novo",
         "family_p3a_3_hgdp_929_chr21": "HGDP chr21", "family_p3b_1_confirmatory": "POG570 tumours",
         "P3C-1A_Wang2023_Normal_SmallIntestine": "Wang 2023 crypts", "P3C-1B_Lawson2020_Normal_Bladder_WGS": "Lawson 2020 bladder",
         "P3C-2A_Abascal2021_NanoSeq": "NanoSeq (Abascal 2021)", "P3C-2B_Moore2021_PanBody_exclSB": "Moore 2021 pan-body",
         "family_p3e_1_puzon_yeast": "Puzon 2026 yeast", "family_p3e_2_taylor_yeast_deaminases": "Taylor 2013 yeast AID",
         "family_p3e_3_machado_bcell_aid": "Machado 2022 B cell"}
    return m.get(tail, tail)


TRACKS = [("P3-A", "germline de novo", P3A), ("P3-B", "somatic tumours", P3B2), ("P3-C", "normal tissue", P3C),
          ("P3-E", "causal yeast / AID", P3E)]
n_pass = sum(sum(bool(x) for x in v.values()) for _, _, fam in TRACKS for _, v in fam)
n_all = sum(len(v) for _, _, fam in TRACKS for _, v in fam)
v1_pass = n_pass - sum(sum(bool(x) for x in v.values()) for _, v in P3B2) + sum(sum(bool(x) for x in v.values()) for _, v in P3B1)
assert (v1_pass, n_pass, n_all) == (26, 27, 43), (v1_pass, n_pass, n_all)
v1map = P3B1[0][1]
fixed_keys = [k for k, v in P3B2[0][1].items() if v and not v1map[k]]
assert fixed_keys == ["H3_constitutive"], fixed_keys

LEG = [
    ("", "Procedural context for Methods §4.1, not a result in its own right."),
    ("a,", "Three originally separate lines of work (the WEFT v1 discovery engine, WEFT-Repair and WEFT-PolBar) converged on the same fixed "
     "reverse-complement split of each flank pair into 6 RC-even and 3 RC-odd directions. Data were then opened in sealed stages: free exploration on "
     "DEV; a single locked look at VAL_DEV; one final look at VAULT_FINAL, after which it counts as spent; then new, pre-registered Phase 3 datasets. "
     "Each stage was frozen by SHA256 hashes before it was opened, and an independent read-only auditor reviewed every stage without editing code. "
     "Search and model-building were AI-assisted (Gemini Neon); audits were by a separate model (Claude Fable)."),
    ("b,", f"Every Phase 3 pre-registered test, one square each ({n_all} in total). Filled = passed at the pre-registered threshold; empty = failed. "
     f"All failures stay in the record. The half-filled square is the POG570 lagging/leading test: it failed as first run because of a strand-orientation "
     f"bug, and passed after a single-line fix made after seeing that failure. Phase 3 total: {v1_pass}/{n_all} as first executed, {n_pass}/{n_all} after the fix."),
    ("c,", "WEFT-Repair and WEFT-PolBar draw on the same PCAWG, nonPCAWG and 1000 Genomes data, so agreement between them is not independent replication."),
]

cv = fs.Canvas(panel_h_mm=109, legend=LEG,
               title="Extended Data Fig. 1 | Governance: sealed data tiers, read-only auditing and a complete Phase 3 ledger.")

# ================================================================ panel a — architecture
cv.label("a", 0, 0)
A = cv.blank(3, 2, 175, 44)
# three tracks converging
trk = [("WEFT v1 engine", "exhaustive ±15 bp scan"), ("WEFT-Repair", "APOBEC repair outcome"), ("WEFT-PolBar", "many processes")]
for i, (t, sub) in enumerate(trk):
    y = 3 + i * 11.5
    fs.box(A, 1, y, 30, 9, "", fc="#F5F5F5", ec=C["ctrl_dark"], lw=0.6)
    A.text(16, y + 3.0, t, ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold")
    A.text(16, y + 6.4, sub, ha="center", va="center", fontsize=SMALL_PT, color=C["muted"])
    fs.arrow(A, 31.5, y + 4.5, 40, 19.5, ms=4, color=C["ctrl_dark"], lw=0.6)
# shared operator
fs.box(A, 40.5, 11.5, 27, 16, "", fc="white", ec=C["ink"], lw=0.8)
A.text(54, 14.3, "shared operator", ha="center", va="center", fontsize=SMALL_PT, color=C["muted"])
for j in range(6):
    A.add_patch(Rectangle((44.0 + (j % 3) * 3.0, 17.0 + (j // 3) * 3.0), 2.7, 2.7, fc=C["rc_even"], ec="white", lw=0.3, zorder=5))
for j in range(3):
    A.add_patch(Rectangle((55.2 + j * 3.0, 18.5), 2.7, 2.7, fc=C["rc_odd"], ec="white", lw=0.3, zorder=5))
A.text(48.4, 25.2, "6 RC-even", ha="center", va="center", fontsize=SMALL_PT - 0.4, color=C["rc_even"])
A.text(59.6, 25.2, "3 RC-odd", ha="center", va="center", fontsize=SMALL_PT - 0.4, color=C["rc_odd"])
fs.arrow(A, 68, 19.5, 75, 19.5, ms=5)
# tier ladder
tiers = [("DEV", "open exploration", "#EDEDED", C["ink"]), ("VAL_DEV", "one locked look", "#D5D5D5", C["ink"]),
         ("VAULT_FINAL", "one look, then spent", "#4A4A4A", "white"), ("Phase 3", "new data, pre-registered", C["rc_even"], "white")]
tx = 75.5
for i, (t, sub, fc, tc) in enumerate(tiers):
    x = tx + i * 25
    fs.box(A, x, 13.5, 22, 12, "", fc=fc, ec="none")
    A.text(x + 11, 17.3, t, ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold", color=tc)
    A.text(x + 11, 21.8, sub, ha="center", va="center", fontsize=SMALL_PT - 0.3, color=tc)
    if i:
        fs.arrow(A, x - 3, 19.5, x - 0.3, 19.5, ms=4)
        # SHA256 lock glyph between tiers
        A.add_patch(FancyBboxPatch((x - 2.6, 8.2), 2.0, 1.7, boxstyle="round,pad=0,rounding_size=0.3", fc=C["accent"], ec="none"))
        A.plot([x - 2.2, x - 2.2, x - 1.0, x - 1.0], [8.2, 7.2, 7.2, 8.2], color=C["accent"], lw=0.7)
A.text(tx + 12.5 * 4, 5.2, "SHA256 freeze before every gate (orange locks)", ha="center", va="center", fontsize=SMALL_PT, color=C["accent"])
# audit lane
A.plot([tx, tx + 97], [32.5, 32.5], color=C["sbs13"], lw=0.9)
for i, lab in enumerate(["audit", "audit", "audit", "audit"]):
    x = tx + 11 + i * 25
    A.plot([x, x], [25.5, 32.5], color=C["sbs13"], lw=0.6, ls=(0, (1.5, 1)))
    A.plot(x, 32.5, "o", ms=3.4, color=C["sbs13"], mec="white", mew=0.4)
    A.text(x, 35.0, lab, ha="center", va="top", fontsize=SMALL_PT, color=C["sbs13"], fontweight="bold")
A.text(tx, 40.5, "independent read-only auditor at every gate (AUDIT 1–4 logs archived; no code edits; numbered steers)", ha="left", va="center",
       fontsize=SMALL_PT, color=C["sbs13"])
A.text(1, 40.5, "AI-assisted search (Gemini Neon) · audits by Claude Fable", fontsize=SMALL_PT, color=C["muted"], va="center")

# ================================================================ panel b — Phase 3 ledger
cv.label("b", 0, 49)
B = cv.blank(3, 52, 120, 56)
sq = 5.0
TRACK_COL = {"P3-A": C["rc_even"], "P3-B": C["rc_odd"], "P3-C": C["sbs13"], "P3-E": C["accent"]}
cols = {0: ["P3-A", "P3-B"], 1: ["P3-C", "P3-E"]}
for ci, tids in cols.items():
    x0c = ci * 61
    y = 1.0
    for tid, tdesc, fam in [t for t in TRACKS if t[0] in tids]:
        col = TRACK_COL[tid]
        tp = sum(sum(bool(x) for x in v.values()) for _, v in fam)
        tn = sum(len(v) for _, v in fam)
        B.text(x0c + 1, y, f"{tid} · {tdesc}  {tp}/{tn}", fontsize=SMALL_PT, fontweight="bold", color=col, va="top")
        y += 3.8
        for path, v in fam:
            B.text(x0c + 27, y + sq / 2, nice(path), fontsize=SMALL_PT - 0.3, ha="right", va="center", color=C["ink"])
            for j, (k, ok) in enumerate(v.items()):
                x = x0c + 28.5 + j * (sq + 0.6)
                fixed = tid == "P3-B" and k in fixed_keys
                filled = ok and not fixed
                B.add_patch(Rectangle((x, y), sq, sq, fc=col if filled else "white", ec=col, lw=0.7))
                if fixed:
                    B.add_patch(Rectangle((x, y + sq / 2), sq, sq / 2, fc=col, ec="none"))
                B.text(x + sq / 2, y + (sq * 0.27 if fixed else sq / 2), k.split("_")[0], ha="center", va="center", fontsize=3.7,
                       color="white" if filled else col, fontweight="bold", zorder=5)
            y += sq + 0.9
        y += 1.6
B.text(1, 52.5, f"Phase 3 total: {v1_pass}/{n_all} as first executed → {n_pass}/{n_all} after the POG570 strand fix (half-filled square)",
       fontsize=SMALL_PT, color=C["ink"], fontweight="bold", va="center")

# ================================================================ panel c — shared cohorts
cv.label("c", 127, 49)
Cm = cv.blank(128, 55, 50, 30)
coh = ["PCAWG", "nonPCAWG", "1000 Genomes"]
an = ["WEFT-Repair", "WEFT-PolBar"]
for j, a in enumerate(an):
    Cm.text(22 + j * 14, 2, a, ha="center", va="center", fontsize=SMALL_PT, fontweight="bold",
            color=C["rc_odd"] if j == 0 else C["rc_even"])
for i, c_ in enumerate(coh):
    yy = 8 + i * 6.5
    Cm.text(14, yy, c_, ha="right", va="center", fontsize=SMALL_PT)
    for j in range(2):
        Cm.plot(22 + j * 14, yy, "o", ms=5.5, color=C["rc_odd"] if j == 0 else C["rc_even"])
    Cm.plot([22, 36], [yy, yy], color=C["faint"], lw=1.4, zorder=0)
Cm.text(1, 28.5, "same data underlie both analyses", fontsize=SMALL_PT, color=C["muted"], va="center")

cv.save("edfig1_governance")
