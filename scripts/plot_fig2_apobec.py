"""Figure 2 — Downstream (+2,+3) RC-odd context tracks APOBEC C>G in four tumour cohorts: mirrored
(-3,-2) control, outcome triangle, frozen-template replication and post-hoc equivalence controls.
Deterministic; reads only committed artefacts.

Inputs
  results/p3_posthoc_r2_diagnostics.json                  (mirrored pairs, clustering, homopolymer exclusion; post hoc)
  results/v03_dev_dryrun_confirmatory.json                (PCAWG DEV)
  results/v03_val_dev_confirmatory.json                   (PCAWG VAL_DEV)
  results/v04_vault_final_confirmatory.json               (nonPCAWG VAULT_FINAL)
  results/p3b_pog570_somatic_confirmatory_v2_strandfix.json (POG570, corrected rerun)
  results/p3b_pog570_somatic_confirmatory.json            (POG570 v1, as first executed)
  results/p3_posthoc_ytca_and_tcr.json                    (post hoc: true YTCA/RTCA; transcription strand)
  results/v01_pcawg_sbs2_vs_sbs13_dev.json                (development-set 4x4 tables)
"""
from __future__ import annotations

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon, Rectangle

import figstyle as fs
from figstyle import ANNOT_PT, C, SMALL_PT

dev = fs.load("results/v03_dev_dryrun_confirmatory.json")["family1_pcawg_somatic"]
val = fs.load("results/v03_val_dev_confirmatory.json")["family1_pcawg_somatic"]
vf = fs.load("results/v04_vault_final_confirmatory.json")["family1_nonpcawg_wgs"]
pog = fs.load("results/p3b_pog570_somatic_confirmatory_v2_strandfix.json")
pog1 = fs.load("results/p3b_pog570_somatic_confirmatory.json")
pf = pog["family_p3b_1_confirmatory"]
pf1 = pog1["family_p3b_1_confirmatory"]
lin = pog["secondary"]["rfd_per_lineage"]
ph = fs.load("results/p3_posthoc_ytca_and_tcr.json")
assert ph["epistemic_classification"] == "post_hoc_sensitivity_analysis"
mot = ph["analysis_A_POG570_YTCA_RTCA"]["SBS13_CG_vs_CA"]
tcr = ph["analysis_B_TCR_conditional_delta_gamma"]
TX_ROWS = [("External tumours", tcr["nonPCAWG_WGS"]["SBS13_CG_vs_CA_primary"]["TS_minus_NTS_TOST"]),
           ("POG570", tcr["POG570_WGS"]["SBS13_CG_vs_CA_primary"]["TS_minus_NTS_TOST"])]
assert all(t["tost_margin"] == 0.30 and t["verdict_locked_spec"] == "bounded_within_pm_0.30" for _, t in TX_ROWS)
assert pf["family_pass_at_005"]["H3_constitutive"] and not pf1["family_pass_at_005"]["H3_constitutive"]


def ci_of(h):
    return h.get("ci95_t_cons") or h.get("ci95_gamma_t") or h["ci95_t"]


COH = [
    ("PCAWG", "development · 91 donors", dev, "dev"),
    ("PCAWG", "held-out · 81 donors", val, "val"),
    ("External", "independent test · 307 samples", vf, "vault"),
    ("POG570", f"metastatic · {pog['qc_counts']['n_donors_retained']} donors", pf, "p3"),
]
assert dev["n_donors"] == 91 and val["n_donors"] == 81 and vf["n_donors"] == 307

H3_ROWS = [
    ("PCAWG development", dev["H3_RFD_TOST_equivalence"], False),
    ("PCAWG held-out", val["H3_RFD_TOST_equivalence"], False),
    ("External tumours", vf["H3_RFD_TOST_equivalence"], False),
    ("POG570 constitutive", pf["H3_constitutive_RFD_TOST"], False),
    ("  IMR90", lin["IMR90"], False),
    ("  GM06990", lin["GM06990"], False),
    ("  K562", lin["K562"], False),
    ("  HeLa-S3", lin["HeLa_S3"], False),
    ("POG570 first run (strand error)", pf1["H3_constitutive_RFD_TOST"], True),
]
ratios = [r[1]["lag_to_lead_ratio"] for r in H3_ROWS if not r[2]]
margin = pf["H3_constitutive_RFD_TOST"]["tost_margin"]
h1a_vals = [c[2]["H1a_causal_triangle_CG_vs_CA"]["gamma_hat"] for c in COH]
h1b_vals = [c[2]["H1b_causal_triangle_CA_vs_CT_upper025"]["gamma_hat"] for c in COH]
vd = val["H3_RFD_TOST_equivalence"]
_just = [vd["ci95_gamma_dd_cons"], TX_ROWS[0][1]["ci95_normal"]]  # the two intervals that narrowly exclude 0
assert all(-margin < lo < hi < 0 for lo, hi in _just)
assert all(r["ci95_gamma_dd_cons"][0] < 0 < r["ci95_gamma_dd_cons"][1] for _, r, g in H3_ROWS if not g and r is not vd)
assert TX_ROWS[1][1]["ci95_normal"][0] < 0 < TX_ROWS[1][1]["ci95_normal"][1]


r2 = fs.load("results/p3_posthoc_r2_diagnostics.json")
assert r2["epistemic_classification"] == "post_hoc_round2_diagnostics"
SOM = {"External tumours": r2["somatic_nonPCAWG"], "POG570": r2["somatic_POG570"]}
MIR = {k: v["mirrored_outcomes"]["contrasts"] for k, v in SOM.items()}
CLU = {k: v["clustering_and_homopolymer"] for k, v in SOM.items()}
NOHP = {k: v["homopolymer_ge4bp_exclusion"]["SBS13_CG_vs_CA_no_homopolymer"] for k, v in CLU.items()}


def eo(co, con, pair):
    """conditional (RC-even / df, RC-odd / df) for one mirrored offset pair"""
    v = MIR[co][con][pair]
    return v["cond_rce_given_rco"]["T_cond_model_per_df"], v["cond_rco_given_rce"]["T_cond_model_per_df"]


LEG = [
    ("", "Does the (+2,+3) effect replicate, is it specific to that position, and does it survive the obvious confounders? γ scores how differently two "
     "mutation types use (+2,+3), along one RC-odd direction frozen in the first PCAWG split (0 = no difference; 1 = as large as in that split)."),
    ("a)", "Position test. Bars: evidence (χ² per degree of freedom, each part tested given the other) for the RC-even (blue) and RC-odd (orange) parts at four pairs of positions. "
     "Numbers: even/odd ratio, below 1 when RC-odd leads. At the mirror position (−3,−2) RC-odd evidence falls about five-fold for C>G vs C>A and more for C>G vs C>T, but does not vanish. "
     "The balance flips from odd to even in three of four panels; in POG570 C>G vs C>A, RC-even already leads slightly at (+2,+3). Post hoc; axes differ."),
    ("b)", "The (+2,+3) table for each pair of outcomes (log-odds; purple favours the first-named outcome; PCAWG development set). C>G differs from both others in the same way; C>A and C>T barely differ. C>T "
     "mixes direct copying of uracil with post-excision bypass, so C>G vs C>A is the cleaner contrast (Fig. 1d)."),
    ("c)", f"Replication. C>G vs C>A (orange) is positive in every cohort, easing from {h1a_vals[0]:.2f} to {h1a_vals[2]:.2f}, partly because the direction was learned in the first split. C>A vs C>T (grey) stays near 0, below "
     "its +0.25 bound. Hollow, post hoc: after removing sites near runs of 4 or more identical bases, and by motif (Y = C/T, R = A/G; not proof of which enzyme acted). Bars = 95% CI."),
    ("d)", "Confounders. Change in γ between two groups of sites (95% CI); inside the blue zone (±0.30, about half the effect) counts as bounded, which is not the same as zero. "
     "Circles C>G vs C>A, squares C>G vs C>T; hollow = post hoc. Exceptions are marked: in dense mutation showers (kataegis) one interval excludes 0 and runs past the zone, and two are inconclusive. "
     "The faint row is the first POG570 run, invalidated by a strand-indexing error (Supplementary Note\u00a01). Right: lagging-to-leading mutation ratio."),
]

cv = fs.Canvas(panel_h_mm=161, legend=LEG,
               title="Fig. 2 | Downstream (+2,+3) context tracks APOBEC C>G in four tumour cohorts and largely resists confounders.")

# ================================================================ panel a — mirrored position test
cv.label("a", 0, 0)
PAIRS = ["(-5,-4)", "(-3,-2)", "(2,3)", "(4,5)"]
PLAB = ["(−5,−4)", "(−3,−2)", "(+2,+3)", "(+4,+5)"]
XP = np.array([0, 1, 2.35, 3.35])
CON = [("SBS13_CG_vs_CA", "SBS13 C>G vs SBS13 C>A"), ("SBS13_CG_vs_SBS2_CT", "SBS13 C>G vs SBS2 C>T")]
for r_, (con, ctitle) in enumerate(CON):
    top = max(max(eo(co, con, p)) for co in MIR for p in PAIRS) * 1.22
    for c_, co in enumerate(MIR):
        X = cv.ax(13 + c_ * 45, 10 + r_ * 31, 38, 18.5)
        X.axvspan(1.85, 2.85, color="#FBF3EC", lw=0, zorder=0)
        for x_, p in zip(XP, PAIRS):
            e, o = eo(co, con, p)
            X.bar(x_ - 0.18, e, 0.34, color=C["rc_even"], lw=0)
            X.bar(x_ + 0.18, o, 0.34, color=C["rc_odd"], lw=0)
            if p in ("(-3,-2)", "(2,3)"):
                X.text(x_, max(e, o) + top * 0.025, f"{e / o:.2f}", ha="center", va="bottom", fontsize=SMALL_PT, fontweight="bold",
                       color=C["rc_odd"] if e < o else C["rc_even"])
        X.plot(1.675, 0, "s", ms=4.5, color=fs.MUT["C>T"], clip_on=False, zorder=5)
        X.text(1.675, 0, "C", ha="center", va="center", fontsize=4.4, color="white", fontweight="bold", zorder=6)
        X.set_xlim(-0.6, 3.95)
        X.set_ylim(0, top)
        X.set_xticks(XP)
        X.set_xticklabels(PLAB, fontsize=4.9)
        X.tick_params(axis="x", length=0)
        if c_ == 0:
            X.set_ylabel("χ² per df", fontsize=SMALL_PT)
        else:
            X.set_yticklabels([])
        X.text(0.025, 0.98, co, transform=X.transAxes, fontsize=SMALL_PT, color=C["muted"], ha="left", va="top")
        o0, o1 = eo(co, con, "(2,3)")[1], eo(co, con, "(-3,-2)")[1]
        assert o0 / o1 > 5
    cv.text(13, 5.0 + r_ * 31, ctitle, fontsize=SMALL_PT, fontweight="bold")
h = [Rectangle((0, 0), 1, 1, color=C["rc_even"], label="RC-even"), Rectangle((0, 0), 1, 1, color=C["rc_odd"], label="RC-odd")]
cv.fig.legend(handles=h, loc="upper right", bbox_to_anchor=(cv.fx(97), cv.fy(4.4)), frameon=False, fontsize=SMALL_PT, ncol=2,
              handlelength=0.9, handleheight=0.8, columnspacing=0.9, handletextpad=0.4, borderaxespad=0)
assert [round(eo(co, con, p)[0] / eo(co, con, p)[1], 2) < 1 for con, _ in CON for co in MIR for p in ("(2,3)",)] == [True, False, True, True]

# ================================================================ panel b — outcome triangle with real 4x4 tiles
cv.label("b", 98, 0)
tri = fs.load("results/v01_pcawg_sbs2_vs_sbs13_dev.json")["part_c_raw_maf_dev"]["causal_triangle_SBS2_CT_vs_SBS13_CA_vs_SBS13_CG"]["pair_2_3"]
TT = {"CGCA": tri["SBS13_CG_vs_SBS13_CA"], "CACT": tri["SBS13_CA_vs_SBS2_CT"], "CGCT": tri["SBS13_CG_vs_SBS2_CT"]}
A = cv.blank(101, 3, 78, 58)
P = {"CT": (39, 6.5), "CG": (10, 47), "CA": (68, 47)}
A.plot([18.5, 27.0], [47, 47], color=C["rc_odd"], lw=3.0, solid_capstyle="butt", zorder=1)
A.plot([50.5, 59.5], [47, 47], color=C["rc_odd"], lw=3.0, solid_capstyle="butt", zorder=1)


def edge(p0, p1, ycut, **kw):
    (x0_, y0_), (x1_, y1_) = p0, p1
    for ya, yb_ in ((y0_, ycut[0]), (ycut[1], y1_)):
        ta, tb = (ya - y0_) / (y1_ - y0_), (yb_ - y0_) / (y1_ - y0_)
        A.plot([x0_ + ta * (x1_ - x0_), x0_ + tb * (x1_ - x0_)], [ya, yb_], zorder=1, **kw)


edge(P["CT"], P["CA"], (15.5, 37.5), color=C["ctrl_dark"], lw=0.9)
edge(P["CT"], P["CG"], (15.5, 37.5), color=C["rc_odd"], lw=1.6)
info = {"CG": ("SBS13", "C>G"), "CA": ("SBS13", "C>A"), "CT": ("SBS2", "C>T")}
for k, (x, y) in P.items():
    sig, mut = info[k]
    fs.box(A, x - 8.5, y - 4.5, 17, 9, "", fc="white", ec=fs.MUT[mut] if mut != "C>G" else C["ink"], lw=1.0, zorder=4)
    A.text(x, y - 1.7, mut, ha="center", va="center", fontsize=ANNOT_PT + 0.6, fontweight="bold", zorder=5,
           color={"C>T": fs.MUT["C>T"], "C>G": C["ink"], "C>A": "#1590BA"}[mut])
    A.text(x, y + 2.0, sig, ha="center", va="center", fontsize=SMALL_PT, zorder=5, color=C["sbs13"] if sig == "SBS13" else C["sbs2"],
           fontweight="bold")
TS = 16.5
centres = {"CGCA": (39, 44.5), "CACT": (55.5, 25.5), "CGCT": (22.5, 25.5)}
vmax = 0.45
for key, (cx, cy) in centres.items():
    ax_ = cv.ax(101 + cx - TS / 2, 3 + cy - TS / 2, TS, TS)
    fs.tile4(ax_, TT[key]["theta_4x4"], vmax, fs=3.7, show_rows=key != "CACT", show_cols=True)
    ax_.tick_params(labelsize=4.4, pad=0.6)
    if key == "CACT":
        ax_.yaxis.tick_right()
        ax_.set_yticks(range(4))
        ax_.set_yticklabels(list(fs.BASES))
        for t, bb in zip(ax_.get_yticklabels(), fs.BASES):
            t.set_color(fs.BASE[bb]); t.set_fontweight("bold")
lab = {"CGCA": ("C>G vs C>A: strong pattern", C["rc_odd"], (39, 57.6)),
       "CACT": ("C>A vs C>T\nnear-flat", C["ctrl_dark"], (72.0, 25.5)),
       "CGCT": ("C>G vs\nC>T:\nsimilar", C["rc_odd"], (6.0, 25.5))}
for key, (t, col, (x, y)) in lab.items():
    A.text(x, y, t, ha="center", va="center", fontsize=SMALL_PT, color=col, fontweight="bold", linespacing=1.05, zorder=6)
A.text(1, 0.5, "(+2,+3) 4×4 θ, PCAWG dev. set\nrows: base at +2\ncolumns: base at +3", fontsize=4.6, color=C["muted"], va="top",
       linespacing=1.05)
# colour key
ck = cv.ax(170, 4, 1.6, 12)
import matplotlib as _mpl  # noqa: E402
cb = _mpl.colorbar.ColorbarBase(ck, cmap=fs.lor_cmap(), norm=_mpl.colors.Normalize(-vmax, vmax), orientation="vertical")
cb.set_ticks([-0.4, 0, 0.4])
cb.set_ticklabels(["−0.4", "0", "+0.4"])
cb.ax.tick_params(labelsize=4.4, length=1.5, pad=0.8)
cb.outline.set_linewidth(0.3)


# ================================================================ panel c — four-cohort replication
cv.label("c", 0, 68)
Cx = cv.ax(31, 76, 37, 77)
rows = [(n, s_, f["H1a_causal_triangle_CG_vs_CA"], f["H1b_causal_triangle_CA_vs_CT_upper025"], False) for n, s_, f, _ in COH]
rows += [("External", "homopolymers removed", NOHP["External tumours"], None, True), ("POG570", "homopolymers removed", NOHP["POG570"], None, True),
         ("POG570", "YTCA sites", mot["YTCA"], None, True), ("POG570", "RTCA sites", mot["RTCA"], None, True)]
yy = np.arange(len(rows))[::-1].astype(float)
yy[4:] -= 0.6
Cx.axvspan(-0.25, 0.25, color=C["band"], zorder=0, lw=0)
Cx.text(0.0, yy[0] + 0.62, "±0.25 bound", ha="center", va="bottom", fontsize=4.8, color=C["muted"])
Cx.axvline(0, color=C["faint"], lw=0.6)
for y_, (name, sub, ha, hb, sec) in zip(yy, rows):
    g = ha["gamma_hat"]
    lo, hi = ci_of(ha)
    Cx.errorbar(g, y_ + (0.14 if hb else 0), xerr=[[g - lo], [hi - g]], fmt="o", ms=3.0, color=C["rc_odd"], elinewidth=0.9,
                capsize=1.0, capthick=0.5, mfc="white" if sec else C["rc_odd"], mew=0.8)
    if hb:
        g = hb["gamma_hat"]
        lo, hi = ci_of(hb)
        Cx.errorbar(g, y_ - 0.18, xerr=[[g - lo], [hi - g]], fmt="s", ms=2.7, color=C["ctrl_dark"], elinewidth=0.9, capsize=1.0, capthick=0.5)
    Cx.text(-0.04, y_ + 0.15, name, transform=Cx.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT, color=C["muted"] if sec else C["ink"])
    Cx.text(-0.04, y_ - 0.2, sub, transform=Cx.get_yaxis_transform(), ha="right", va="center", fontsize=4.7, color=C["muted"])
Cx.text(-0.04, yy[4] + 0.68, "post hoc:", transform=Cx.get_yaxis_transform(), ha="right", va="center", fontsize=4.8, color=C["muted"], style="italic")
Cx.set_xlim(-0.35, 1.15)
Cx.set_ylim(yy.min() - 0.5, yy[0] + 0.55)
Cx.set_yticks([])
Cx.spines["left"].set_visible(False)
Cx.set_xticks([0, 0.5, 1.0])
Cx.set_xticklabels(["0", "0.5", "1"])
Cx.set_xlabel("γ, (+2,+3) RC-odd projection")
h = [Line2D([], [], marker="o", ls="", color=C["rc_odd"], ms=3, label="C>G vs C>A"),
     Line2D([], [], marker="s", ls="", color=C["ctrl_dark"], ms=2.7, label="C>A vs C>T")]
cv.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(cv.fx(25), cv.fy(68.3)), frameon=False, fontsize=SMALL_PT,
              handletextpad=0.2, borderaxespad=0, ncol=2, columnspacing=0.8)

# ================================================================ panel d — equivalence forest
cv.label("d", 76, 68)
D = cv.ax(115, 76, 44, 77)


def rfd(h3):
    return h3["gamma_lag_minus_lead"], *h3["ci95_gamma_dd_cons"]


def tost(t):
    return t["delta_gamma_1_minus_0"], *t["ci95_normal"]


def clu(co, split, con):
    return CLU[co][split][con]["clustered_minus_dispersed_TOST"]


ROWS = []  # (kind, label, (d, lo, hi), contrast, hollow, note)
ROWS.append(("head", "Replication strand: lagging − leading"))
for lab, h3, ghost in H3_ROWS:
    ROWS.append(("ghost" if ghost else "row", ("POG570 · " + lab.strip()) if lab.startswith("  ") else lab.replace("POG570 constitutive", "POG570, four lines agreeing"), rfd(h3), "CT",
                 False, f"{h3['lag_to_lead_ratio']:.2f}×"))
ROWS.append(("head", "Transcription strand: transcribed − not"))
ROWS += [("row", lab, tost(t), "CA", True, "") for lab, t in TX_ROWS]
ROWS.append(("head", "Motif: YTCA − RTCA"))
ROWS.append(("row", "POG570", tost(mot["YTCA_minus_RTCA_jackknife"]), "CA", True, ""))
VERD = {"bounded_within_pm_0.30": "", "inconclusive_ci_overlaps_bound_and_zero": "inconclusive", "divergent_excludes_zero_exceeds_bound": "exceeds zone"}
for split, title in (("split_2kb_vs_gt20kb", "Clustered ≤ 2 kb − dispersed > 20 kb"), ("split_kataegis_ge3_10kb_vs_gt20kb", "Kataegis − dispersed > 20 kb")):
    ROWS.append(("head", title))
    for con, tag in (("SBS13_CG_vs_CA", "CA"), ("SBS13_CG_vs_SBS2_CT", "CT")):
        for co in SOM:
            t = clu(co, split, con)
            assert t["tost_margin"] == margin
            ROWS.append(("row", co, tost(t), tag, True, VERD[t["verdict_locked_spec"]]))
kat = [r for r in ROWS if r[0] == "row" and r[5] in ("inconclusive", "exceeds zone")]
assert sorted(r[5] for r in kat) == ["exceeds zone", "inconclusive", "inconclusive"] and kat == [r for r in ROWS[-4:] if r[5]]
D.axvspan(-margin, margin, color="#E5F0F8", zorder=0, lw=0)
D.axvline(0, color=C["faint"], lw=0.6)
for x in (-margin, margin):
    D.axvline(x, color=C["rc_even"], lw=0.6, ls=(0, (2, 1.5)))
y = 0.0
for r in ROWS:
    if r[0] == "head":
        y -= 0.35
        D.text(-0.78, y, r[1], transform=D.get_yaxis_transform(), ha="left", va="center", fontsize=SMALL_PT, fontweight="bold")
        y -= 1.0
        continue
    kind, lab, (g, lo, hi), con, hollow, note = r
    sub = lab.startswith("POG570 · ")
    col = C["faint"] if kind == "ghost" else (C["ctrl_dark"] if sub else C["rc_odd"] if con == "CA" else C["ink"])
    xl_ = (-0.42, 0.62)
    D.errorbar(g, y, xerr=[[g - lo], [hi - g]], fmt="o" if con == "CA" else "s", ms=3.0 if con == "CA" else 2.7, color=col, elinewidth=0.9, capsize=1.0,
               capthick=0.5, mfc="white" if hollow or kind == "ghost" else col, mew=0.8)
    D.text(-0.03, y, lab, transform=D.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT if not sub else 4.8,
           color=C["muted"] if sub or kind == "ghost" else C["ink"])
    D.text(1.02, y, note, transform=D.get_yaxis_transform(), ha="left", va="center", fontsize=SMALL_PT,
           color=C["muted"] if "×" in note else C["fail"], fontweight="normal" if "×" in note else "bold")
    y -= 1.0
D.set_xlim(-0.42, 0.62)
D.set_ylim(y + 0.3, 0.3)
D.set_yticks([])
D.spines["left"].set_visible(False)
D.set_xticks([-0.3, 0, 0.3, 0.6])
D.set_xticklabels(["−0.3", "0", "0.3", "0.6"])
D.set_xlabel("Δγ between groups of sites")
D.text(0, 0.45, f"equivalence zone ±{margin:.2f}", ha="center", va="bottom", fontsize=4.8, color=C["rc_even"])
D.text(1.02, 0.35, "lag : lead", transform=D.get_yaxis_transform(), ha="left", va="bottom", fontsize=4.8, color=C["muted"])
h = [Line2D([], [], marker="o", ls="", color=C["rc_odd"], ms=3, label="C>G vs C>A"),
     Line2D([], [], marker="s", ls="", color=C["ink"], ms=2.7, label="C>G vs C>T")]
cv.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(cv.fx(84), cv.fy(68.3)), frameon=False, fontsize=SMALL_PT,
              handletextpad=0.2, borderaxespad=0, ncol=2, columnspacing=0.8)

cv.save("fig2_apobec")
