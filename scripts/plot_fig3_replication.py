"""Figure 3 — Residual (non-additive) strand-polar term for both co-primary APOBEC C>G contrasts at (+2,+3) in four tumour cohorts: mirrored
(-3,-2) control, outcome triangle, frozen-template replication (with purity and homopolymer
sensitivity) and the dual-contrast equivalence controls.
Deterministic; reads only committed artefacts.

Inputs
  results/p3_posthoc_r3_stratification.json               (both contrasts per cohort, purity, dual-contrast confounders; post hoc)
  results/p3_posthoc_r2_diagnostics.json                  (mirrored pairs, homopolymer exclusion; post hoc)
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
    ("External", "independent · 307 samples", vf, "vault"),
    ("POG570", "metastatic · 110 APOBEC donors", pf, "p3"),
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


r3 = fs.load("results/p3_posthoc_r3_stratification.json")
assert r3["epistemic_classification"] == "post_hoc_round3_stratification"
CO3 = r3["cohorts"]
MAT = r3["confounder_dual_contrast_matrix"]
CA, CT = "SBS13_CG_vs_CA", "SBS13_CG_vs_SBS2_CT"
B1 = {k: CO3[k]["block1_coprimary_and_purity95"] for k in ("PCAWG_dev", "PCAWG_val_dev", "nonPCAWG_WGS", "POG570_WGS")}
K_INF = [(b["P_ge_070"][CA]["K_inf"], b["P_ge_070"][CT]["K_inf"]) for b in B1.values()]
assert K_INF == [(14, 48), (12, 48), (78, 192), (48, 76)], K_INF
assert [round(b["P_ge_070"][CA]["gamma_hat"], 4) for b in B1.values()] == [round(v, 4) for v in h1a_vals]
n_apobec_pog = B1["POG570_WGS"]["n_donors_total"]


def t9(co, con, pair):
    return MIR[co][con][pair]["T9_model"]


EVEN_SHARE = [eo(co, con, "(2,3)")[0] / sum(eo(co, con, "(2,3)")) for con in (CA, CT) for co in MIR]
ODD_DROP = {con: [eo(co, con, "(2,3)")[1] / eo(co, con, "(-3,-2)")[1] for co in MIR] for con in (CA, CT)}
T9_DROP = {con: [t9(co, con, "(2,3)") / t9(co, con, "(-3,-2)") for co in MIR] for con in (CA, CT)}
assert min(T9_DROP[CT]) > 5 and min(ODD_DROP[CA]) > 5 and max(T9_DROP[CA]) < 2
kat_ext = MAT["clustering_kataegis_ge3_10kb_vs_gt20kb"]["nonPCAWG_WGS"]["CG_vs_CT"]
assert kat_ext["delta_gamma"] == 0.2506 and kat_ext["ci95"] == [0.0751, 0.4261]
p95 = {k: (B1[k]["P_ge_095"][CA]["gamma_hat"], B1[k]["P_ge_095"][CT]["gamma_hat"]) for k in ("nonPCAWG_WGS", "POG570_WGS")}

LEG = [
    ("", "Everything here is what remains after the single-base effects of Fig. 2 are removed, for two equally primary comparisons: C>G vs C>A and C>G vs C>T. "
     "γ scores how differently two mutation types use pairs of bases at (+2,+3), along one RC-odd direction fixed in the first PCAWG split "
     "(0 = no difference; 1 = as large as in that split)."),
    ("a)", "Position test. Bars: evidence (χ² per degree of freedom, each part tested given the other) for the RC-even (blue) and RC-odd (orange) parts at four pairs of positions. "
     f"Numbers: even/odd ratio, below 1 when RC-odd leads. At (+2,+3) both parts are present (RC-even share {min(EVEN_SHARE):.0%}–{max(EVEN_SHARE):.0%}). At the mirror position (−3,−2) the RC-odd part falls "
     f"{min(ODD_DROP[CA]):.1f}–{max(ODD_DROP[CA]):.1f}-fold for C>G vs C>A and {min(ODD_DROP[CT]):.0f}–{max(ODD_DROP[CT]):.0f}-fold for C>G vs C>T, without vanishing. "
     f"Line under each plot: total evidence for pairwise effects (all 9 df), which falls {min(T9_DROP[CT]):.1f}–{max(T9_DROP[CT]):.1f}-fold for C>G vs C>T but only {min(T9_DROP[CA]):.1f}–{max(T9_DROP[CA]):.1f}-fold for C>G vs C>A. "
     "A property that looks the same from both strands can therefore not be the sole explanation. Axes differ."),
    ("b)", "The pairwise (+2,+3) table for each pair of outcomes (log-odds, single-base effects removed; purple favours the first-named outcome; PCAWG development set). C>G differs from both others in the same way; C>A and C>T barely differ. "
     "C>G vs C>A compares two outcomes that both follow uracil excision; C>G vs C>T has far more mutations, but C>T mixes direct copying of uracil with post-excision bypass (Fig. 1d)."),
    ("c)", f"Replication. Both C>G vs C>A (orange circles) and C>G vs C>T (black squares) are positive in every cohort; C>A vs C>T (grey diamonds) stays near 0, below its +0.25 bound. "
     "K = number of informative donors or samples for the two primary comparisons. Hollow: sensitivity checks. Keeping only mutations assigned to the signature with probability "
     f"P ≥ 0.95 brings C>G vs C>A ({p95['nonPCAWG_WGS'][0]:.2f} and {p95['POG570_WGS'][0]:.2f}) close to C>G vs C>T ({p95['nonPCAWG_WGS'][1]:.2f} and {p95['POG570_WGS'][1]:.2f}); "
     "removing sites near runs of 4 or more identical bases changes little. Bars = 95% CI."),
    ("d)", "Confounders, both comparisons side by side. Change in γ between two groups of sites (95% CI); an interval inside the blue zone (±0.30, about half the effect) counts as bounded, which is not the same as zero. "
     "Flags mark the exceptions. For replication strand, C>G vs C>A is inconclusive in both PCAWG splits, in POG570 and in one of its four cell-line maps, because C>A is rarer. "
     f"In dense mutation showers (kataegis) the external C>G vs C>T difference is {kat_ext['delta_gamma']:+.3f} ({kat_ext['ci95'][0]:+.3f} to {kat_ext['ci95'][1]:+.3f}), excluding 0 and running past the zone; C>G vs C>A is inconclusive there in both cohorts. "
     "Y = C/T, R = A/G (motif classes, not proof of which enzyme acted). The faint row is the first POG570 run, invalidated by a strand-indexing error (Supplementary Note 1). "
     "Numbers beside the replication-strand rows: lagging-to-leading mutation ratio. Apart from the replication-strand C>G vs C>T rows, all are sensitivity analyses added after the main tests."),
]

cv = fs.Canvas(panel_h_mm=163, legend=LEG,
               title="Fig. 3 | What single bases leave unexplained: a strand-polar (+2,+3) term that replicates in four cohorts, weakens at the mirror position and largely resists confounders.")

# ================================================================ panel a — mirrored position test
cv.label("a", 0, 0)
PAIRS = ["(-5,-4)", "(-3,-2)", "(2,3)", "(4,5)"]
PLAB = ["(−5,−4)", "(−3,−2)", "(+2,+3)", "(+4,+5)"]
XP = np.array([0, 1, 2.35, 3.35])
CON = [("SBS13_CG_vs_CA", "SBS13 C>G vs SBS13 C>A"), ("SBS13_CG_vs_SBS2_CT", "SBS13 C>G vs SBS2 C>T")]
for r_, (con, ctitle) in enumerate(CON):
    top = max(max(eo(co, con, p)) for co in MIR for p in PAIRS) * 1.25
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
        t0, t1 = t9(co, con, "(2,3)"), t9(co, con, "(-3,-2)")
        cv.text(13 + c_ * 45 + 19, 10 + r_ * 31 + 18.5 + 4.3, f"all 9 df: {t0:,.0f} at (+2,+3), {t1:,.0f} at (−3,−2) · {t0 / t1:.1f}× lower",
                fontsize=4.7, color=C["muted"], ha="center")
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


# ================================================================ panel c — four-cohort replication, both co-primary contrasts
cv.label("c", 0, 70)
Cx = cv.ax(34, 80, 30, 75)
HP = {k: v["homopolymer_ge4bp_exclusion"] for k, v in CLU.items()}
rows = []  # (name, sub, CA dict, CT dict, CA-vs-CT dict | None, hollow)
for (n, s_, f, _), key in zip(COH, B1):
    rows.append((n, s_, B1[key]["P_ge_070"][CA], B1[key]["P_ge_070"][CT], f["H1b_causal_triangle_CA_vs_CT_upper025"], False))
for name, key, co in (("External", "nonPCAWG_WGS", "External tumours"), ("POG570", "POG570_WGS", "POG570")):
    rows.append((name, "purity P ≥ 0.95", B1[key]["P_ge_095"][CA], B1[key]["P_ge_095"][CT], None, True))
for name, key, co in (("External", "nonPCAWG_WGS", "External tumours"), ("POG570", "POG570_WGS", "POG570")):
    hp = HP[co]
    assert round(hp[CA + "_no_homopolymer"]["gamma_hat"], 4) == MAT["homopolymer_ge4bp_exclusion"][key]["CG_vs_CA_gamma"]
    rows.append((name, "homopolymers removed", hp[CA + "_no_homopolymer"], hp[CT + "_no_homopolymer"], None, True))
yy = np.arange(len(rows))[::-1].astype(float)
yy[4:] -= 0.75
Cx.axvspan(-0.25, 0.25, color=C["band"], zorder=0, lw=0)
Cx.text(0.0, yy[0] + 0.62, "±0.25 bound", ha="center", va="bottom", fontsize=4.8, color=C["muted"])
Cx.axvline(0, color=C["faint"], lw=0.6)
for y_, (name, sub, a_, t_, hb, sec) in zip(yy, rows):
    for h_, dy, fmt, ms, col in ((a_, 0.22, "o", 3.0, C["rc_odd"]), (t_, 0.0, "s", 2.7, C["ink"])):
        g = h_["gamma_hat"]
        lo, hi = h_["ci95_t"]
        Cx.errorbar(g, y_ + dy, xerr=[[g - lo], [hi - g]], fmt=fmt, ms=ms, color=col, elinewidth=0.9, capsize=1.0, capthick=0.5,
                    mfc="white" if sec else col, mew=0.8)
    if hb:
        g = hb["gamma_hat"]
        lo, hi = ci_of(hb)
        Cx.errorbar(g, y_ - 0.22, xerr=[[g - lo], [hi - g]], fmt="D", ms=2.2, color=C["ctrl"], elinewidth=0.9, capsize=1.0, capthick=0.5)
    Cx.text(-0.04, y_ + 0.16, name, transform=Cx.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT, color=C["muted"] if sec else C["ink"])
    Cx.text(-0.04, y_ - 0.2, sub, transform=Cx.get_yaxis_transform(), ha="right", va="center", fontsize=4.7, color=C["muted"])
    Cx.text(1.04, y_ + 0.02, f"{a_['K_inf']} / {t_['K_inf']}", transform=Cx.get_yaxis_transform(), ha="left", va="center", fontsize=4.8,
            color=C["muted"] if sec else C["ink"])
Cx.text(1.04, yy[0] + 0.62, "K informative", transform=Cx.get_yaxis_transform(), ha="left", va="bottom", fontsize=4.8, color=C["muted"])
Cx.text(-0.04, yy[4] + 0.72, "sensitivity:", transform=Cx.get_yaxis_transform(), ha="right", va="center", fontsize=4.8, color=C["muted"], style="italic")
Cx.set_xlim(-0.35, 1.15)
Cx.set_ylim(yy.min() - 0.55, yy[0] + 0.55)
Cx.set_yticks([])
Cx.spines["left"].set_visible(False)
Cx.set_xticks([0, 0.5, 1.0])
Cx.set_xticklabels(["0", "0.5", "1"])
Cx.set_xlabel("γ, (+2,+3) RC-odd projection")
h = [Line2D([], [], marker="o", ls="", color=C["rc_odd"], ms=3, label="C>G vs C>A"),
     Line2D([], [], marker="s", ls="", color=C["ink"], ms=2.7, label="C>G vs C>T"),
     Line2D([], [], marker="D", ls="", color=C["ctrl"], ms=2.2, label="C>A vs C>T")]
cv.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(cv.fx(8), cv.fy(70.3)), frameon=False, fontsize=SMALL_PT,
              handletextpad=0.2, borderaxespad=0, ncol=3, columnspacing=0.8)

# ================================================================ panel d — dual-contrast equivalence forest
cv.label("d", 78, 70)
D = cv.ax(113, 80, 33, 75)


def from_b2(e):
    return dict(d=e["gamma_lag_minus_lead"], ci=e["ci95_normal"], ratio=e["lag_to_lead_pair_ratio"])


def from_mat(e):
    return dict(d=e["delta_gamma"], ci=e["ci95"], ratio=None, bounded=e["bounded_within_pm_0.30"])


def b2(key, track):
    e = CO3[key]["block2_replication_strand_dual_contrast"][track]
    return from_b2(e[CA]), from_b2(e[CT])


def mat(name, key):
    e = MAT[name][key]
    return from_mat(e["CG_vs_CA"]), from_mat(e["CG_vs_CT"])


ROWS = [("head", "Replication strand: lagging − leading"),
        ("row", "PCAWG development", *b2("PCAWG_dev", "HeLa_S3")),
        ("row", "PCAWG held-out", *b2("PCAWG_val_dev", "HeLa_S3")),
        ("row", "External tumours", *b2("nonPCAWG_WGS", "HeLa_S3")),
        ("row", "POG570, four maps agreeing", *b2("POG570_WGS", "constitutive_3of4"))]
ROWS += [("sub", "POG570 · " + lab, *b2("POG570_WGS", trk)) for lab, trk in (("IMR90", "IMR90"), ("GM06990", "GM06990"), ("K562", "K562"), ("HeLa-S3", "HeLa_S3"))]
g1 = pf1["H3_constitutive_RFD_TOST"]
ROWS.append(("ghost", "POG570 first run (strand error)", None, dict(d=g1["gamma_lag_minus_lead"], ci=g1["ci95_gamma_dd_cons"], ratio=g1["lag_to_lead_ratio"])))
for title, name, keys in (("Transcription strand: transcribed − not", "transcription_strand_TS_minus_NTS", ("nonPCAWG_WGS", "POG570_WGS")),
                          ("Motif: YTCA − RTCA", "YTCA_minus_RTCA", ("POG570_WGS",)),
                          ("Clustered ≤ 2 kb − dispersed > 20 kb", "clustering_2kb_vs_gt20kb", ("nonPCAWG_WGS", "POG570_WGS")),
                          ("Kataegis − dispersed > 20 kb", "clustering_kataegis_ge3_10kb_vs_gt20kb", ("nonPCAWG_WGS", "POG570_WGS"))):
    ROWS.append(("head", title))
    ROWS += [("row", {"nonPCAWG_WGS": "External tumours", "POG570_WGS": "POG570"}[k], *mat(name, k)) for k in keys]
# the dual-contrast matrix and the per-cohort blocks must agree on the headline replication-strand rows
for key, mk, trk in (("PCAWG_val_dev", "PCAWG_val_dev", "HeLa_S3"), ("nonPCAWG_WGS", "nonPCAWG_WGS", "HeLa_S3"), ("POG570_WGS", "POG570_WGS_constitutive", "constitutive_3of4")):
    for got, ref in zip(b2(key, trk), mat("replication_strand_RFD", mk)):
        assert got["d"] == ref["d"] and got["ci"] == ref["ci"]
        assert ref["bounded"] == (-margin < ref["ci"][0] and ref["ci"][1] < margin)


def verdict(e):
    lo, hi = e["ci"]
    inside = -margin < lo and hi < margin
    assert e.get("bounded", inside) == inside
    return "" if inside else ("exceeds zone" if lo > 0 or hi < 0 else "inconclusive")


D.axvspan(-margin, margin, color="#E5F0F8", zorder=0, lw=0)
D.axvline(0, color=C["faint"], lw=0.6)
for x in (-margin, margin):
    D.axvline(x, color=C["rc_even"], lw=0.6, ls=(0, (2, 1.5)))
XL = (-0.62, 0.62)
y = 0.0
FLAGS = []
for r in ROWS:
    if r[0] == "head":
        y -= 0.35
        D.text(-1.03, y, r[1], transform=D.get_yaxis_transform(), ha="left", va="center", fontsize=SMALL_PT, fontweight="bold")
        y -= 1.0
        continue
    kind, lab, ea, et = r
    notes = []
    for e, dy, fmt, ms, col, tag in ((ea, 0.2, "o", 3.0, C["rc_odd"], "C>A"), (et, -0.2, "s", 2.7, C["ink"], "C>T")):
        if e is None:
            continue
        g, (lo, hi) = e["d"], e["ci"]
        assert XL[0] < lo and hi < XL[1], (lab, lo, hi)
        colr = C["faint"] if kind == "ghost" else col
        D.errorbar(g, y + dy, xerr=[[g - lo], [hi - g]], fmt=fmt, ms=ms if kind != "sub" else ms - 0.5, color=colr, elinewidth=0.9 if kind != "sub" else 0.7,
                   capsize=1.0, capthick=0.5, mfc="white" if kind == "ghost" else colr, mew=0.8, alpha=0.75 if kind == "sub" else 1.0)
        v = verdict(e) if kind != "ghost" else ""
        if v:
            notes.append(f"{tag} {v}")
            FLAGS.append((lab, tag, v))
    D.text(-0.03, y, lab, transform=D.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT if kind != "sub" else 4.8,
           color=C["muted"] if kind in ("sub", "ghost") else C["ink"])
    if et.get("ratio"):
        D.text(1.03, y, f"{et['ratio']:.2f}×", transform=D.get_yaxis_transform(), ha="left", va="center", fontsize=4.8, color=C["muted"])
    D.text(1.27 if et.get("ratio") else 1.03, y, "; ".join(notes), transform=D.get_yaxis_transform(), ha="left", va="center", fontsize=4.8, color=C["fail"], fontweight="bold")
    y -= 1.0
assert [f for f in FLAGS if f[1] == "C>T"] == [("External tumours", "C>T", "exceeds zone")], FLAGS
assert [f[0] for f in FLAGS if f[1] == "C>A"] == ["PCAWG development", "PCAWG held-out", "POG570, four maps agreeing", "POG570 · K562", "External tumours", "POG570"], FLAGS
assert n_apobec_pog == 110
D.set_xlim(*XL)
D.set_ylim(y + 0.3, 0.3)
D.set_yticks([])
D.spines["left"].set_visible(False)
D.set_xticks([-0.6, -0.3, 0, 0.3, 0.6])
D.set_xticklabels(["−0.6", "−0.3", "0", "0.3", "0.6"])
D.set_xlabel("Δγ between groups of sites")
D.text(0, 0.45, f"equivalence zone ±{margin:.2f}", ha="center", va="bottom", fontsize=4.8, color=C["rc_even"])
D.text(1.03, 0.35, "lag : lead", transform=D.get_yaxis_transform(), ha="left", va="bottom", fontsize=4.8, color=C["muted"])
h = [Line2D([], [], marker="o", ls="", color=C["rc_odd"], ms=3, label="C>G vs C>A"),
     Line2D([], [], marker="s", ls="", color=C["ink"], ms=2.7, label="C>G vs C>T")]
cv.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(cv.fx(86), cv.fy(70.3)), frameon=False, fontsize=SMALL_PT,
              handletextpad=0.2, borderaxespad=0, ncol=2, columnspacing=0.8)
print("panel d flags:", FLAGS)

cv.save("fig3_replication")
