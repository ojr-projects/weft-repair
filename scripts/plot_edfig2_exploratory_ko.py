"""Extended Data Figure 2 — Exploratory human-cell knockout benchmarks scored against frozen
PCAWG development-set templates: Petljak 2022 APOBEC/repair knockouts in cancer cell lines and
Zou 2021 iPSC repair knockouts (low-df rescue). Exploratory, development-set only, not pre-registered.
Deterministic; reads only committed artifacts.

Inputs
  results/v02_petljak_causal_ko.json     (194 clones, 125,930 SNVs)
  results/v02_zou2021_lowdf_rescue.json  (8 knockouts + ATP2B4 background, 13,318 matched SNVs)
"""
from __future__ import annotations

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import figstyle as fs
from figstyle import ANNOT_PT, AX_LABEL_PT, C, MUT, SMALL_PT, TICK_PT

P = fs.load("results/v02_petljak_causal_ko.json")
Z = fs.load("results/v02_zou2021_lowdf_rescue.json")
B1, B2, B3 = (P["test_b1_wt_and_rev1_intact"], P["test_b2_a3a_a3b_and_neg_controls"],
              P["test_b3_causal_knockouts_REV1_UNG2_SMUG_UNGGFP"])
SPEC = P["spectrum_by_genotype_TCN"]
MP = P["multipair_frozen_transfer_plus2_7"]
assert P["cohort_totals"] == {"n_unique_clones_loaded": 194, "n_snvs_hg19_matched": 125930}
assert SPEC["UNG2_KO"]["frac_CT"] == 0.9661 and SPEC["WT"]["frac_CT"] == 0.7447

ACT, KO, CTRL = C["rc_odd"], C["sky"], C["ctrl_dark"]

# ---- Zou bookkeeping (thresholds re-derived and asserted against the stored summary) -----------
RS = Z["rescue_summary"]
MA = RS["matched_alpha_rescue"]
Z01 = 2.3263  # one-sided p = 0.01
evals = []
for key, e in Z["ko_evaluations"].items():
    gene = e["ko_gene"]
    for t in e["templates_eval"]:
        evals.append(dict(gene=gene, pyr=e["pyr"], src=e["pcawg_dev_source"], pair=tuple(t["pair"]), z=t["Z_1df_frozen_dev"], p9=t["p_9df_ko"],
                          n=e["n_fg_matched"], ok=e["asymptotic_9df_reliable_n300"], loso=t.get("subclone_consistency", {})))
bio = [r for r in evals if r["gene"] not in ("ATP2B4", "UNG")]
atp = [r for r in evals if r["gene"] == "ATP2B4"]
ung = [r for r in evals if r["gene"] == "UNG"]
assert len(bio) == MA["n_bio_pairs"] == 35 and len(atp) == 11
assert sum(r["z"] > Z01 for r in bio) == MA["uncorrected_p_lt_001"]["hits_1df_1sided"] == 12
assert sum(r["p9"] < 0.01 for r in bio) == MA["uncorrected_p_lt_001"]["hits_9df"] == 6
assert sum(r["z"] > Z01 for r in atp) == 2 and RS["neg_ctrl_ATP2B4_prespecified_all_at_p001"] == "2/11"
d_og = RS["direct_OGG1_vs_ATP2B4_SBS18_23"]["all_C"]
assert abs(d_og["Z_1df_ogg1_minus_atp2b4"] + 0.239) < 1e-9
assert Z["rescue_summary"]["cohort_totals"]["n_fg_matched_total_across_8kos"] == 13318
n_small_atp = sum(not r["ok"] for r in atp)

# ---- Petljak numbers used in text --------------------------------------------------------------
rev_dd = B3["REV1_KO_vs_isogenic_WT_CG_vs_CT_dd"]
assert rev_dd["ci95_gamma_dd"] == [-0.5126, 0.5878]
pairs_ds = ["(+2,+3)", "(+2,+4)", "(+3,+4)", "(+4,+5)", "(+5,+6)", "(+6,+7)"]
z_ds = [MP[p]["REV1_intact_CG_vs_CT"]["Z_1df_frozen"] for p in pairs_ds]
zc_ds = [MP[p]["REV1_intact_clone_bootstrap"]["Z_clone_cluster"] for p in pairs_ds]
assert all(MP[p]["REV1_intact_CG_vs_CT"]["passes_1df_21fwer"] for p in pairs_ds)
assert round(min(z_ds), 2) == 3.34 and round(max(z_ds), 2) == 15.78
vcn = B2["NEG_CTRL_nonTCN_VCN_CG_vs_CT"]
assert vcn["T_cond_rc_odd_given_even"] == 0.54

_lo = {(r["gene"], r["pyr"], r["pair"]): r["loso"].get("loso_min_Z") for r in evals}
lo_ogg, lo_atp = _lo[("OGG1", "C", (2, 3))], _lo[("ATP2B4", "C", (2, 3))]
assert (lo_ogg, lo_atp) == (2.78, 2.58)
assert all(_lo[("MSH6", "T", pr)] > 1.96 for pr in ((2, 4), (3, 4), (-3, -2), (2, 5)))
assert _lo[("EXO1", "T", (2, 4))] < 1.96 and _lo[("MSH6", "C", (-3, -2))] < 1.96 and _lo[("OGG1", "C", (-3, -2))] < 1.96


def mm(v, nd=2):
    return f"{v:.{nd}f}".replace("-", "−")


# ---- legend ------------------------------------------------------------------------------------
LEG = [
    ("", "Exploratory benchmarks on published human cell-line data, analysed on the development set only and not pre-registered. "
     "Every test projects a new sample onto a template frozen from PCAWG development-set tumours (the '1-df frozen projection': "
     "one number, so one degree of freedom), and γ is defined as in Fig. 4. Nothing here entered the confirmatory tests of Figs 2–5."),
    ("a,", "APOBEC-induced mutations at TCN sites in cancer cell lines (Petljak 2022, 194 clones). Each bar is a genotype's split into C>T, C>G and "
     f"C>A. Deleting UNG2, the enzyme that removes uracil, leaves {SPEC['UNG2_KO']['frac_CT']:.1%} C>T (wild type {SPEC['WT']['frac_CT']:.1%}): "
     "without uracil excision almost no transversions are made. Numbers = TCN mutations per genotype."),
    ("b,", "The same (+2,+3) C>G-vs-C>T test in each condition. x: how strongly the sample follows the frozen PCAWG template (z). y: how much of "
     "the (+2,+3) interaction is RC-odd after allowing for every RC-even term (conditional χ², 3 df; dashed line = p 0.05). APOBEC-active "
     "lines (orange) are high on both. The non-APOBEC control (VCN sites, grey) scores positive on x, but its signal is entirely RC-even "
     f"(χ² = {vcn['T_cond_rc_odd_given_even']:.2f}), so a positive projection alone is not proof of the RC-odd pattern. Low-burden knockouts (blue) "
     "sit low on both axes."),
    ("c,", "Every downstream pair from (+2,+3) to (+6,+7) also follows its frozen template in the REV1-intact lines (bars = z; all pass a 21-pair "
     "family-wise 0.05 threshold, dashed). Numbers above the bars are z from resampling whole clones, which respects clone-to-clone variation; "
     "open bars are wild-type cells only."),
    ("d,", "γ (95% CI) per cell line and for the knockouts. REV1 knockout keeps a positive (+2,+3) effect, so REV1 is not required for it. "
     f"However, the knockout-minus-isogenic-wild-type difference ({mm(rev_dd['ci95_gamma_dd'][0])} to {mm(rev_dd['ci95_gamma_dd'][1])}) is too wide to rule "
     "out a large drop, and its RC-odd part weakens. UNG2 knockout compared with wild type alone is not distinguishable from zero; only the "
     "comparison against wild type plus extra APOBEC3B differs. Intervals use model errors, except rows marked 'clones', which resample clones."),
    ("e,", f"Human iPSC repair knockouts (Zou 2021; {MA['n_bio_pairs']} knockout × template tests, 13,318 matched mutations). At four matched "
     "error thresholds, the single frozen direction finds about 1.5–2.7 times as many effects as an unconstrained 9-df test of the same pair."),
    ("f,", f"Every knockout × template test. x: the unconstrained 9-df test; y: the frozen 1-df projection; dashed lines = p 0.01. Points above the "
     f"horizontal line but left of the vertical one are effects found only with the frozen direction. Grey diamonds: ATP2B4, a knockout of an "
     f"unrelated gene used as background; {sum(r['z'] > Z01 for r in atp)} of its {len(atp)} tests also cross the line (SBS18, an oxidative-damage "
     f"signature present in all these cells), and OGG1 does not differ from ATP2B4 directly (z = {mm(d_og['Z_1df_ogg1_minus_atp2b4'])}). Hollow points: "
     "arms below 300 mutations, where the 9-df test's asymptotics are unreliable (UNG and part of ATP2B4; UNG is not among the 35)."),
    ("g,", "Is each frozen-direction hit carried by all subclones of the knockout or by one? Dots: z within each subclone; black bar: the lowest "
     f"overall z left after dropping any one subclone (dashed line, z = 1.96). OGG1 (+2,+3) and the four MSH6 T-site hits stay above it whichever "
     "subclone is dropped; EXO1, MSH6 at C sites and OGG1 (−3,−2) fall below it, so they rest on fewer subclones. The ATP2B4 (+2,+3) background "
     f"hit is nearly as robust ({mm(lo_atp)} vs {mm(lo_ogg)}), which is why OGG1 is not claimed as an oxidative-repair-specific effect."),
]

cv = fs.Canvas(panel_h_mm=178, legend=LEG,
               title="Extended Data Fig. 2 | Exploratory human-cell knockout benchmarks scored against frozen tumour templates.")
fig = cv.fig
fs.stage_tag(fig, cv.fx(4), cv.fy(2.6), "Exploratory · development-set benchmark (not pre-registered)", C["ctrl_dark"],
             fs=ANNOT_PT)
cv.text(176, 1.4, "Petljak 2022 · cancer cell lines, APOBEC and repair knockouts (a–d)", ha="right", fontsize=ANNOT_PT,
        color=C["muted"], style="italic")


def ci_row(ax, y, g, lo, hi, col, xl, marker="o", mfc=None, ms=3.2, lw=0.9):
    a, b = max(lo, xl[0]), min(hi, xl[1])
    ax.plot([a, b], [y, y], color=col, lw=lw, solid_capstyle="butt", zorder=2)
    for end, cut, sgn in ((a, lo < xl[0], -1), (b, hi > xl[1], 1)):
        if cut:
            ax.annotate("", (end, y), (end - sgn * 0.12, y), arrowprops=dict(arrowstyle="-|>", color=col, lw=0.6,
                                                                              mutation_scale=4.5))
        else:
            ax.plot([end, end], [y - 0.17, y + 0.17], color=col, lw=0.6)
    if xl[0] <= g <= xl[1]:
        ax.plot(g, y, marker=marker, ms=ms, color=col, mfc=mfc or col, mew=0.8, zorder=3)


# ===== a: spectra ===============================================================================
cv.label("a", 2, 7)
A = cv.ax(24, 13, 30, 46)
GEN = [("WT", "wild type"), ("A3B_KO", "A3B KO (A3A only)"), ("A3A_KO", "A3A KO"), ("A3A_A3B_KO", "A3A + A3B KO"),
       ("SMUG_KO", "SMUG1 KO"), ("UNG-GFP", "UNG overexpr."), ("REV1_KO", "REV1 KO"), ("UNG2_KO", "UNG2 KO")]
ya = np.arange(len(GEN))[::-1]
for y, (k, lab) in zip(ya, GEN):
    s = SPEC[k]
    left = 0
    for cls, f in (("C>T", s["frac_CT"]), ("C>G", s["frac_CG"]), ("C>A", s["frac_CA"])):
        A.barh(y, f, left=left, color=MUT[cls], height=0.72, lw=0)
        left += f
    A.text(1.03, y, f"{s['n_tcn_total']:,}", va="center", fontsize=SMALL_PT - 0.4, color=C["muted"])
    A.text(-0.04, y, lab, ha="right", va="center", fontsize=SMALL_PT, color=C["ink"],
           fontweight="bold" if k in ("UNG2_KO", "WT") else "normal")
A.text(SPEC["UNG2_KO"]["frac_CT"] / 2, ya[-1], f"{SPEC['UNG2_KO']['frac_CT']:.1%} C>T", ha="center", va="center",
       fontsize=SMALL_PT - 0.4, color="white", fontweight="bold")
A.text(SPEC["WT"]["frac_CT"] / 2, ya[0], f"{SPEC['WT']['frac_CT']:.1%}", ha="center", va="center", fontsize=SMALL_PT - 0.4,
       color="white", fontweight="bold")
A.set_xlim(0, 1), A.set_ylim(-0.6, len(GEN) - 0.4)
A.set_yticks([]), A.set_xticks([0, 0.5, 1]), A.set_xticklabels(["0", "50", "100"])
fs.despine(A, left=False)
A.spines["left"].set_visible(False)
A.tick_params(labelsize=TICK_PT, length=2, width=0.5)
A.set_xlabel("% of TCN mutations", fontsize=AX_LABEL_PT)
A.legend(handles=[Patch(color=MUT[c], label=c) for c in ("C>T", "C>G", "C>A")], ncol=3, loc="lower center",
         bbox_to_anchor=(0.45, 1.0), frameon=False, fontsize=SMALL_PT, handlelength=0.9, columnspacing=0.8,
         handletextpad=0.3)

# ===== b: projection z vs conditional RC-odd chi2 =================================================
cv.label("b", 62, 7)
Bx = cv.ax(72, 13, 54, 46)
PTS = [  # key, dict, label, kind, (dx, dy) label offset in points, ha
    (B1["REV1_intact_pooled_CG_vs_CT"], "REV1-intact lines", "act", (-3, 4), "right"),
    (B1["REV1_intact_repeat_masked_CG_vs_CT"], "repeat-masked", "act", (4, -4), "left"),
    (B2["A3B_KO_pure_A3A_CG_vs_CT"], "A3B KO (A3A only)", "act", (-3, 4), "right"),
    (B2["REV1_intact_YTCA_CG_vs_CT"], "YTCA", "act", (0, 6), "center"),
    (B2["REV1_intact_RTCA_CG_vs_CT"], "RTCA", "act", (4, 3), "left"),
    (B3["SMUG_KO_BT474_CG_vs_CT"], "SMUG1 KO", "act", (-3, 3), "right"),
    (B1["WT_CG_vs_CT_cline_tri"], "wild type", "act", (4, -3), "left"),
    (B3["REV1_KO_CG_vs_CT"], "REV1 KO", "ko", (6.2, 3.4), "lead"),
    (B3["UNG_GFP_BC1_CG_vs_CT"], "UNG overexpr.", "ko", (6.2, 10.5), "lead"),
    (B2["A3A_KO_CG_vs_CT"], "A3A KO", "ko", (6.2, 6.4), "lead"),
    (B2["A3A_A3B_DKO_CG_vs_CT"], "A3A+A3B KO", "ko", (6.2, 4.7), "lead"),
    (vcn, "non-APOBEC (VCN) control", "ctrl", (3, 0), "left"),
    (B2["A3B_KO_pure_A3A_CA_vs_CT"], "C>A vs C>T, A3A only", "ctrl", (6.2, 2.4), "lead"),
    (B1["REV1_intact_pooled_CA_vs_CT"], "C>A vs C>T, pooled", "ctrl", (0, 6), "center"),
]
colk = {"act": ACT, "ko": KO, "ctrl": CTRL}
for d, lab, kind, (dx, dy), ha in PTS:
    x, y = d["Z_1df_frozen"], max(d["T_cond_rc_odd_given_even"], 0.3)
    Bx.plot(x, y, "o", ms=3.4 if kind == "act" else 3.0, color=colk[kind], mfc=colk[kind] if kind != "ctrl" else "white",
            mew=0.8, zorder=3)
    if ha == "lead":  # label placed in data coords to the right, with a thin leader line
        Bx.annotate(lab, (x, y), xytext=(dx, dy), textcoords="data", ha="left", va="center", fontsize=SMALL_PT - 0.6,
                    color=colk[kind], arrowprops=dict(arrowstyle="-", lw=0.3, color=colk[kind], shrinkA=0, shrinkB=2))
    else:
        Bx.annotate(lab, (x, y), xytext=(dx, dy), textcoords="offset points", ha=ha, va="center", fontsize=SMALL_PT - 0.6,
                    color=colk[kind])
Bx.set_yscale("log")
Bx.set_xlim(-0.5, 17.5), Bx.set_ylim(0.3, 400)
Bx.axhline(7.815, color=C["ink"], lw=0.5, ls=(0, (2, 1.5)), zorder=1)
Bx.axvline(1.96, color=C["faint"], lw=0.5, zorder=1)
Bx.text(17.3, 8.6, "p = 0.05 (3 df)", ha="right", va="bottom", fontsize=SMALL_PT - 0.6, color=C["ink"])
Bx.set_yticks([0.3, 1, 3, 10, 30, 100, 300]), Bx.set_yticklabels(["≤0.3", "1", "3", "10", "30", "100", "300"])
fs.despine(Bx)
Bx.tick_params(labelsize=TICK_PT, length=2, width=0.5)
Bx.set_xlabel("frozen (+2,+3) projection, z", fontsize=AX_LABEL_PT)
Bx.set_ylabel("RC-odd χ² given RC-even (3 df)", fontsize=AX_LABEL_PT)
Bx.legend(handles=[Line2D([], [], ls="none", marker="o", ms=3, color=ACT, label="APOBEC active"),
                   Line2D([], [], ls="none", marker="o", ms=3, color=KO, label="knockout, low burden"),
                   Line2D([], [], ls="none", marker="o", ms=3, color=CTRL, mfc="white", label="control contrast")],
          loc="lower right", frameon=False, fontsize=SMALL_PT - 0.4, handletextpad=0.2, borderaxespad=0.1)

# ===== c: downstream pairs =======================================================================
cv.label("c", 132, 7)
Cx = cv.ax(141, 13, 35, 46)
xs = np.arange(len(pairs_ds))
z_wt = [MP[p]["WT_CG_vs_CT"]["Z_1df_frozen"] for p in pairs_ds]
Cx.bar(xs - 0.19, z_ds, width=0.36, color=ACT, lw=0)
Cx.bar(xs + 0.19, z_wt, width=0.36, color="white", edgecolor=ACT, lw=0.6)
for x, zc, zz in zip(xs, zc_ds, z_ds):
    Cx.text(x - 0.19, zz + 0.3, f"{zc:.1f}", ha="center", va="bottom", fontsize=SMALL_PT - 0.9, color=C["ink"], rotation=90)
z21 = 2.82  # one-sided family-wise 0.05 over 21 pairs
Cx.axhline(z21, color=C["ink"], lw=0.5, ls=(0, (2, 1.5)))
Cx.set_xticks(xs), Cx.set_xticklabels([p.replace("(", "").replace(")", "") for p in pairs_ds], rotation=90,
                                      fontsize=SMALL_PT)
Cx.set_ylim(0, 19.5), Cx.set_xlim(-0.6, len(xs) - 0.4)
fs.despine(Cx)
Cx.tick_params(labelsize=TICK_PT, length=2, width=0.5)
Cx.set_ylabel("frozen projection, z", fontsize=AX_LABEL_PT)
Cx.text(len(xs) - 0.5, 18.6, "REV1-intact (filled)\nwild type (open)\nlabels: clone z", ha="right", va="top",
        fontsize=SMALL_PT - 0.6, color=C["muted"], linespacing=1.15)

# ===== d: forest =================================================================================
cv.label("d", 2, 70)
D = cv.ax(40, 75, 52, 50)
pc = P["per_cell_line_rev1_intact"]
def g_ci(d):
    return d["gamma_1df"], d["gamma_1df"] - 1.96 * d["se_1df"], d["gamma_1df"] + 1.96 * d["se_1df"]
def boot(d):
    return d["mean_gamma"], d["ci95"][0], d["ci95"][1]
ROWS = [("REV1 intact, per cell line", None, None, None)]
for cl in ("BT-474", "MDA-MB-453", "JSC-1", "HT-1376", "BC-1"):
    ROWS.append((f"{cl} ({pc[cl]['n_b']:,} C>G)", g_ci(pc[cl]), ACT, "o"))
ROWS += [("REV1 knockout (BT-474, MDA-MB-453)", None, None, None),
         ("isogenic wild type", g_ci(B3["isogenic_WT_bm_CG_vs_CT"]), ACT, "o"),
         ("REV1 KO", g_ci(B3["REV1_KO_CG_vs_CT"]), KO, "o"),
         ("REV1 KO, clones", boot(B3["REV1_KO_CG_vs_CT_clone_bootstrap"]), KO, "s"),
         ("REV1 KO − wild type", (rev_dd["gamma_1df_ko_minus_wt"], *rev_dd["ci95_gamma_dd"]), C["ink"], "D"),
         ("UNG2 knockout, C>T vs C>T (clones)", None, None, None),
         ("vs wild type", boot(B3["UNG2_KO_vs_WT_CT_clone_bootstrap"]), KO, "s"),
         ("vs wild type + extra A3B", boot(B3["UNG2_KO_vs_WTplusA3B_CT_clone_bootstrap"]), KO, "s")]
yd = []
y = 0.0
for lab, gc, col, mk in ROWS:
    yd.append(y)
    y -= 0.85 if gc is None else 1.0
xl = (-0.75, 1.6)
D.axvline(0, color=C["faint"], lw=0.6, zorder=0)
for yy, (lab, gc, col, mk) in zip(yd, ROWS):
    if gc is None:
        D.text(-0.02, yy, lab, transform=D.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT,
               fontweight="bold", color=C["ink"])
        continue
    ci_row(D, yy, *gc, col, xl, marker=mk)
    D.text(-0.02, yy, lab, transform=D.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT - 0.4, color=C["ink"])
D.set_xlim(*xl), D.set_ylim(min(yd) - 0.7, 0.6)
D.set_yticks([])
D.spines["left"].set_visible(False)
fs.despine(D, left=False)
D.spines["left"].set_visible(False)
D.tick_params(labelsize=TICK_PT, length=2, width=0.5)
D.set_xlabel("γ, (+2,+3) C>G vs C>T (95% CI)", fontsize=AX_LABEL_PT)
iy = yd[[r[0] for r in ROWS].index("REV1 KO − wild type")]
D.text(1.58, iy, "cannot exclude\na large drop", ha="right", va="center", fontsize=SMALL_PT - 0.6, color=C["ink"],
       style="italic", linespacing=1.1)

# ===== e: matched-alpha rescue ===================================================================
cv.text(176, 70.3, "Zou 2021 · iPSC repair knockouts (e–g)", ha="right", fontsize=ANNOT_PT, color=C["muted"], style="italic")
cv.label("e", 100, 70)
E = cv.ax(110, 76, 66, 22)
THR = [("uncorrected_p_lt_001", "p < 0.01"), ("bonf_35pairs_p_lt_005_over_35", "Bonferroni /35"),
       ("fwer_189pairs_p_lt_005_over_189", "Bonferroni /189"), ("bh_fdr_005_over_35", "FDR 5%")]
xe = np.arange(len(THR))
for i, (k, lab) in enumerate(THR):
    m = MA[k]
    for dx, v, fc, ec in ((-0.26, m["hits_9df"], C["faint"], C["faint"]), (0, m["hits_1df_2sided"], "white", ACT),
                          (0.26, m["hits_1df_1sided"], ACT, ACT)):
        E.bar(i + dx, v, width=0.24, color=fc, edgecolor=ec, lw=0.6)
    E.text(i + 0.26, m["hits_1df_1sided"] + 0.4, f"{m['ratio_1sided_vs_9df']:.1f}×", ha="center", va="bottom",
           fontsize=SMALL_PT - 0.6, color=ACT)
E.set_xticks(xe), E.set_xticklabels([t[1] for t in THR], fontsize=SMALL_PT)
E.set_ylim(0, 18.5)
fs.despine(E)
E.tick_params(labelsize=TICK_PT, length=2, width=0.5)
E.set_ylabel("tests passing\n(of 35)", fontsize=AX_LABEL_PT, linespacing=1.0)
E.legend(handles=[Patch(fc=C["faint"], ec=C["faint"], label="9-df test"), Patch(fc="white", ec=ACT, label="1-df, two-sided"),
                  Patch(fc=ACT, ec=ACT, label="1-df, one-sided")], loc="upper left", ncol=3, frameon=False,
         fontsize=SMALL_PT - 0.4, handlelength=0.9, columnspacing=0.8, borderaxespad=0.0, handletextpad=0.3)

# ===== f: per-test panorama ======================================================================
cv.label("f", 100, 104)
F = cv.ax(110, 110, 66, 50)
GCOL = {"OGG1": C["accent"], "MSH6": KO, "MLH1": KO, "MSH2": KO, "PMS2": KO, "EXO1": KO, "UNG": C["sbs13"], "ATP2B4": CTRL}
for r in evals:
    x, y = -np.log10(max(r["p9"], 1e-6)), r["z"]
    col = GCOL[r["gene"]]
    mk = "D" if r["gene"] == "ATP2B4" else "o"
    F.plot(x, y, mk, ms=3.0 if mk == "o" else 2.7, color=col, mfc=col if r["ok"] else "white", mew=0.8, alpha=0.9, zorder=3)
F.axhline(Z01, color=C["ink"], lw=0.5, ls=(0, (2, 1.5)), zorder=1)
F.axvline(2.0, color=C["ink"], lw=0.5, ls=(0, (2, 1.5)), zorder=1)
F.axhline(0, color=C["faint"], lw=0.5, zorder=0)
F.set_xlim(0, 4.6), F.set_ylim(-2.3, 5.2)
F.text(0.05, 5.0, "frozen direction only", fontsize=SMALL_PT - 0.4, color=C["ink"], va="top", style="italic")
F.text(4.55, 5.0, "both", fontsize=SMALL_PT - 0.4, color=C["ink"], va="top", ha="right", style="italic")
LABS = {("MSH6", (2, 4)): ("MSH6 (+2,+4)", (-3, 3), "right"), ("OGG1", (2, 3)): ("OGG1 (+2,+3)", (3, 3), "left"),
        ("ATP2B4", (2, 3)): ("ATP2B4 (+2,+3)", (3, -2), "left"), ("MLH1", (2, 5)): ("MLH1 (+2,+5)", (-3, 2), "right"),
        ("PMS2", (2, 4)): ("PMS2 (+2,+4)", (-4, 5), "right"), ("MSH6", (-3, -2)): ("MSH6 (−3,−2)", (3, -1), "left")}
for r in evals:
    k = (r["gene"], r["pair"])
    if k in LABS and ((r["pyr"] == "T" and r["gene"] != "ATP2B4") or (r["gene"] in ("OGG1", "ATP2B4") and r["src"] == "SBS18")):
        lab, off, ha = LABS[k]
        F.annotate(lab, (-np.log10(r["p9"]), r["z"]), xytext=off, textcoords="offset points", ha=ha, va="center",
                   fontsize=SMALL_PT - 0.8, color=GCOL[r["gene"]])
fs.despine(F)
F.tick_params(labelsize=TICK_PT, length=2, width=0.5)
F.set_xlabel("9-df test, −log$_{10}$ p", fontsize=AX_LABEL_PT)
F.set_ylabel("frozen 1-df projection, z", fontsize=AX_LABEL_PT)
F.legend(handles=[Line2D([], [], ls="none", marker="o", ms=3, color=C["accent"], label="OGG1 (oxidative repair)"),
                  Line2D([], [], ls="none", marker="o", ms=3, color=KO, label="mismatch repair genes"),
                  Line2D([], [], ls="none", marker="o", ms=3, color=C["sbs13"], mfc="white", label="UNG (< 300 mutations)"),
                  Line2D([], [], ls="none", marker="D", ms=2.7, color=CTRL, label="ATP2B4 background")],
         loc="lower right", frameon=False, fontsize=SMALL_PT - 0.6, handletextpad=0.2, borderaxespad=0.1)

# ===== g: per-subclone robustness of every 1-df hit ===============================================
cv.label("g", 2, 134)
Gx = cv.ax(14, 140, 82, 20)
hits = [r for r in evals if r["z"] > Z01 and r["loso"].get("per_subclone_Z")]
order = {"OGG1": 0, "MSH6": 1, "MLH1": 2, "PMS2": 3, "EXO1": 4, "UNG": 5, "ATP2B4": 6}
hits.sort(key=lambda r: (order[r["gene"]], -r["z"]))
assert len(hits) == 12 + 2 + 1, len(hits)  # 12 biological + 2 ATP2B4 + 1 UNG
for i, r in enumerate(hits):
    col = GCOL[r["gene"]]
    zs = r["loso"]["per_subclone_Z"]
    Gx.plot([i] * len(zs), zs, "o", ms=1.9, color=col, mfc=col if r["ok"] else "white", mew=0.5, alpha=0.85, zorder=3)
    Gx.plot([i - 0.32, i + 0.32], [r["loso"]["loso_min_Z"]] * 2, color=C["ink"], lw=0.9, zorder=4)
Gx.axhline(0, color=C["faint"], lw=0.5, zorder=0)
Gx.axhline(1.96, color=C["ink"], lw=0.4, ls=(0, (2, 1.5)), zorder=0)
labs = [f"{r['gene']} {'C' if r['pyr'] == 'C' else 'T'} {r['pair'][0]:+d},{r['pair'][1]:+d}".replace("-", "−") for r in hits]
Gx.set_xticks(range(len(hits))), Gx.set_xticklabels(labs, rotation=90, fontsize=SMALL_PT - 0.9)
for t, r in zip(Gx.get_xticklabels(), hits):
    t.set_color(GCOL[r["gene"]])
Gx.set_xlim(-0.6, len(hits) - 0.4)
fs.despine(Gx)
Gx.tick_params(axis="y", labelsize=TICK_PT, length=2, width=0.5)
Gx.tick_params(axis="x", length=0, pad=1.5)
Gx.set_ylabel("z per subclone", fontsize=AX_LABEL_PT)
Gx.text(len(hits) - 0.5, Gx.get_ylim()[1], "bar = lowest z after\ndropping one subclone", ha="right", va="top",
        fontsize=SMALL_PT - 0.8, color=C["ink"], linespacing=1.1)
cv.save("edfig2_exploratory_ko")
