"""Figure 2 — Single-position (+2,+3) polarity, the 15-df deviance split, pentanucleotide and TCN
strata, and tumour-type stability of the two co-primary APOBEC C>G contrasts. Deterministic;
reads only committed artefacts.

Inputs
  results/p3_posthoc_r4_marginal_and_mirror.json  (post hoc: single-base odds ratios at -3, -2, +2, +3; 15-df
                                                   deviance split; pentanucleotide and TCN strata)
  results/p3_posthoc_r3_stratification.json       (post hoc: 16-dinucleotide ratios and Mantel-Haenszel odds
                                                   ratios, TCN and organ-group gamma, Cochran's Q)
Schema note: in block2 "m3_m2", the G2_p2_* / pct_p2_* keys hold offset -3 and G2_p3_* / pct_p3_* hold -2.
"""
from __future__ import annotations

import matplotlib as mpl
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import figstyle as fs
from figstyle import ANNOT_PT, C, SMALL_PT

r3 = fs.load("results/p3_posthoc_r3_stratification.json")
assert r3["epistemic_classification"] == "post_hoc_round3_stratification"
CO = r3["cohorts"]
PL = r3["combined_nonPCAWG_plus_POG570_plain_effect_sizes"]
SUM = PL["summary"]
CA, CT = "SBS13_CG_vs_CA", "SBS13_CG_vs_SBS2_CT"
COL = {CA: C["rc_odd"], CT: C["ink"]}
MK = {CA: ("o", 3.0), CT: ("s", 2.7)}
COHORTS = [("PCAWG_dev", "PCAWG development"), ("PCAWG_val_dev", "PCAWG held-out"), ("nonPCAWG_WGS", "External tumours"), ("POG570_WGS", "POG570")]

n_cg, n_ca, n_ct = PL["n_cg_total"], PL["n_ca_total"], PL["n_ct_total"]
N_TOT = n_cg + n_ca + n_ct
N_SAMPLES = sum(CO[k]["block1_coprimary_and_purity95"]["n_donors_total"] for k in ("nonPCAWG_WGS", "POG570_WGS"))
assert N_TOT == 664_888 and N_SAMPLES == 417
DI = {d["dinucleotide"]: d for d in PL["dinucleotides_16"]}
for d in DI.values():  # exact ratios from the counts (the stored ratio fields are rounded to 3-4 dp)
    assert abs(d["n_cg"] / d["n_ca"] - d["raw_cg_over_ca"]) < 1e-3 and abs(d["n_cg"] / d["n_ct"] - d["raw_cg_over_ct"]) < 1e-3
    d["raw_cg_over_ca"], d["raw_cg_over_ct"] = d["n_cg"] / d["n_ca"], d["n_cg"] / d["n_ct"]
assert len(DI) == 16
P2 = {d["base"]: d for d in PL["pos_plus2_marginal"]}
P3 = {d["base"]: d for d in PL["pos_plus3_marginal"]}
for d in list(DI.values()) + list(P2.values()) + list(P3.values()):
    for m in (d["CG_vs_CA_mh"], d["CG_vs_CT_mh"]):
        assert abs(m["n_b"] / m["n_a"] - m["ratio_b_over_a"]) < 1e-3
        m["ratio_b_over_a"] = m["n_b"] / m["n_a"]
OVERALL = {"ca": n_cg / n_ca, "ct": n_cg / n_ct}
lo_ca, hi_ca, fold_ca = SUM["raw_cg_over_ca_min_max_fold"]
lo_ct, hi_ct, fold_ct = SUM["raw_cg_over_ct_min_max_fold"]
or_ca, or_ct = SUM["or_mh_CG_vs_CA_min_max_fold"], SUM["or_mh_CG_vs_CT_min_max_fold"]
for got, want in ((DI["TC"]["raw_cg_over_ca"], 3.77), (DI["AA"]["raw_cg_over_ca"], 20.15), (DI["CC"]["raw_cg_over_ct"], 0.48), (DI["AG"]["raw_cg_over_ct"], 2.06)):
    assert abs(got - want) < 0.0051, (got, want)
assert abs(DI["TC"]["raw_cg_over_ca"] - lo_ca) < 1e-3 and abs(DI["AA"]["raw_cg_over_ca"] - hi_ca) < 1e-3
assert abs(DI["CC"]["raw_cg_over_ct"] - lo_ct) < 1e-3 and abs(DI["AG"]["raw_cg_over_ct"] - hi_ct) < 1e-3
assert [round(v, 3) for v in or_ca[:2]] == [0.363, 3.799] and [round(v, 3) for v in or_ct[:2]] == [0.411, 2.941]


def mm(v, nd=2):
    return f"{v:+.{nd}f}".replace("-", "−")


def strata(key, con):
    return CO[key]["block3_trinucleotide_strata"][con]["strata"]


def q3(key, con):
    return CO[key]["block3_trinucleotide_strata"][con]["cochrans_Q"]


def organs(key, con):
    return CO[key]["block4_tumour_type_stratification"]["organ_groups_" + con]


def q4(key, con):
    return CO[key]["block4_tumour_type_stratification"]["cochrans_Q_" + ("CG_vs_CA" if con == CA else "CG_vs_CT") + "_minK3"]


tcg_k = [strata(k, CT)["TCG"]["K_inf"] for k, _ in COHORTS]
q4_ct_p = [q4(k, CT)["p_het"] for k, _ in COHORTS]
q4_pog_ca = q4("POG570_WGS", CA)
assert (min(tcg_k), max(tcg_k)) == (2, 15) and all(p > 0.05 for p in q4_ct_p)
assert round(q4_pog_ca["Q"], 2) == 4.42 and round(q4_pog_ca["p_het"], 3) == 0.219
tca_tct = [strata(k, con)[t]["gamma_hat"] for k, _ in COHORTS for con in (CA, CT) for t in ("TCA", "TCT")]
assert min(tca_tct) > 0.4

def clipped_bar(X, g, lo, hi, y_, xl, key, hollow=False, alpha=1.0):
    """point + 95% CI; intervals leaving the axis end in an arrowhead at the frame"""
    col = COL[key]
    a, b = max(lo, xl[0]), min(hi, xl[1])
    X.plot([a, b], [y_, y_], color=col, lw=0.9, solid_capstyle="butt", alpha=alpha, zorder=2)
    for v, edge, mk in ((lo, xl[0], "<"), (hi, xl[1], ">")):
        if (mk == "<" and v < edge) or (mk == ">" and v > edge):
            X.plot(edge, y_, mk, ms=2.2, color=col, clip_on=False, zorder=3, alpha=alpha)
        else:
            X.plot([v, v], [y_ - 0.17, y_ + 0.17], color=col, lw=0.5, alpha=alpha, zorder=2)
    if xl[0] < g < xl[1]:
        X.plot(g, y_, MK[key][0], ms=MK[key][1] - 0.3, color=col, mfc="white" if hollow else col, mew=0.8, zorder=4, alpha=alpha)



# ---------------------------------------------------------------- Artefact: single bases, deviance split, strata
r4 = fs.load("results/p3_posthoc_r4_marginal_and_mirror.json")
assert r4["epistemic_classification"] == "post_hoc_round4_marginal_and_mirror"
R4 = r4["cohorts"]
POOL = R4["combined_nonPCAWG_plus_POG570"]
assert (POOL["n_cg"], POOL["n_ca"], POOL["n_ct"]) == (n_cg, n_ca, n_ct)
SB = POOL["block1_single_base_marginal_and_mirror"]
KEY = {CA: "CG_vs_CA", CT: "CG_vs_CT"}


def or1(pos, base, con):
    m = SB[pos]["bases"][base][KEY[con] + "_mh"]
    assert m["jackknife_valid"]
    return m["or_mh"], m["ci95_or_mh"]


def at(pos, con):
    return SB[pos]["wc_pair_flips"][KEY[con]]["A_vs_T"]["or_mh"]


assert [round(at(p, c), 2) for p in ("pos_p2", "pos_p3") for c in (CA, CT)] == [3.21, 2.46, 2.31, 1.51]
for b in "ACGT":  # the two artefacts must agree on the single-base odds ratios they share
    for pos, ref in (("pos_p2", P2), ("pos_p3", P3)):
        for con in (CA, CT):
            assert abs(or1(pos, b, con)[0] - ref[b][KEY[con] + "_mh"]["or_mh"]) < 2e-3


def g2(coh, pair, con):
    return R4[coh]["block2_marginal_vs_pairwise_decomposition"][pair][con]["deviance_G2_decomposition"]


PKEY = "combined_nonPCAWG_plus_POG570"
for coh in R4:
    for pair in ("p2_p3", "m3_m2"):
        for con in (CA, CT):
            q_ = g2(coh, pair, con)
            assert abs(q_["G2_additive_p2_plus_p3_6df"] + q_["G2_pairwise_residual_9df"] - q_["G2_total_15df"]) < 0.02
            assert abs(q_["G2_cond_RC_even_given_add_6df"] + q_["G2_cond_RC_odd_given_add_RCE_3df"] - q_["G2_pairwise_residual_9df"]) < 0.02
FOLD = {con: g2(PKEY, "p2_p3", con)["G2_total_15df"] / g2(PKEY, "m3_m2", con)["G2_total_15df"] for con in (CA, CT)}
FOLD_COH = [g2(k, "p2_p3", con)["G2_total_15df"] / g2(k, "m3_m2", con)["G2_total_15df"] for k in R4 if k != PKEY for con in (CA, CT)]
ADD = {con: g2(PKEY, "p2_p3", con)["pct_additive_of_total"] for con in (CA, CT)}
ODDS = {(pair, con): g2(PKEY, pair, con)["pct_cond_rco_of_pairwise"] for pair in ("p2_p3", "m3_m2") for con in (CA, CT)}
assert [round(v, 1) for v in (ADD[CA], ADD[CT])] == [91.2, 87.7] and [round(FOLD[c], 1) for c in (CA, CT)] == [2.1, 2.7]
PENTA, TCN = POOL["block3_pentanucleotide_1536_check"], POOL["block4_tcn_single_base_plus2"]
gfrac = [PENTA[k]["sbs2_ct_p2_frac"]["G"] for k in ("YTCA", "RTCA")]
afrac = [PENTA[k]["sbs13_cg_p2_frac"]["A"] for k in ("YTCA", "RTCA")]
assert [round(100 * v, 1) for v in gfrac + afrac] == [35.0, 30.6, 49.8, 51.9]
tcn_q = [q3(k, con)["p_het"] for k in ("nonPCAWG_WGS", "POG570_WGS") for con in (CA, CT)]
assert max(tcn_q) < 3e-4

LEG = [
    ("", f"Panels a–e pool the two cohorts that played no part in fixing the method: external tumours and metastatic POG570 ({N_SAMPLES} whole genomes, N = {N_TOT:,} APOBEC mutations). "
     "All analyses here were added after the main tests."),
    ("a)", "Which single bases favour C>G? Odds ratio for each base against the other three, holding donor and trinucleotide fixed (log scale; bars = 95% CI, mostly hidden by the points). "
     f"Lines join strand partners (A–T, G–C): a property of the base pair alone would make them flat. At +2 the A–T line is steep: A favours C>G and T disfavours it, while G goes with C>T ({or1('pos_p2', 'G', CT)[0]:.2f}). "
     f"Upstream is not flat either, but its profile is different: −3 is weak, and at −2 it is C that favours C>G. Numbers: A vs T odds ratio."),
    ("b)", f"C>G mutations per C>A (left) or C>T (right) for each pair of bases; small numbers, the odds ratio as in a (95% CIs in Table 1); colour compares each ratio with all sites. "
     f"C>G:C>A runs from {DI['TC']['raw_cg_over_ca']:.2f} at TC to {DI['AA']['raw_cg_over_ca']:.2f} at AA ({hi_ca / lo_ca:.2f}-fold), C>G:C>T from {DI['CC']['raw_cg_over_ct']:.2f} at CC to {DI['AG']['raw_cg_over_ct']:.2f} at AG ({hi_ct / lo_ct:.2f}-fold)."),
    ("c)", f"Total evidence (deviance G² on 15 df: 6 single-base + 9 pairwise) at (+2,+3) and its mirror (−3,−2), which is {FOLD[CA]:.1f}- and {FOLD[CT]:.1f}-fold lower ({min(FOLD_COH):.1f}–{max(FOLD_COH):.1f} across cohorts)."),
    ("d)", f"What that evidence is made of. Left: single bases (grey) account for {ADD[CA]:.1f}% (C>G vs C>A) and {ADD[CT]:.1f}% (C>G vs C>T) at (+2,+3); pairs of bases add the rest. Right: the pairwise part alone, "
     f"split into RC-even (blue) and RC-odd (orange, counted after RC-even). RC-odd is {ODDS['p2_p3', CA]:.0f}% and {ODDS['p2_p3', CT]:.0f}% there, against {ODDS['m3_m2', CA]:.0f}% and {ODDS['m3_m2', CT]:.0f}% at the mirror."),
    ("e)", f"Is it one longer motif? Left: base at +2 by motif (Y = C/T, R = A/G). In YTCA and RTCA, A makes up half of C>G, while G is the commonest base for C>T. Middle: A vs T at +2 favours C>G in every motif, but far more "
     f"in TCA than in TCC or TCT. Right: γ, the pairwise effect of Fig. 3, stays high in TCT for C>G vs C>T (filled, external tumours; hollow, POG570); TCG is poorly determined. γ differs between trinucleotides (Cochran's Q, all p < 0.001)."),
    ("f)", f"Is it one tumour type? γ by organ for groups with at least 3 informative donors (K); hollow = fewer than 5; dotted lines = pooled. C>G vs C>T does not differ detectably between organs "
     f"(Cochran's Q, p = {min(q4_ct_p):.2f}–{max(q4_ct_p):.2f}), nor does C>G vs C>A in POG570 (p = {q4_pog_ca['p_het']:.2f}), the only cohort where it can be tested. Small groups could hide modest differences."),
]

cv = fs.Canvas(panel_h_mm=191, legend=LEG,
               title="Fig. 2 | Single bases at +2 and +3 bias APOBEC C>G in a strand-specific way; they explain most of the effect, which recurs across motifs and tumour types.")
fig = cv.fig
B = fs.BASES
cmap = fs.lor_cmap()
VMAX = np.log2(3.0)

# ================================================================ panel a — single-position profiles along the sequence
cv.label("a", 0, 0)
A = cv.ax(12, 11, 88, 40)
ORDER = "ATGC"  # strand partners sit next to each other
GX = {"pos_m3": 0.0, "pos_m2": 5.4, "pos_p2": 15.0, "pos_p3": 20.4}
A.set_yscale("log")
A.axvspan(GX["pos_p2"] - 0.9, GX["pos_p3"] + 3.9, color="#FBF3EC", lw=0, zorder=0)
A.axhline(1, color=C["faint"], lw=0.6, zorder=1)
for pos, x0 in GX.items():
    for con, dx in ((CA, -0.16), (CT, 0.16)):
        v = {b: or1(pos, b, con) for b in ORDER}
        for pr in ("AT", "GC"):
            A.plot([x0 + ORDER.index(b) + dx for b in pr], [v[b][0] for b in pr], color=COL[con], lw=0.9, alpha=0.55, zorder=2)
        for k, b in enumerate(ORDER):
            g, (lo, hi) = v[b]
            A.errorbar(x0 + k + dx, g, yerr=[[g - lo], [hi - g]], fmt=MK[con][0], ms=MK[con][1] + 0.2, color=COL[con], elinewidth=0.8, capsize=0.9, capthick=0.5, zorder=4)
    for k, b in enumerate(ORDER):
        A.text(x0 + k, -0.03, b, transform=A.get_xaxis_transform(), ha="center", va="top", fontsize=ANNOT_PT, fontweight="bold", color=fs.BASE[b])
    tr = A.get_xaxis_transform()
    A.text(x0 + 1.5, 1.015, f"{at(pos, CA):.2f}", transform=tr, ha="right", va="bottom", fontsize=ANNOT_PT, fontweight="bold", color=COL[CA])
    A.text(x0 + 1.5, 1.015, f"  {at(pos, CT):.2f}", transform=tr, ha="left", va="bottom", fontsize=ANNOT_PT, fontweight="bold", color=COL[CT])
    lab = {"pos_m3": "−3", "pos_m2": "−2", "pos_p2": "+2", "pos_p3": "+3"}[pos]
    A.text(x0 + 1.5, -0.125, lab, transform=tr, ha="center", va="top", fontsize=fs.AX_LABEL_PT, fontweight="bold")
A.text(-1.1, 1.015, "A vs T:", transform=A.get_xaxis_transform(), ha="left", va="bottom", fontsize=4.8, color=C["muted"])
XLIM = (-1.1, 24.4)
A.set_xlim(*XLIM)
A.set_ylim(0.45, 3.5)
A.set_yticks([0.5, 1, 2, 3])
A.set_yticklabels(["½", "1", "2", "3"])
A.yaxis.set_minor_locator(mpl.ticker.NullLocator())
A.set_xticks([])
A.spines["bottom"].set_visible(False)
A.set_ylabel("odds ratio for C>G", labelpad=2)
mmx = 88 / (XLIM[1] - XLIM[0])  # mm per data unit
T = cv.blank(12, 11 + 40 + 3.2, 88, 10)
for k, (b, off) in enumerate((("T", -1), ("C", 0), ("A/C/G/T", 1))):
    cx = (11.7 + 1.75 * off * (1 if off < 1 else 1) - XLIM[0]) * mmx
    if off == 0:
        T.add_patch(Rectangle((cx - 2.1, 0.3), 4.2, 4.2, fc=C["ink"], lw=0))
        T.text(cx, 2.4, "C", ha="center", va="center", fontsize=ANNOT_PT, color="white", fontweight="bold")
    else:
        T.add_patch(Rectangle((cx - 2.1, 0.3), 4.2, 4.2, fc="#E3E3E3", lw=0))
        T.text(cx, 2.4, "T" if off < 0 else "N", ha="center", va="center", fontsize=ANNOT_PT, color=C["muted"], fontweight="bold")
    T.text(cx, 5.3, {-1: "−1", 0: "0", 1: "+1"}[off], ha="center", va="top", fontsize=4.6, color=C["muted"])
T.text((11.7 - XLIM[0]) * mmx, 7.6, "mutated C; ±1 held fixed", ha="center", va="top", fontsize=4.6, color=C["muted"])
A.text((GX["pos_p2"] + GX["pos_p3"] + 3) / 2, 0.975, "downstream", transform=A.get_xaxis_transform(), ha="center", va="top", fontsize=SMALL_PT, color=C["muted"])
A.text((GX["pos_m3"] + GX["pos_m2"] + 3) / 2, 0.975, "upstream mirror", transform=A.get_xaxis_transform(), ha="center", va="top", fontsize=SMALL_PT, color=C["muted"])
hA = [Line2D([], [], marker="o", ls="", color=C["rc_odd"], ms=3, label="C>G vs C>A"), Line2D([], [], marker="s", ls="", color=C["ink"], ms=2.7, label="C>G vs C>T")]
fig.legend(handles=hA, loc="upper left", bbox_to_anchor=(cv.fx(8), cv.fy(0.6)), frameon=False, fontsize=SMALL_PT, handletextpad=0.2, borderaxespad=0, ncol=2, columnspacing=0.8)
A.text(-0.085, 0.90, "more\nC>G", transform=A.transAxes, ha="center", va="top", fontsize=4.6, color=C["muted"], linespacing=1.0)

# ================================================================ panel b — 16 dinucleotides
cv.label("b", 104, 0)
for c_, (key, ttl, ov, con) in enumerate((("raw_cg_over_ca", "C>G : C>A", OVERALL["ca"], "CG_vs_CA_mh"), ("raw_cg_over_ct", "C>G : C>T", OVERALL["ct"], "CG_vs_CT_mh"))):
    x0, y0, W = 110 + c_ * 36.5, 12.5, 32
    M = np.array([[DI[b2 + b3][key] for b3 in B] for b2 in B])
    H = cv.ax(x0, y0, W, W)
    H.imshow(np.log2(M / ov), cmap=cmap, vmin=-VMAX, vmax=VMAX, aspect="auto")
    nd = 1 if c_ == 0 else 2
    for i in range(4):
        for j in range(4):
            col = "white" if abs(np.log2(M[i, j] / ov)) > 0.62 * VMAX else C["ink"]
            H.text(j, i - 0.13, f"{M[i, j]:.{nd}f}", ha="center", va="center", fontsize=ANNOT_PT + 0.2, fontweight="bold", color=col)
            H.text(j, i + 0.27, f"×{DI[B[i] + B[j]][con]['or_mh']:.2f}", ha="center", va="center", fontsize=4.4, color=col)
    for i, j in ((int(np.argmax(M) // 4), int(np.argmax(M) % 4)), (int(np.argmin(M) // 4), int(np.argmin(M) % 4))):
        H.add_patch(Rectangle((j - 0.47, i - 0.47), 0.94, 0.94, fc="none", ec=C["ink"], lw=0.9, zorder=4))
    H.set_xticks(range(4)); H.set_yticks(range(4))
    H.set_xticklabels(list(B)); H.set_yticklabels(list(B) if c_ == 0 else [])
    H.xaxis.tick_top()
    for t, b in zip(H.get_xticklabels(), B):
        t.set_color(fs.BASE[b]); t.set_fontweight("bold")
    for t, b in zip(H.get_yticklabels(), B):
        t.set_color(fs.BASE[b]); t.set_fontweight("bold")
    H.tick_params(length=0, pad=1.2, labelsize=ANNOT_PT)
    for sp in H.spines.values():
        sp.set_visible(False)
    if c_ == 0:
        H.set_ylabel("base at +2", fontsize=SMALL_PT, labelpad=1)
    cv.text(x0 + W / 2, 3.2, f"{ttl}   (all sites {ov:.{nd}f})", fontsize=SMALL_PT, fontweight="bold", ha="center")
    cv.text(x0 + W / 2, 6.6, "base at +3", fontsize=SMALL_PT, ha="center")
ck = cv.ax(128, 48, 32, 1.6)
cb = mpl.colorbar.ColorbarBase(ck, cmap=cmap, norm=mpl.colors.Normalize(-VMAX, VMAX), orientation="horizontal")
cb.set_ticks([-VMAX, -1, 0, 1, VMAX])
cb.set_ticklabels(["⅓×", "½×", "all sites", "2×", "3×"])
cb.ax.tick_params(labelsize=4.6, length=1.5, pad=0.8)
cb.outline.set_linewidth(0.3)
cv.text(144, 53.4, "ratio relative to all sites", fontsize=4.6, color=C["muted"], ha="center")

# ================================================================ panel c — total deviance, (+2,+3) vs mirror
cv.label("c", 0, 68)
X = cv.ax(10, 75, 33, 37)
for i, con in enumerate((CA, CT)):
    for j, pair in enumerate(("p2_p3", "m3_m2")):
        v = g2(PKEY, pair, con)["G2_total_15df"] / 1000
        x_ = i * 2.6 + j
        X.bar(x_, v, 0.8, color=COL[con] if j == 0 else "white", ec=COL[con], lw=0.8)
        X.text(x_, v + 0.6, f"{v:.1f}", ha="center", va="bottom", fontsize=ANNOT_PT, fontweight="bold", color=COL[con])
        X.text(x_, -0.025, "(+2,+3)" if j == 0 else "(−3,−2)", transform=X.get_xaxis_transform(), ha="center", va="top", fontsize=4.6)
    X.text(i * 2.6 + 0.5, -0.10, "C>G vs C>A" if con == CA else "C>G vs C>T", transform=X.get_xaxis_transform(), ha="center", va="top", fontsize=SMALL_PT, fontweight="bold", color=COL[con])
    top = g2(PKEY, "p2_p3", con)["G2_total_15df"] / 1000 + 4.4
    X.text(i * 2.6 + 0.5, top, f"{FOLD[con]:.1f}× lower", ha="center", va="bottom", fontsize=SMALL_PT, color=C["muted"])
X.set_xlim(-0.6, 4.2)
X.set_ylim(0, 49)
X.set_xticks([])
X.set_ylabel("deviance G² (thousands)", labelpad=2)

# ================================================================ panel d — deviance split
cv.label("d", 50, 68)
Da, Db = cv.ax(84, 75, 43, 37), cv.ax(142, 75, 32, 37)
RD, y = [], 0.0
for con in (CA, CT):
    for pair, coh, lab in (("p2_p3", PKEY, "(+2,+3), pooled"), ("p2_p3", "PCAWG_val_dev", "PCAWG held-out"), ("p2_p3", "nonPCAWG_WGS", "External tumours"),
                           ("p2_p3", "POG570_WGS", "POG570"), ("m3_m2", PKEY, "(−3,−2), pooled")):
        RD.append((con, pair, coh, lab, y)); y -= 1.0
    y -= 0.7
for con, pair, coh, lab, y_ in RD:
    q_ = g2(coh, pair, con)
    main = coh == PKEY
    h_, al = (0.78, 1.0) if main else (0.56, 0.6)
    add = 100 * q_["G2_additive_p2_plus_p3_6df"] / q_["G2_total_15df"]
    tot, pw = q_["G2_total_15df"], q_["G2_pairwise_residual_9df"]
    ev, od = 100 * q_["G2_cond_RC_even_given_add_6df"] / tot, 100 * q_["G2_cond_RC_odd_given_add_RCE_3df"] / tot
    Da.barh(y_, add, h_, color="#C9C9C9", alpha=al, lw=0)
    Da.barh(y_, ev, h_, left=add, color=C["rc_even"], alpha=al, lw=0)
    Da.barh(y_, od, h_, left=add + ev, color=C["rc_odd"], alpha=al, lw=0)
    Da.text(2, y_, f"{add:.1f}%", ha="left", va="center", fontsize=SMALL_PT if main else 4.6, fontweight="bold" if main else "normal")
    if main:
        a1, a2 = q_["pct_p2_of_total"], q_["pct_p3_of_total"]
        n1, n2 = ("+2", "+3") if pair == "p2_p3" else ("−3", "−2")
        Da.text(add - 1.5, y_, f"{n1} alone {a1:.0f} · {n2} alone {a2:.0f}", ha="right", va="center", fontsize=4.4, color=C["muted"])
    Db.barh(y_, 100 * ev * tot / 100 / pw, h_, color=C["rc_even"], alpha=al, lw=0)
    Db.barh(y_, 100 * od * tot / 100 / pw, h_, left=ev * tot / pw, color=C["rc_odd"], alpha=al, lw=0)
    Db.text(101.5, y_, f"{q_['pct_cond_rco_of_pairwise']:.0f}%", ha="left", va="center", fontsize=SMALL_PT if main else 4.6, fontweight="bold" if main else "normal", color=C["rc_odd"])
    Da.text(-0.03, y_, lab, transform=Da.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT if main else 4.7, color=C["ink"] if main else C["muted"])
for con in (CA, CT):
    ym = np.mean([r[4] for r in RD if r[0] == con])
    Da.text(-0.64, ym, "C>G vs C>A" if con == CA else "C>G vs C>T", transform=Da.get_yaxis_transform(), ha="center", va="center", rotation=90, fontsize=SMALL_PT, fontweight="bold", color=COL[con])
for X, t in ((Da, "% of all evidence (15 df)"), (Db, "% of the pairwise part (9 df)")):
    X.set_xlim(0, 100)
    X.set_ylim(RD[-1][4] - 0.6, 0.6)
    X.set_yticks([])
    X.spines["left"].set_visible(False)
    X.set_xticks([0, 50, 100])
    X.set_xlabel(t, labelpad=1.5)
cv.text(134.5, 93.5, "pairwise\npart only", fontsize=4.6, color=C["muted"], ha="center", va="center", linespacing=1.0)
cv.text(134.5, 88.0, "→", fontsize=7, color=C["muted"], ha="center", va="center")
hD = [Rectangle((0, 0), 1, 1, color="#C9C9C9", label="single bases (6 df)"), Rectangle((0, 0), 1, 1, color=C["rc_even"], label="pairwise RC-even (6 df)"),
      Rectangle((0, 0), 1, 1, color=C["rc_odd"], label="pairwise RC-odd (3 df)")]
fig.legend(handles=hD, loc="upper left", bbox_to_anchor=(cv.fx(84), cv.fy(69.5)), frameon=False, fontsize=SMALL_PT, ncol=3, handlelength=0.9, handleheight=0.8,
           columnspacing=0.9, handletextpad=0.4, borderaxespad=0)

# ================================================================ panel e — motifs and trinucleotides
cv.label("e", 0, 122)
E1 = cv.ax(17, 133, 30, 49)
y = 0.0
for m in ("YTCA", "RTCA", "YTCT", "RTCT"):
    y0_ = y
    for lab, k in (("C>G", "sbs13_cg_p2_frac"), ("C>A", "sbs13_ca_p2_frac"), ("C>T", "sbs2_ct_p2_frac")):
        left = 0.0
        for b in "ATGC":
            w = 100 * PENTA[m][k][b]
            E1.barh(y, w, 0.84, left=left, color=fs.BASE[b], lw=0, alpha=0.9)
            show = (b == "A" and lab != "C>A") or (b == "G" and lab == "C>T")
            if show:
                E1.text(left + w / 2, y, f"{w:.0f}", ha="center", va="center", fontsize=4.6, color="white", fontweight="bold")
            left += w
        E1.text(-0.03, y, lab, transform=E1.get_yaxis_transform(), ha="right", va="center", fontsize=4.7)
        y -= 1.0
    E1.text(-0.25, (y0_ + y + 1) / 2, m, transform=E1.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT, fontweight="bold")
    y -= 0.6
E1.set_xlim(0, 100); E1.set_ylim(y + 1.1, 0.55)
E1.set_yticks([]); E1.spines["left"].set_visible(False)
E1.set_xticks([0, 50, 100])
E1.set_xlabel("% of mutations by base at +2", labelpad=1.5)
cv.text(32, 128.6, "base at +2", fontsize=SMALL_PT, fontweight="bold", ha="center", va="center")
for k, b in enumerate("ATGC"):
    cv.text(20.5 + k * 7.6, 131.3, b, fontsize=ANNOT_PT, fontweight="bold", color=fs.BASE[b], ha="center", va="center")

E2, E3 = cv.ax(60, 133, 26, 49), cv.ax(91, 159, 17, 23)
E2.set_xscale("log")
E2.axvline(1, color=C["faint"], lw=0.6)
RE, y = [], 0.0
for grp in (("YTCA", "RTCA", "YTCT", "RTCT"), ("TCA", "TCG", "TCC", "TCT")):
    for m in grp:
        RE.append((m, y)); y -= 1.0
    y -= 0.75
for m, y_ in RE:
    src = PENTA if len(m) == 4 else TCN
    for con, dy in ((CA, 0.15), (CT, -0.15)):
        z = src[m]["A_vs_T"][KEY[con]]
        assert z["jackknife_valid"]
        lo, hi = z["ci95_or_mh"]
        E2.errorbar(z["or_mh"], y_ + dy, xerr=[[z["or_mh"] - lo], [hi - z["or_mh"]]], fmt=MK[con][0], ms=MK[con][1], color=COL[con], elinewidth=0.9, capsize=1.0, capthick=0.5)
    E2.text(-0.05, y_, m, transform=E2.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT, fontweight="bold")
YE = (RE[-1][1] - 0.6, 0.6)
E2.set_xlim(0.9, 6.5); E2.set_ylim(*YE)
E2.set_yticks([]); E2.spines["left"].set_visible(False)
E2.set_xticks([1, 2, 3, 5]); E2.set_xticklabels(["1", "2", "3", "5"])
E2.xaxis.set_minor_locator(mpl.ticker.NullLocator())
E2.set_xlabel("odds ratio, A vs T at +2", labelpad=1.5)
E2.set_title("A vs T at +2", fontsize=SMALL_PT, fontweight="bold", pad=2)
# gamma by trinucleotide, aligned row by row with the lower half of the middle plot
tri_rows = [(m, y_) for m, y_ in RE if len(m) == 3]
lo_y, hi_y = YE[0], tri_rows[0][1] + 0.6
frac = (hi_y - lo_y) / (YE[1] - YE[0])
E3.set_position([cv.fx(91), cv.fy(133 + 49), 17 / cv.w, 49 * frac / cv.h])
E3.axvline(0, color=C["faint"], lw=0.6)
for m, y_ in tri_rows:
    for k, (coh, hollow) in enumerate((("nonPCAWG_WGS", False), ("POG570_WGS", True))):
        for con, d0 in ((CA, 0.30), (CT, -0.10)):
            s_ = strata(coh, con)[m]
            clipped_bar(E3, s_["gamma_hat"], *s_["ci95_t"], y_ + d0 - 0.19 * k, (-0.4, 1.5), con, hollow=hollow)
E3.set_xlim(-0.4, 1.5); E3.set_ylim(lo_y, hi_y)
E3.set_yticks([]); E3.spines["left"].set_visible(False)
E3.set_xticks([0, 1]); E3.set_xlabel("γ (pairwise)", labelpad=1.5)
ytop = 133 + 49 * (1 - frac)
cv.text(99.5, ytop - 1.2, "pairwise effect γ", fontsize=SMALL_PT, fontweight="bold", ha="center", va="bottom")
hE = [Line2D([], [], marker="o", ls="", color=C["rc_odd"], ms=3, label="C>G vs C>A"), Line2D([], [], marker="s", ls="", color=C["ink"], ms=2.7, label="C>G vs C>T"),
      Line2D([], [], marker="s", ls="", color=C["ink"], mfc="white", ms=2.7, label="hollow: POG570")]
fig.legend(handles=hE, loc="upper left", bbox_to_anchor=(cv.fx(90), cv.fy(134)), frameon=False, fontsize=SMALL_PT, handletextpad=0.2, borderaxespad=0, ncol=1, labelspacing=0.4)
XLc = None

# ================================================================ panel f — tumour-type strata
cv.label("f", 113, 122)
ORG = {"Head_and_Neck": "Head and neck", "Other": "Other tumours"}
XLd = (0.0, 1.45)
D = cv.ax(142, 133, 23, 49)
rows_d, y = [], 0.0
for key, lab in COHORTS:
    qt = q4(key, CT)
    og_t, og_a = organs(key, CT), organs(key, CA)
    names = sorted((o for o, v in og_t.items() if v["K_inf"] >= 3 and v.get("gamma_hat") is not None), key=lambda o: -og_t[o]["K_inf"])
    assert qt["k_strata"] == len(names) and all(o in names for o, v in og_a.items() if v["K_inf"] >= 3)
    rows_d.append(("head", lab, (key, qt, names), y)); y -= 1.0
    for o in names:
        rows_d.append(("row", ORG.get(o, o), (og_a[o], og_t[o]), y)); y -= 1.0
    y -= 0.4
YD = (y + 0.65, 0.7)
D.axvline(0, color=C["faint"], lw=0.6)
n_rows_d = 0
for kind, lab, ref, y_ in rows_d:
    tr = D.get_yaxis_transform()
    if kind == "head":
        key, qt, names = ref
        D.text(-1.27, y_, lab, transform=tr, ha="left", va="center", fontsize=SMALL_PT, fontweight="bold")
        note = f"Q = {qt['Q']:.2f}, p = {qt['p_het']:.2f}"
        D.text(1.42, y_, note, transform=tr, ha="right", va="center", fontsize=4.6, color=C["ink"])
        y_lo = y_ - len(names) - 0.45
        D.plot([qt["gamma_fixed_eff"]] * 2, [y_ - 0.55, y_lo], color=C["ink"], lw=0.5, ls=(0, (1, 1.2)), zorder=1)
        qa = q4(key, CA)
        if qa.get("Q") is not None:
            D.plot([qa["gamma_fixed_eff"]] * 2, [y_ - 0.55, y_lo], color=C["rc_odd"], lw=0.5, ls=(0, (1, 1.2)), zorder=1)
        continue
    n_rows_d += 1
    a_, t_ = ref
    has_a = a_["K_inf"] >= 3 and a_.get("gamma_hat") is not None
    if has_a:
        clipped_bar(D, a_["gamma_hat"], *a_["ci95_t"], y_ + 0.2, XLd, CA, hollow=a_["K_inf"] < 5)
    clipped_bar(D, t_["gamma_hat"], *t_["ci95_t"], y_ - (0.2 if has_a else 0.0), XLd, CT, hollow=t_["K_inf"] < 5)
    D.text(-0.06, y_, lab, transform=tr, ha="right", va="center", fontsize=4.8)
    D.text(1.04, y_, f"{a_['K_inf'] if has_a else '–'} / {t_['K_inf']}", transform=tr, ha="left", va="center", fontsize=4.6, color=C["muted"])
assert n_rows_d == 20
D.text(1.04, 0.75, "K", transform=D.get_yaxis_transform(), ha="left", va="bottom", fontsize=4.6, color=C["muted"], style="italic")
D.set_xlim(*XLd)
D.set_ylim(*YD)
D.set_yticks([])
D.spines["left"].set_visible(False)
D.set_xticks([0, 0.5, 1.0])
D.set_xticklabels(["0", "0.5", "1"])
D.set_xlabel("γ within one organ group")
fig.legend(handles=hA, loc="upper left", bbox_to_anchor=(cv.fx(119), cv.fy(122.6)), frameon=False, fontsize=SMALL_PT, handletextpad=0.2, borderaxespad=0, ncol=2, columnspacing=0.8)

cv.save("fig2_effect_sizes")
