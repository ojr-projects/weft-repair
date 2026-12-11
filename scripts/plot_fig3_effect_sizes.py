"""Figure 3 — Plain-language (+2,+3) effect sizes, trinucleotide homogeneity and tumour-type
stability of the two co-primary APOBEC C>G contrasts. Deterministic; reads only committed artefacts.

Inputs
  results/p3_posthoc_r3_stratification.json   (post hoc: 16-dinucleotide raw ratios and Mantel–Haenszel
                                               odds ratios, TCN strata, organ-group strata, Cochran's Q)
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

LEG = [
    ("", f"What the (+2,+3) effect means in plain counts, and whether it depends on the neighbouring base or the tumour type. Panels a and b pool the two cohorts that played no part in "
     f"fixing the method: external tumours and metastatic POG570 ({N_SAMPLES} whole genomes, N = {N_TOT:,} APOBEC mutations). All analyses here were added after the main tests."),
    ("a)", f"How many C>G mutations there are for each C>A (top) or C>T (bottom), for every pair of bases at +2 (rows) and +3 (columns). Colour compares each cell with the ratio over all sites "
     f"({OVERALL['ca']:.1f} and {OVERALL['ct']:.2f}); purple = more C>G. The strips give the same ratio for one base at a time. C>G:C>A runs from {DI['TC']['raw_cg_over_ca']:.2f} at TC to {DI['AA']['raw_cg_over_ca']:.2f} at AA ({fold_ca:.1f}-fold); "
     f"C>G:C>T from {DI['CC']['raw_cg_over_ct']:.2f} at CC to {DI['AG']['raw_cg_over_ct']:.2f} at AG ({fold_ct:.1f}-fold)."),
    ("b)", f"The same comparison as odds ratios that hold donor and trinucleotide fixed (Mantel–Haenszel; each dinucleotide or base against all the others; bars = 95% CI, the wider of two standard errors; log scale). "
     f"Odds ratios span {or_ca[0]:.3f}–{or_ca[1]:.3f} for C>G vs C>A (orange) and {or_ct[0]:.3f}–{or_ct[1]:.3f} for C>G vs C>T (black). Rows are ordered by the C>G vs C>A odds ratio; numbers on the right are the raw ratios from a. "
     "Much of the gradient comes from single bases: A at +2, and A or G at +3, favour C>G. These odds ratios therefore include single-base effects, which γ (Fig. 2) removes."),
    ("c)", f"Is it one longer motif? γ estimated separately for each base at +1 (TCA, TCT, TCC, TCG) in each cohort; K = informative donors or samples; bars = 95% CI, arrows = interval runs off the axis, hollow = fewer than 5. "
     f"TCA and TCT, the usual APOBEC targets, are clearly positive in every cohort for both comparisons. TCC is weaker, and TCG, which is rare and lies next to a CpG, is weak or undetermined (K = {min(tcg_k)}–{max(tcg_k)} for C>G vs C>T). "
     "Below: Cochran's Q test of whether the four estimates agree; they differ in the external and POG570 cohorts, so the size of the effect depends on +1 although its direction does not."),
    ("d)", f"Is it one tumour type? γ by organ for groups with at least 3 informative donors (K, right). Short vertical lines: pooled estimate for each cohort. C>G vs C>T does not differ detectably between organs in any cohort "
     f"(Cochran's Q, p = {min(q4_ct_p):.2f}–{max(q4_ct_p):.2f}). For C>G vs C>A, informative donors are mostly breast except in POG570, where four organs agree (Q = {q4_pog_ca['Q']:.2f}, p = {q4_pog_ca['p_het']:.2f}). "
     "Groups with few donors have wide intervals, so modest differences cannot be excluded."),
]

cv = fs.Canvas(panel_h_mm=187, legend=LEG,
               title="Fig. 3 | The (+2,+3) effect in plain numbers: a five-fold range in C>G:C>A, present across TCA and TCT sites and across tumour types.")
fig = cv.fig
B = fs.BASES
cmap = fs.lor_cmap()
VMAX = np.log2(3.0)

# ================================================================ panel a — raw-ratio heatmaps with single-base strips
cv.label("a", 0, 0)
for r_, (key, ttl, ov) in enumerate((("raw_cg_over_ca", "C>G : C>A", OVERALL["ca"]), ("raw_cg_over_ct", "C>G : C>T", OVERALL["ct"]))):
    y0 = 11 + r_ * 47
    con = "CG_vs_CA_mh" if r_ == 0 else "CG_vs_CT_mh"
    M = np.array([[DI[b2 + b3][key] for b3 in B] for b2 in B])
    H = cv.ax(15, y0, 30, 30)
    H.imshow(np.log2(M / ov), cmap=cmap, vmin=-VMAX, vmax=VMAX, aspect="auto")
    nd = 1 if r_ == 0 else 2
    for i in range(4):
        for j in range(4):
            H.text(j, i, f"{M[i, j]:.{nd}f}", ha="center", va="center", fontsize=ANNOT_PT,
                   color="white" if abs(np.log2(M[i, j] / ov)) > 0.62 * VMAX else C["ink"])
    ext = [(int(np.argmax(M) // 4), int(np.argmax(M) % 4)), (int(np.argmin(M) // 4), int(np.argmin(M) % 4))]
    for i, j in ext:
        H.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, fc="none", ec=C["ink"], lw=0.9, zorder=4))
    H.set_xticks(range(4)); H.set_yticks(range(4))
    H.set_xticklabels(list(B)); H.set_yticklabels(list(B))
    H.xaxis.tick_top()
    for t, b in zip(H.get_xticklabels(), B):
        t.set_color(fs.BASE[b]); t.set_fontweight("bold")
    for t, b in zip(H.get_yticklabels(), B):
        t.set_color(fs.BASE[b]); t.set_fontweight("bold")
    H.tick_params(length=0, pad=1.2, labelsize=ANNOT_PT)
    for sp in H.spines.values():
        sp.set_visible(False)
    H.set_ylabel("base at +2", fontsize=SMALL_PT, labelpad=1.5)
    cv.text(30, y0 - 7.6, f"{ttl}   (all sites {ov:.{nd}f})", fontsize=SMALL_PT, fontweight="bold", ha="center")
    cv.text(30, y0 - 4.6, "base at +3", fontsize=SMALL_PT, ha="center")
    # single-base strips: +2 marginal on the right, +3 marginal below
    m2 = np.array([[P2[b][con]["ratio_b_over_a"]] for b in B])
    m3 = np.array([[P3[b][con]["ratio_b_over_a"] for b in B]])
    for arr, rect in ((m2, (47, y0, 7.5, 30)), (m3, (15, y0 + 32, 30, 5.5))):
        S = cv.ax(*rect)
        S.imshow(np.log2(arr / ov), cmap=cmap, vmin=-VMAX, vmax=VMAX, aspect="auto")
        for (i, j), v in np.ndenumerate(arr):
            S.text(j, i, f"{v:.{nd}f}", ha="center", va="center", fontsize=SMALL_PT,
                   color="white" if abs(np.log2(v / ov)) > 0.62 * VMAX else C["ink"])
        S.set_xticks([]); S.set_yticks([])
        for sp in S.spines.values():
            sp.set_edgecolor(C["faint"]); sp.set_linewidth(0.4); sp.set_visible(True)
    cv.text(50.75, y0 - 3.4, "+2\nalone", fontsize=4.6, color=C["muted"], ha="center", va="center", linespacing=1.0)
    cv.text(47, y0 + 34.75, "+3 alone", fontsize=4.6, color=C["muted"], ha="left", va="center")
ck = cv.ax(15, 97, 30, 1.6)
cb = mpl.colorbar.ColorbarBase(ck, cmap=cmap, norm=mpl.colors.Normalize(-VMAX, VMAX), orientation="horizontal")
cb.set_ticks([-VMAX, -1, 0, 1, VMAX])
cb.set_ticklabels(["⅓×", "½×", "all sites", "2×", "3×"])
cb.ax.tick_params(labelsize=4.6, length=1.5, pad=0.8)
cb.outline.set_linewidth(0.3)

# ================================================================ panel b — Mantel–Haenszel odds-ratio forest
cv.label("b", 62, 0)
order = sorted(DI, key=lambda d: -DI[d]["CG_vs_CA_mh"]["or_mh"])
assert order[0] == "AA" and order[-1] == "TC"
ROWS = [("di", d, DI[d]) for d in order] + [("gap", "Base at +2 alone", None)] + [("p2", b, P2[b]) for b in "AGCT"] + \
       [("gap", "Base at +3 alone", None)] + [("p3", b, P3[b]) for b in "AGCT"]
ys, y = [], 0.0
for kind, *_ in ROWS:
    if kind == "gap":
        y -= 0.45
    ys.append(y)
    y -= 1.0
YB = (y + 0.45, 0.7)
AXB = {}
for c_, (con, key, ttl, xl) in enumerate((("CG_vs_CA_mh", CA, "C>G vs C>A", (0.28, 5.0)), ("CG_vs_CT_mh", CT, "C>G vs C>T", (0.28, 5.0)))):
    X = cv.ax(79 + c_ * 51, 11, 37, 84)
    AXB[key] = X
    X.set_xscale("log")
    X.axvline(1, color=C["faint"], lw=0.6)
    for (kind, lab, d), y_ in zip(ROWS, ys):
        if kind == "gap":
            continue
        m = d[con]
        lo, hi = m["ci95_or_mh"]
        assert xl[0] < lo and hi < xl[1]
        X.errorbar(m["or_mh"], y_, xerr=[[m["or_mh"] - lo], [hi - m["or_mh"]]], fmt=MK[key][0], ms=MK[key][1], color=COL[key], elinewidth=0.9,
                   capsize=1.0, capthick=0.5, mfc=COL[key] if kind == "di" else "white", mew=0.8)
        nd = 1 if c_ == 0 else 2
        X.text(1.03, y_, f"{m['ratio_b_over_a']:.{nd}f}", transform=X.get_yaxis_transform(), ha="left", va="center", fontsize=4.8, color=C["muted"])
    X.set_xlim(*xl)
    X.set_ylim(*YB)
    X.set_yticks([])
    X.spines["left"].set_visible(False)
    X.set_xticks([0.33, 0.5, 1, 2, 4])
    X.set_xticklabels(["⅓", "½", "1", "2", "4"])
    X.xaxis.set_minor_locator(mpl.ticker.NullLocator())
    X.set_xlabel("odds ratio (Mantel–Haenszel)")
    X.set_title(ttl, fontsize=SMALL_PT, fontweight="bold", color=COL[key], pad=3)
    X.text(1.03, 0.75, "raw\nratio", transform=X.get_yaxis_transform(), ha="left", va="bottom", fontsize=4.6, color=C["muted"], linespacing=1.0)
    X.text(0.02, 0.012, "more C>A" if c_ == 0 else "more C>T", transform=X.transAxes, ha="left", va="bottom", fontsize=4.6, color=C["muted"])
    X.text(0.98, 0.012, "more C>G", transform=X.transAxes, ha="right", va="bottom", fontsize=4.6, color=C["muted"])
X0 = AXB[CA]
for (kind, lab, d), y_ in zip(ROWS, ys):
    tr = X0.get_yaxis_transform()
    if kind == "gap":
        X0.text(-0.44, y_ + 0.15, lab, transform=tr, ha="left", va="center", fontsize=4.8, color=C["muted"], style="italic")
    elif kind == "di":
        X0.text(-0.115, y_, lab[0], transform=tr, ha="center", va="center", fontsize=SMALL_PT, fontweight="bold", color=fs.BASE[lab[0]])
        X0.text(-0.06, y_, lab[1], transform=tr, ha="center", va="center", fontsize=SMALL_PT, fontweight="bold", color=fs.BASE[lab[1]])
    else:
        X0.text(-0.115 if kind == "p2" else -0.06, y_, lab, transform=tr, ha="center", va="center", fontsize=SMALL_PT, fontweight="bold", color=fs.BASE[lab])
        X0.text(-0.06 if kind == "p2" else -0.115, y_, "·", transform=tr, ha="center", va="center", fontsize=SMALL_PT, color=C["muted"])
X0.text(-0.0875, 0.75, "+2 +3", transform=X0.get_yaxis_transform(), ha="center", va="bottom", fontsize=4.6, color=C["muted"])
X0.text(-0.44, ys[0] + 0.0, "16 pairs", transform=X0.get_yaxis_transform(), ha="left", va="center", fontsize=4.8, color=C["muted"], style="italic")

# ================================================================ panel c — TCN strata
cv.label("c", 0, 106)
TRI = ["TCA", "TCT", "TCC", "TCG"]
XLc = (-0.55, 1.65)
rows_c, y = [], 0.0
for t in TRI:
    rows_c.append(("head", t, None, y)); y -= 1.0
    for key, lab in COHORTS:
        rows_c.append(("row", lab, (key, t), y)); y -= 1.0
    y -= 0.35
YC = (y + 0.6, 0.7)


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


AXC = {}
for c_, key_con in enumerate((CA, CT)):
    X = cv.ax(27 + c_ * 33, 116, 24, 56)
    AXC[key_con] = X
    X.axvline(0, color=C["faint"], lw=0.6)
    for kind, lab, ref, y_ in rows_c:
        if kind == "head":
            continue
        s_ = strata(ref[0], key_con)[ref[1]]
        if s_.get("gamma_hat") is None:
            X.text(0.5, y_, "too few", transform=X.get_yaxis_transform(), ha="center", va="center", fontsize=4.4, color=C["muted"])
        else:
            weak = s_["K_inf"] < 5
            clipped_bar(X, s_["gamma_hat"], *s_["ci95_t"], y_, XLc, key_con, hollow=weak)
        X.text(1.08, y_, str(s_["K_inf"]), transform=X.get_yaxis_transform(), ha="left", va="center", fontsize=4.6, color=C["muted"])
    X.set_xlim(*XLc)
    X.set_ylim(*YC)
    X.set_yticks([])
    X.spines["left"].set_visible(False)
    X.set_xticks([0, 0.5, 1.0, 1.5])
    X.set_xticklabels(["0", "0.5", "1", "1.5"])
    X.set_xlabel("γ within one +1 base")
    X.set_title("C>G vs C>A" if key_con == CA else "C>G vs C>T", fontsize=SMALL_PT, fontweight="bold", color=COL[key_con], pad=3)
    X.text(1.08, 0.75, "K", transform=X.get_yaxis_transform(), ha="left", va="bottom", fontsize=4.6, color=C["muted"], style="italic")
for kind, lab, ref, y_ in rows_c:
    tr = AXC[CA].get_yaxis_transform()
    if kind == "head":
        AXC[CA].text(-1.07, y_, lab[:2], transform=tr, ha="left", va="center", fontsize=SMALL_PT, fontweight="bold")
        AXC[CA].text(-0.945, y_, lab[2], transform=tr, ha="left", va="center", fontsize=SMALL_PT, fontweight="bold", color=fs.BASE[lab[2]])
        AXC[CA].text(-0.87, y_, {"TCA": "usual target", "TCT": "usual target", "TCC": "", "TCG": "rare; next to CpG"}[lab], transform=tr, ha="left", va="center",
                     fontsize=4.6, color=C["muted"])
    else:
        AXC[CA].text(-0.07, y_, lab, transform=tr, ha="right", va="center", fontsize=4.8, color=C["ink"])
# Cochran's Q across the four +1 strata, per cohort and contrast
cv.text(2, 180.6, "Do the four agree?", fontsize=4.8, color=C["muted"])
cv.text(2, 183.0, "Cochran's Q, p:", fontsize=4.8, color=C["muted"])
qtxt = []
for key, lab in COHORTS:
    a_, t_ = q3(key, CA), q3(key, CT)
    assert a_["df"] == a_["k_strata"] - 1 and t_["df"] == t_["k_strata"] - 1
    qtxt.append((lab.replace("PCAWG development", "development").replace("PCAWG held-out", "held-out").replace("External tumours", "external"), a_["p_het"], t_["p_het"]))
for c_, key_con in enumerate((CA, CT)):
    xc = 27 + c_ * 33 + 12
    cv.text(xc, 180.6, " · ".join(f"{lab} {fs.fmt_p(p[c_])}" for lab, *p in qtxt[:2]), ha="center", fontsize=4.6, color=C["muted"])
    cv.text(xc, 183.0, " · ".join(f"{lab} {fs.fmt_p(p[c_])}" for lab, *p in qtxt[2:]), ha="center", fontsize=4.6, color=C["muted"])

# ================================================================ panel d — tumour-type strata
cv.label("d", 93, 106)
ORG = {"Head_and_Neck": "Head and neck", "Other": "Other tumours"}
XLd = (0.0, 1.45)
D = cv.ax(133, 116, 30, 60)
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
h = [Line2D([], [], marker="o", ls="", color=C["rc_odd"], ms=3, label="C>G vs C>A"),
     Line2D([], [], marker="s", ls="", color=C["ink"], ms=2.7, label="C>G vs C>T"),
     Line2D([], [], marker="s", ls="", color=C["ink"], mfc="white", ms=2.7, label="fewer than 5 informative")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(cv.fx(101), cv.fy(106.3)), frameon=False, fontsize=SMALL_PT,
           handletextpad=0.2, borderaxespad=0, ncol=3, columnspacing=0.8)

cv.save("fig3_effect_sizes")
