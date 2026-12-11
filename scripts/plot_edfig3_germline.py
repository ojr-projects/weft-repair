"""Extended Data Figure 3 — Separate germline and de novo observations: mirrored rate contrasts per degree of freedom,
the random-subspace null for the DNA-shape model, the inverted outcome geometry, and what drives the
(-5,-4) RC-even excess.  Deterministic; reads only committed artefacts.

Inputs
  results/p3_posthoc_r2_diagnostics.json          (post hoc: mirrored pairs, Haar null, 16 cells, homopolymers)
  results/p3_posthoc_ytca_and_tcr.json            (post hoc: chr20 transcribed / non-transcribed / intergenic subsets)
  results/v03_dev_dryrun_confirmatory.json        (1000G chr22, DEV)
  results/v03_val_dev_confirmatory.json           (1000G chr18, VAL_DEV)
  results/v04_vault_final_confirmatory.json       (1000G chr20, VAULT_FINAL)
  results/p3a_germline_dnm_hgdp_confirmatory.json (deCODE 2025, CEPH 2019, HGDP chr21)
"""
from __future__ import annotations

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import figstyle as fs
from figstyle import ANNOT_PT, C, SMALL_PT

dev = fs.load("results/v03_dev_dryrun_confirmatory.json")["family2_1000g_germline"]
val = fs.load("results/v03_val_dev_confirmatory.json")["family2_1000g_germline"]
vf = fs.load("results/v04_vault_final_confirmatory.json")["family2_1000g_chr20"]
p3a = fs.load("results/p3a_germline_dnm_hgdp_confirmatory.json")
dec = p3a["family_p3a_1_decode_2025"]
ceph = p3a["family_p3a_2_ceph_2019"]
hgdp = p3a["family_p3a_3_hgdp_929_chr21"]
hgdp_s = hgdp["secondary"]["singleton_AC1"]
assert dev["chrom"] == "chr22" and val["chrom"] == "chr18" and vf["chrom"] == "chr20"


def passes(fam, key):
    pa = fam.get("family_pass_at_005") or fam.get("family2_pass_at_005") or {}
    return pa.get(key)


# cohort rows: (label, sublabel, family dict, pass dict, kind)
COH = [
    ("1000G chr22", "development", dev, None, "pop"),
    ("1000G chr18", "held-out", val, None, "pop"),
    ("1000G chr20", "independent test", vf, vf["family2_pass_at_005"], "pop"),
    ("deCODE 2025", "trio de novo", dec, dec["family_pass_at_005"], "dnm"),
    ("HGDP chr21", "929 genomes", hgdp, hgdp["family_pass_at_005"], "pop"),
    ("CEPH 2019", "3-gen de novo", ceph, ceph["family_pass_at_005"], "dnm"),
]
N = {lab: fam["n_pass_noncpg_snvs"] for lab, _, fam, _, _ in COH}

par = dec["secondary"]
mvf = par["mother_vs_father_dd_vcn_2_3"]
p_dd_cg = mvf["CG_vs_CT"]["p_T9_dd"]
p_dd_ca = mvf["CA_vs_CT"]["p_T9_dd"]
ceph_tv = ceph["secondary"]["pooled_transversion_vcn"]["tv_vs_ct"]["Z_odd_cond_rc_even6_sand"]


r2 = fs.load("results/p3_posthoc_r2_diagnostics.json")
g20, gd, gh = r2["germline_1000G_chr20"], r2["germline_deCODE_and_HGDP"]["deCODE_2025"], r2["germline_deCODE_and_HGDP"]["HGDP_chr21"]
GER = [("1000G chr20", "unpolarised population variants", g20), ("deCODE 2025", "de novo mutations", gd), ("HGDP chr21", "unpolarised population variants", gh)]
KPAIR = ["(-5,-4)", "(-3,-2)", "(2,3)", "(4,5)"]
PLAB = ["(−5,−4)", "(−3,−2)", "(+2,+3)", "(+4,+5)"]
XP = np.array([0, 1, 2.35, 3.35])


def eo(v):
    return v["cond_rce_given_rco"]["T_cond_sand_per_df"], v["cond_rco_given_rce"]["T_cond_sand_per_df"]


HAAR = [(n, g["block2_haar_and_16cell_m5m4"]) for n, _, g in GER]
hp_up, hp_dn = g20["homopolymer_excluded_rate_m5m4"], g20["homopolymer_excluded_rate_p4p5"]
R20 = g20["rate_mirrored_2x2"]["pairs"]
assert all(eo(g["rate_mirrored_2x2"]["pairs"]["(-3,-2)"])[0] / eo(g["rate_mirrored_2x2"]["pairs"]["(-3,-2)"])[1] < 0.36 for *_, g in GER)
at_z = [next(c["Z_cell_sand"] for c in b["cells_16_sorted_by_abs_Z"] if c["dinuc"] == "AT") for _, b in HAAR]
VP = g20["outcome_mirrored_2x2_VCN"]
tcr20 = next(v for k, v in fs.load("results/p3_posthoc_ytca_and_tcr.json")["analysis_B_TCR_conditional_delta_gamma"].items()
             if "VCN_CG_vs_CT" in v)

eo32 = sorted(eo(g["rate_mirrored_2x2"]["pairs"]["(-3,-2)"])[0] / eo(g["rate_mirrored_2x2"]["pairs"]["(-3,-2)"])[1] for *_, g in GER)
eo32 = (eo32[0], eo32[-1])
zts = tuple(tcr20[k]["TS"]["Z_sand"] for k in ("VCN_CG_vs_CT", "VCN_CA_vs_CT"))
znts = tuple(tcr20[k]["NTS"]["Z_sand"] for k in ("VCN_CG_vs_CT", "VCN_CA_vs_CT"))
hp_flip = (eo(R20["(-5,-4)"])[0] / eo(R20["(-5,-4)"])[1], eo(hp_up)[0] / eo(hp_up)[1])
assert [round(v, 2) for v in zts] == [4.28, 3.35] and [round(v, 2) for v in znts] == [1.5, 1.83], (zts, znts)
assert [round(v, 2) for v in hp_flip] == [2.47, 0.62], hp_flip
assert [round(v, 2) for v in eo32] == [0.16, 0.35], eo32

LEG = [
    ("", "Boundary checks. Germline and de novo mutations are a separate case: they come from many processes, so these panels do not test APOBEC. They mark the limits of what strand parity can tell us. "
     "All tests in a, b, d and e are post hoc."),
    ("a)", f"Where mutations occur, compared with matched sites nearby. Bars as in Fig. 3a (χ² per degree of freedom; blue RC-even, orange RC-odd; numbers are even/odd ratios; axes differ). "
     f"The mirror pairs rule out a simple 'upstream even, downstream odd' rule: RC-odd dominates upstream at (−3,−2) in all three datasets (even/odd {eo32[0]:.2f}–{eo32[1]:.2f}; unexplained), and RC-even leads downstream at (+2,+3)."),
    ("b)", "Is the (−5,−4) RC-even signal specific to DNA shape (stacking energy ΔG, Roll, Twist)? Those 3 numbers capture a share of the signal (diamonds), but so do 3 random directions: grey bars = mean ± s.d. of "
     f"10,000 random draws, ticks = their 95th percentile. Only HGDP exceeds chance (p = {HAAR[2][1]['haar_null_sand']['p_haar_ge_obs_sand']:.3f}); "
     f"1000G (p = {HAAR[0][1]['haar_null_sand']['p_haar_ge_obs_sand']:.2f}) and deCODE (p = {HAAR[1][1]['haar_null_sand']['p_haar_ge_obs_sand']:.2f}) do not."),
    ("c)", "Which mutation results, at non-APOBEC sites, scored on the APOBEC RC-odd direction. The geometry is inverted: in APOBEC tumours C>G stands apart, in the germline C>T does, while C>G and C>A match (diamonds near 0). "
     f"Shaded: |z| < 1.96. Hollow rows are secondary or post hoc. Within chr20 genes the transcribed strand is significant (z = {zts[0]:+.2f} and {zts[1]:+.2f}) and the non-transcribed strand alone is not "
     f"({znts[0]:+.2f} and {znts[1]:+.2f}), although the two strands do not differ significantly from each other; the mirror pair (−3,−2) also differs. "
     f"Right: deCODE by parent of origin (95% CI); no difference detected (p = {p_dd_cg:.2f} and {p_dd_ca:.2f})."),
    ("d)", f"Which dinucleotides at (−5,−4) depart from expectation (z-score per cell; purple = more mutation, orange = less). The steadiest feature is depletion at AT "
     f"(z = {at_z[0]:.1f}, {at_z[1]:.1f}, {at_z[2]:.1f}), one of four self-complementary steps (outlined), which are RC-even by construction."),
    ("e)", f"Removing sites near runs of 4 or more identical bases (1000G chr20) flips (−5,−4) from RC-even to RC-odd (even/odd {hp_flip[0]:.2f} to {hp_flip[1]:.2f}) and removes the (+4,+5) signal, so both depend partly on such runs."),
]
LEG = [(l, b.replace("z = -", "z = −").replace(", -", ", −")) for l, b in LEG]

cv = fs.Canvas(panel_h_mm=142, legend=LEG,
               title="Extended Data Fig. 3 | Boundary checks: germline and de novo context effects are distinct from APOBEC and follow no simple upstream–downstream rule.")
fig = cv.fig


def profile(X, vals, top, fsz=SMALL_PT):
    for x_, (e, o) in vals:
        X.bar(x_ - 0.18, e, 0.34, color=C["rc_even"], lw=0)
        X.bar(x_ + 0.18, o, 0.34, color=C["rc_odd"], lw=0)
        r_ = e / o
        X.text(x_, max(e, o) + top * 0.025, f"{r_:.2f}" if r_ < 9.95 else f"{r_:.1f}", ha="center", va="bottom", fontsize=fsz, fontweight="bold",
               color=C["rc_odd"] if r_ < 1 else C["rc_even"])
    X.set_ylim(0, top)


# ================================================================ panel a — mirrored rate contrasts
cv.label("a", 0, 0)
for k, (name, sub, g) in enumerate(GER):
    X = cv.ax(13 + k * 57, 9, 49, 26)
    vals = [(x_, eo(g["rate_mirrored_2x2"]["pairs"][p])) for x_, p in zip(XP, KPAIR)]
    top = max(max(v) for _, v in vals) * 1.18
    X.axvspan(0.5, 1.5, color="#FBF3EC", lw=0, zorder=0)
    profile(X, vals, top)
    X.plot(1.675, 0, "s", ms=4.5, color=fs.MUT["C>T"], clip_on=False, zorder=5)
    X.text(1.675, 0, "C", ha="center", va="center", fontsize=4.4, color="white", fontweight="bold", zorder=6)
    X.set_xlim(-0.6, 3.95)
    X.set_xticks(XP)
    X.set_xticklabels(PLAB, fontsize=5.2)
    X.tick_params(axis="x", length=0)
    if k == 0:
        X.set_ylabel("χ² per df, mutation rate")
    cv.text(13 + k * 57, 3.2, name, fontsize=SMALL_PT, fontweight="bold")
    cv.text(13 + k * 57, 5.8, f"{sub} · {g['rate_mirrored_2x2']['n_fg_matched']:,} SNVs", fontsize=4.8, color=C["muted"])
h = [Rectangle((0, 0), 1, 1, color=C["rc_even"], label="RC-even"), Rectangle((0, 0), 1, 1, color=C["rc_odd"], label="RC-odd")]
fig.legend(handles=h, loc="upper right", bbox_to_anchor=(cv.fx(178), cv.fy(0.5)), frameon=False, fontsize=SMALL_PT, ncol=2,
           handlelength=0.9, handleheight=0.8, columnspacing=0.9, handletextpad=0.4, borderaxespad=0)

# ================================================================ panel b — random-subspace null
cv.label("b", 0, 43)
B = cv.ax(19, 52, 36, 36)
for y_, (name, b) in zip((2, 1, 0), HAAR):
    nl = b["haar_null_sand"]
    assert nl["n_draws"] == 10000
    m_, sd, q95, ob = nl["null_share_mean"], nl["null_share_sd"], nl["null_share_q95"], b["share_phys3_sand"]
    B.add_patch(Rectangle((m_ - sd, y_ - 0.2), 2 * sd, 0.4, fc="#D9D9D9", ec="none"))
    B.plot([m_] * 2, [y_ - 0.2, y_ + 0.2], color=C["ctrl_dark"], lw=0.9)
    B.plot([q95] * 2, [y_ - 0.3, y_ + 0.3], color=C["ink"], lw=0.8)
    B.plot(ob, y_, "D", ms=4.2, color=C["rc_even"], mec="white", mew=0.5, zorder=4)
    B.text(ob, y_ + 0.34, f"{ob:.1%}", ha="center", va="bottom", fontsize=SMALL_PT, color=C["rc_even"], fontweight="bold")
    B.text(-0.03, y_ + 0.12, name, transform=B.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT)
    B.text(-0.03, y_ - 0.22, f"$p$ = {nl['p_haar_ge_obs_sand']:.3f}", transform=B.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT, color=C["muted"])
B.set_xlim(0, 1.05)
B.set_ylim(-0.55, 2.75)
B.set_yticks([])
B.spines["left"].set_visible(False)
B.set_xticks([0, 0.5, 1])
B.set_xticklabels(["0", "50", "100"])
B.set_xlabel("share of (−5,−4) RC-even\nsignal captured (%)", linespacing=1.05)
h = [Line2D([], [], marker="D", ls="", color=C["rc_even"], ms=3.6, label="ΔG, Roll, Twist"), Rectangle((0, 0), 1, 1, fc="#D9D9D9", label="random, mean ± s.d."),
     Line2D([], [], marker="|", ls="", color=C["ink"], ms=6, label="random, 95th pct.")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(cv.fx(5), cv.fy(43.3)), frameon=False, fontsize=SMALL_PT, ncol=2, handlelength=1.0,
           handletextpad=0.4, columnspacing=0.8, borderaxespad=0, labelspacing=0.3)

# ================================================================ panel c — inverted geometry + forest + parent of origin
cv.label("c", 62, 43)
T = cv.blank(65, 44, 28, 54)
for y0_, title, odd in ((0, "APOBEC tumours", "C>G"), (27, "germline", "C>T")):
    T.text(14, y0_ + 1.5, title, fontsize=SMALL_PT, fontweight="bold", ha="center", va="center")
    V_ = {"C>T": (14, y0_ + 6.5), "C>G": (5, y0_ + 20), "C>A": (23, y0_ + 20)}
    for a_, b_ in (("C>T", "C>G"), ("C>T", "C>A"), ("C>G", "C>A")):
        far = odd in (a_, b_)
        T.plot([V_[a_][0], V_[b_][0]], [V_[a_][1], V_[b_][1]], color=C["rc_odd"] if far else C["faint"], lw=2.2 if far else 0.8,
               ls="-" if far else (0, (2, 1.5)), zorder=1)
    for m_, (x_, y_) in V_.items():
        T.add_patch(Rectangle((x_ - 4, y_ - 2.3), 8, 4.6, fc=C["rc_odd"] if m_ == odd else "white", ec=C["ink"], lw=0.6, zorder=2))
        T.text(x_, y_, m_, ha="center", va="center", fontsize=SMALL_PT, fontweight="bold", color="white" if m_ == odd else C["ink"], zorder=3)
T.text(14, 24.4, "orange: differ · dashed: alike", fontsize=4.6, color=C["muted"], ha="center", va="center")

D = cv.ax(117, 48, 31, 48)
zs3 = lambda fam: (fam["H5a_VCN_CG_vs_CT"]["Z_odd_cond_rc_even6_sand"], fam["H5b_VCN_CA_vs_CT"]["Z_odd_cond_rc_even6_sand"],  # noqa: E731
                   fam["H5_secondary_VCN_CG_vs_CA"]["Z_odd_cond_rc_even6_sand"])
rows = [(lab, zs3(fam), lab.startswith("CEPH")) for lab, _, fam, _, _ in COH]
rows.insert(5, ("HGDP singletons", zs3(hgdp_s), True))
arm = lambda a_: (tcr20["VCN_CG_vs_CT"][a_]["Z_sand"], tcr20["VCN_CA_vs_CT"][a_]["Z_sand"], None)  # noqa: E731
extra = [("chr20 intergenic", arm("intergenic"), True), ("chr20 transcribed", arm("TS"), True), ("chr20 non-transcribed", arm("NTS"), True),
         ("chr20 at (−3,−2)", tuple(VP[k_]["(-3,-2)"]["b_odd_cond_rce6_Z_sand"] for k_ in ("CG_vs_CT", "CA_vs_CT", "CG_vs_CA")), True)]
assert max(extra[2][1][:2]) < 1.96
yd = np.concatenate([np.arange(len(rows)), np.arange(len(extra)) + len(rows) + 0.5]) * -1.0
D.axvspan(-1.96, 1.96, color="#F3F3F3", lw=0, zorder=0)
D.axvline(0, color=C["faint"], lw=0.6)
for y_, (lab, (za, zb, zc), hollow) in zip(yd, rows + extra):
    for z_, mk, ms, col, dy in ((za, "o", 3.2, fs.MUT["C>G"], 0.2), (zb, "s", 2.9, fs.MUT["C>A"], 0.0), (zc, "D", 2.4, C["ctrl_dark"], -0.22)):
        if z_ is not None:
            D.plot(z_, y_ + dy, mk, ms=ms, color=col, mfc="white" if hollow else col, mew=0.8, zorder=3)
    D.text(-0.03, y_, lab, transform=D.get_yaxis_transform(), ha="right", va="center", fontsize=4.9, color=C["muted"] if hollow else C["ink"])
D.axhline(-(len(rows) - 0.25), color=C["faint"], lw=0.5)
D.set_xlim(-4.6, 10)
D.set_ylim(yd.min() - 0.6, 0.6)
D.set_yticks([])
D.spines["left"].set_visible(False)
D.set_xticks([-4, 0, 4, 8])
D.set_xticklabels(["−4", "0", "4", "8"])
D.set_xlabel("RC-odd z-score")
h = [Line2D([], [], marker="o", ls="", color=fs.MUT["C>G"], ms=3.2, label="C>G vs C>T"), Line2D([], [], marker="s", ls="", color=fs.MUT["C>A"], ms=2.9, label="C>A vs C>T"),
     Line2D([], [], marker="D", ls="", color=C["ctrl_dark"], ms=2.4, label="C>G vs C>A")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(cv.fx(97), cv.fy(43.3)), frameon=False, fontsize=SMALL_PT, ncol=3, handletextpad=0.1,
           columnspacing=0.8, borderaxespad=0)

# ================================================================ panel c (right) — parent of origin
E = cv.ax(163, 55, 14, 41)  
xs = {"maternal": 0, "paternal": 1}
for who, x in xs.items():
    fam = par[who]
    for key, mk, dx, col in (("H5a_VCN_CG_vs_CT", "o", -0.12, fs.MUT["C>G"]), ("H5b_VCN_CA_vs_CT", "s", 0.12, fs.MUT["C>A"])):
        a = fam[key]["alpha_odd_cond_rc_even6"]
        se = fam[key]["se_sand"]
        E.errorbar(x + dx, a, yerr=1.96 * se, fmt=mk, ms=3.0, color=col, elinewidth=0.8, capsize=1.0, capthick=0.5)
E.axhline(0, color=C["faint"], lw=0.6)
E.set_xlim(-0.6, 1.6)
E.set_ylim(-0.65, 1.45)
E.set_xticks([0, 1])
E.set_xticklabels(["mother", "father"])
E.set_ylabel("RC-odd (+2,+3) effect (±95% CI)", fontsize=SMALL_PT)
cv.text(155, 49.5, "deCODE, by parent", fontsize=SMALL_PT, color=C["muted"])

# ================================================================ panel d — 16 cells at (-5,-4)
cv.label("d", 0, 106)
zmax = 6.2
for k, (name, b) in enumerate(HAAR):
    Z = np.zeros((4, 4))
    cells = b["cells_16_sorted_by_abs_Z"]
    assert len(cells) == 16
    for c_ in cells:
        Z[fs.BASES.index(c_["dinuc"][0]), fs.BASES.index(c_["dinuc"][1])] = c_["Z_cell_sand"]
    X = cv.ax(13 + k * 33, 112, 25, 25)
    X.imshow(Z, cmap=fs.lor_cmap(), vmin=-zmax, vmax=zmax, aspect="equal")
    for i in range(4):
        for j in range(4):
            X.text(j, i, f"{Z[i, j]:+.1f}".replace("-", "−"), ha="center", va="center", fontsize=4.6, color="white" if abs(Z[i, j]) > 0.62 * zmax else C["ink"])
    for i in range(4):  # AT, CG, GC, TA: self-complementary dinucleotides
        X.add_patch(Rectangle((3 - i - 0.5, i - 0.5), 1, 1, fc="none", ec=C["ink"], lw=0.8, zorder=4))
    for c_ in cells:
        assert c_["palindromic"] == (fs.BASES.index(c_["dinuc"][0]) + fs.BASES.index(c_["dinuc"][1]) == 3)
    X.set_xticks(range(4))
    X.set_yticks(range(4))
    X.set_xticklabels(list(fs.BASES))
    X.set_yticklabels(list(fs.BASES))
    for t in X.get_xticklabels() + X.get_yticklabels():
        t.set_color(fs.BASE[t.get_text()])
        t.set_fontweight("bold")
    X.tick_params(length=0, pad=1, labelsize=SMALL_PT)
    for sp in X.spines.values():
        sp.set_visible(False)
    X.set_title(name, fontsize=SMALL_PT, pad=2, fontweight="bold")
    X.set_xlabel("base at −4", fontsize=SMALL_PT, labelpad=1)
    if k == 0:
        X.set_ylabel("base at −5", fontsize=SMALL_PT, labelpad=1)

# ================================================================ panel e — homopolymer exclusion
cv.label("e", 112, 106)
H = cv.ax(124, 113, 52, 24)
vals = [(0, eo(R20["(-5,-4)"])), (1, eo(hp_up)), (2.4, eo(R20["(4,5)"])), (3.4, eo(hp_dn))]
assert vals[0][1][0] > vals[0][1][1] and vals[1][1][0] < vals[1][1][1]
profile(H, vals, 9.0)
H.set_xlim(-0.6, 4.0)
H.set_xticks([v[0] for v in vals])
H.set_xticklabels(["all\nsites", "runs\nremoved"] * 2, fontsize=SMALL_PT, linespacing=1.0)
H.tick_params(axis="x", length=0)
H.set_ylabel("χ² per df, 1000G chr20", fontsize=SMALL_PT)
for x_, t in ((0.5, "(−5,−4)"), (2.9, "(+4,+5)")):
    H.text(x_, 9.1, t, ha="center", va="bottom", fontsize=SMALL_PT, fontweight="bold")

cv.save("edfig3_germline")
