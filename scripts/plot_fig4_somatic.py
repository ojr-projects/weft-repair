"""Figure 4 — Somatic APOBEC causal triangle across four cancer cohorts and
replication-fork (lagging vs leading strand) invariance across OK-Seq lineages.
Deterministic; reads only committed artifacts.

Inputs
  results/v03_dev_dryrun_confirmatory.json                (PCAWG DEV)
  results/v03_val_dev_confirmatory.json                   (PCAWG VAL_DEV)
  results/v04_vault_final_confirmatory.json               (nonPCAWG VAULT_FINAL)
  results/p3b_pog570_somatic_confirmatory_v2_strandfix.json (POG570, corrected rerun)
  results/p3b_pog570_somatic_confirmatory.json            (POG570 v1, as first executed)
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
yr = pog["secondary"]["ytca_vs_rtca"]
assert pf["family_pass_at_005"]["H3_constitutive"] and not pf1["family_pass_at_005"]["H3_constitutive"]


def ci_of(h):
    return h.get("ci95_t_cons") or h.get("ci95_gamma_t")


COH = [
    ("PCAWG", "DEV · 91 donors", dev, "dev"),
    ("PCAWG", "VAL_DEV · 81 donors", val, "val"),
    ("nonPCAWG", "VAULT_FINAL · 307 samples", vf, "vault"),
    ("POG570", f"Phase 3 · {pog['qc_counts']['n_donors_retained']} donors", pf, "p3"),
]
assert dev["n_donors"] == 91 and val["n_donors"] == 81 and vf["n_donors"] == 307

H3_ROWS = [
    ("PCAWG DEV", dev["H3_RFD_TOST_equivalence"], False),
    ("PCAWG VAL_DEV", val["H3_RFD_TOST_equivalence"], False),
    ("nonPCAWG VAULT", vf["H3_RFD_TOST_equivalence"], False),
    ("POG570 constitutive", pf["H3_constitutive_RFD_TOST"], False),
    ("  IMR90", lin["IMR90"], False),
    ("  GM06990", lin["GM06990"], False),
    ("  K562", lin["K562"], False),
    ("  HeLa-S3", lin["HeLa_S3"], False),
    ("POG570 v1 (strand bug)", pf1["H3_constitutive_RFD_TOST"], True),
]
ratios = [r[1]["lag_to_lead_ratio"] for r in H3_ROWS if not r[2]]
margin = pf["H3_constitutive_RFD_TOST"]["tost_margin"]
h1a_vals = [c[2]["H1a_causal_triangle_CG_vs_CA"]["gamma_hat"] for c in COH]
h1b_vals = [c[2]["H1b_causal_triangle_CA_vs_CT_upper025"]["gamma_hat"] for c in COH]
vd = val["H3_RFD_TOST_equivalence"]

LEG = [
    ("", "Somatic APOBEC mutations in four tumour cohorts, each scored against the same (+2,+3) RC-odd direction frozen in the first PCAWG split. "
     "γ measures how differently two mutation types use that downstream context (0 = no difference). The nonPCAWG tumours were also "
     "used to test PolBar (Fig. 2), so those two results are not independent of each other. In the text H1a/H1b are APOBEC-H1a/H1b and the "
     "lagging/leading test (d) is RFD-H3; they are unrelated to the PolBar-H codes of Fig. 2."),
    ("a,", "SBS13 makes C>G and C>A; SBS2 makes C>T. The pre-registered prediction is a lopsided triangle: C>G differs strongly from C>A (H1a), whereas C>A "
     "and C>T stay close (H1b, |γ| below 0.25). Each 4×4 table is the measured (+2,+3) interaction between the two outcomes it sits between (log-odds; "
     "purple and orange cells favour opposite outcomes of the pair; PCAWG DEV, exploratory run). The C>G-vs-C>A and C>G-vs-C>T tables share one "
     "strong pattern; the C>A-vs-C>T table is almost blank."),
    ("b,", "At a replication fork the lagging-strand template spends longer single-stranded, so APOBEC mutates it more often. If (+2,+3) reflected "
     "this exposure, γ should change between lagging and leading strand. OK-Seq maps tell us which strand is lagging."),
    ("c,", f"H1a (orange) is clearly positive in every cohort, shrinking from {h1a_vals[0]:.2f} to {h1a_vals[2]:.2f} across splits; H1b (grey) stays inside "
     "the shaded bound, with a small positive value in nonPCAWG. Bars = 95% CI clustered by donor/sample. Hollow rows: POG570 split by the base before TC "
     "(YTCN vs RTCN, a proxy for APOBEC3A vs 3B; the script did not enforce +1 = A, so these are TCN not TCA)."),
    ("d,", f"Left: lagging-minus-leading difference in γ (95% CI). All corrected estimates sit inside the pre-registered ±{margin:.2f} equivalence zone; "
     f"the PCAWG VAL_DEV interval only just excludes 0 ({vd['ci95_gamma_dd_cons'][0]:.3f} to {vd['ci95_gamma_dd_cons'][1]:.4f}), so the claim is "
     f"'bounded', not 'zero'. Right: lagging strands still receive {min(ratios):.2f}–{max(ratios):.2f}× more APOBEC mutations. The hollow grey row is the "
     "archived first POG570 run, whose strand-orientation bug flattened the lagging excess and failed the test; the corrected rerun was made after "
     "seeing that failure."),
]

LEG = [(l, b.replace("(-0.", "(−0.").replace(" -0.", " −0.")) for l, b in LEG]

cv = fs.Canvas(panel_h_mm=130, legend=LEG,
               title="Fig. 4 | A lopsided APOBEC outcome triangle replicates in four cancer cohorts and is unchanged between lagging and leading strands.")

# ================================================================ panel a — causal triangle with real 4x4 tiles
cv.label("a", 0, 0)
tri = fs.load("results/v01_pcawg_sbs2_vs_sbs13_dev.json")["part_c_raw_maf_dev"]["causal_triangle_SBS2_CT_vs_SBS13_CA_vs_SBS13_CG"]["pair_2_3"]
TT = {"CGCA": tri["SBS13_CG_vs_SBS13_CA"], "CACT": tri["SBS13_CA_vs_SBS2_CT"], "CGCT": tri["SBS13_CG_vs_SBS2_CT"]}
A = cv.blank(2, 2, 78, 58)
P = {"CT": (39, 6.5), "CG": (10, 47), "CA": (68, 47)}
A.plot([18.5, 27.0], [47, 47], color=C["rc_odd"], lw=3.0, solid_capstyle="butt", zorder=1)
A.plot([50.5, 59.5], [47, 47], color=C["rc_odd"], lw=3.0, solid_capstyle="butt", zorder=1)


def edge(p0, p1, ycut, **kw):
    (x0_, y0_), (x1_, y1_) = p0, p1
    for ya, yb_ in ((y0_, ycut[0]), (ycut[1], y1_)):
        ta, tb = (ya - y0_) / (y1_ - y0_), (yb_ - y0_) / (y1_ - y0_)
        A.plot([x0_ + ta * (x1_ - x0_), x0_ + tb * (x1_ - x0_)], [ya, yb_], zorder=1, **kw)


edge(P["CT"], P["CA"], (15.5, 37.5), color=C["ctrl_dark"], lw=0.9)
edge(P["CT"], P["CG"], (15.5, 37.5), color=C["faint"], lw=0.9, ls=(0, (2, 1.5)))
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
    ax_ = cv.ax(2 + cx - TS / 2, 2 + cy - TS / 2, TS, TS)
    fs.tile4(ax_, TT[key]["theta_4x4"], vmax, fs=3.7, show_rows=key != "CACT", show_cols=True)
    ax_.tick_params(labelsize=4.4, pad=0.6)
    if key == "CACT":
        ax_.yaxis.tick_right()
        ax_.set_yticks(range(4))
        ax_.set_yticklabels(list(fs.BASES))
        for t, bb in zip(ax_.get_yticklabels(), fs.BASES):
            t.set_color(fs.BASE[bb]); t.set_fontweight("bold")
lab = {"CGCA": ("APOBEC-H1a: C>G vs C>A — strong pattern", C["rc_odd"], (39, 57.6)),
       "CACT": ("APOBEC-H1b:\nC>A vs C>T\nnear-flat", C["ctrl_dark"], (72.0, 25.5)),
       "CGCT": ("implied:\nC>G vs\nC>T", C["muted"], (6.0, 25.5))}
for key, (t, col, (x, y)) in lab.items():
    A.text(x, y, t, ha="center", va="center", fontsize=SMALL_PT, color=col, fontweight="bold", linespacing=1.05, zorder=6)
A.text(1, 0.5, "(+2,+3) 4×4 θ, PCAWG DEV\nrows: base at +2\ncolumns: base at +3", fontsize=4.6, color=C["muted"], va="top",
       linespacing=1.05)
# colour key
ck = cv.ax(70, 3.5, 1.6, 12)
import matplotlib as _mpl  # noqa: E402
cb = _mpl.colorbar.ColorbarBase(ck, cmap=fs.lor_cmap(), norm=_mpl.colors.Normalize(-vmax, vmax), orientation="vertical")
cb.set_ticks([-0.4, 0, 0.4])
cb.set_ticklabels(["−0.4", "0", "+0.4"])
cb.ax.tick_params(labelsize=4.4, length=1.5, pad=0.8)
cb.outline.set_linewidth(0.3)

# ================================================================ panel b — replication fork
cv.label("b", 78, 0)
Bf = cv.blank(82, 2, 96, 50)
fx = 30
Bf.plot([4, fx], [23.5, 23.5], color=C["ink"], lw=1.0)
Bf.plot([4, fx], [26.5, 26.5], color=C["ink"], lw=1.0)
Bf.text(4, 21.6, "parental DNA", fontsize=SMALL_PT, color=C["muted"], va="bottom")
# arms
up = (np.array([fx, 23.5]), np.array([74, 8]))
lo = (np.array([fx, 26.5]), np.array([74, 42]))
Bf.plot([up[0][0], up[1][0]], [up[0][1], up[1][1]], color=C["ink"], lw=1.0)
Bf.plot([lo[0][0], lo[1][0]], [lo[0][1], lo[1][1]], color=C["ink"], lw=1.0)
Bf.text(76, 8, "leading-strand\ntemplate", fontsize=SMALL_PT, va="center", ha="left", linespacing=1.05)
Bf.text(76, 42, "lagging-strand\ntemplate", fontsize=SMALL_PT, va="center", ha="left", linespacing=1.05)


def along(p0, p1, t, off):
    d = p1 - p0
    n = np.array([-d[1], d[0]]) / np.linalg.norm(d)
    return p0 + d * t + n * off


# leading new strand: continuous, synthesised towards the fork
a0 = along(*up, 0.95, 1.8)
a1 = along(*up, 0.08, 1.8)
fs.arrow(Bf, a0[0], a0[1], a1[0], a1[1], color=C["rc_even"], lw=1.1, ms=5)
# lagging new strand: Okazaki fragments, synthesised away from fork, leaving ssDNA gap near fork
for t0, t1 in [(0.42, 0.62), (0.68, 0.88)]:
    b0 = along(*lo, t1, -1.8)
    b1 = along(*lo, t0, -1.8)
    fs.arrow(Bf, b1[0], b1[1], b0[0], b0[1], color=C["rc_even"], lw=1.1, ms=4)
# ssDNA highlight + APOBEC hits on lagging template
s0 = along(*lo, 0.06, 0)
s1 = along(*lo, 0.38, 0)
Bf.plot([s0[0], s1[0]], [s0[1], s1[1]], color=C["accent"], lw=3.2, alpha=0.45, solid_capstyle="round")
for t in (0.14, 0.24, 0.33):
    q = along(*lo, t, 0)
    Bf.plot(q[0], q[1], marker="*", ms=5.5, color=fs.MUT["C>T"], mec="white", mew=0.3, zorder=5)
q = along(*up, 0.30, 0)
Bf.plot(q[0], q[1], marker="*", ms=5.5, color=fs.MUT["C>T"], mec="white", mew=0.3, zorder=5)
Bf.text(36, 37.5, "exposed single strand\n→ more APOBEC hits", fontsize=SMALL_PT, color=C["accent"], ha="left", va="top",
        fontweight="bold", linespacing=1.05)
Bf.annotate("", xy=(fx - 6, 30.5), xytext=(fx + 4, 30.5), arrowprops=dict(arrowstyle="-|>", lw=0.7, color=C["muted"]))
Bf.text(fx - 1, 31.5, "fork moves", fontsize=4.6, color=C["muted"], ha="center", va="top")
Bf.text(36, 4, "rate: lagging > leading\nquestion: does γ change?", fontsize=SMALL_PT, ha="left", va="top", color=C["ink"], linespacing=1.15)
h = [Line2D([], [], color=C["rc_even"], lw=1.1, label="new DNA"),
     Line2D([], [], color=fs.MUT["C>T"], marker="*", ls="", ms=5, label="APOBEC hit")]
Bf.legend(handles=h, loc="center right", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=SMALL_PT, handlelength=1.4,
          borderaxespad=0)

# ================================================================ panel c — H1a / H1b forest
cv.label("c", 0, 66)
Cx = cv.ax(30, 72, 36, 50)
rows = []
for name, sub, fam, tag in COH:
    rows.append((name, sub, fam["H1a_causal_triangle_CG_vs_CA"], fam["H1b_causal_triangle_CA_vs_CT_upper025"], False))
rows.append(("POG570", "YTCN only", yr["YTCA_H1a"], None, True))
rows.append(("POG570", "RTCN only", yr["RTCA_H1a"], None, True))
yy = np.arange(len(rows))[::-1].astype(float)
yy[-2:] -= 0.4
Cx.axvspan(-0.25, 0.25, color=C["band"], zorder=0, lw=0)
Cx.text(0.0, len(rows) - 0.3, "H1b bound", ha="center", va="bottom", fontsize=4.8, color=C["muted"])
Cx.axvline(0, color=C["faint"], lw=0.6)
for y_, (name, sub, ha, hb, sec) in zip(yy, rows):
    g = ha["gamma_hat"]
    lo, hi = ci_of(ha)
    Cx.errorbar(g, y_ + (0.14 if hb else 0), xerr=[[g - lo], [hi - g]], fmt="o", ms=3.0, color=C["rc_odd"], elinewidth=0.9,
                capsize=1.0, capthick=0.5, mfc="white" if sec else C["rc_odd"], mew=0.8)
    if hb:
        g = hb["gamma_hat"]
        lo, hi = ci_of(hb)
        Cx.errorbar(g, y_ - 0.18, xerr=[[g - lo], [hi - g]], fmt="s", ms=2.7, color=C["ctrl_dark"], elinewidth=0.9, capsize=1.0,
                    capthick=0.5)
    Cx.text(-0.1, y_ + 0.15, name, transform=Cx.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT,
            color=C["muted"] if sec else C["ink"])
    Cx.text(-0.1, y_ - 0.22, sub, transform=Cx.get_yaxis_transform(), ha="right", va="center", fontsize=4.6, color=C["muted"])
Cx.set_xlim(-0.35, 1.15)
Cx.set_ylim(yy.min() - 0.6, len(rows) - 0.4)
Cx.set_yticks([])
Cx.spines["left"].set_visible(False)
Cx.set_xticks([-0.25, 0, 0.25, 0.5, 0.75, 1.0])
Cx.set_xticklabels(["−0.25", "0", "0.25", "0.5", "0.75", "1"])
Cx.set_xlabel("γ, (+2,+3) RC-odd projection")
h = [Line2D([], [], marker="o", ls="", color=C["rc_odd"], ms=3, label="H1a  SBS13 C>G vs C>A"),
     Line2D([], [], marker="s", ls="", color=C["ctrl_dark"], ms=2.7, label="H1b  SBS13 C>A vs SBS2 C>T")]
cv.fig.legend(handles=h, loc="upper left", bbox_to_anchor=(cv.fx(8), cv.fy(65.5)), frameon=False, fontsize=SMALL_PT,
              handletextpad=0.2, borderaxespad=0, ncol=2, columnspacing=0.8)

# ================================================================ panel d — H3 TOST + lag/lead ratio
cv.label("d", 76, 66)
D = cv.ax(112, 72, 38, 50)
R = cv.ax(154, 72, 22, 50)
yh = np.arange(len(H3_ROWS))[::-1].astype(float)
yh[-1] -= 0.45
yh[:4] += 0.35
D.axvspan(-margin, margin, color="#E5F0F8", zorder=0, lw=0)
D.axvline(0, color=C["faint"], lw=0.6)
for x in (-margin, margin):
    D.axvline(x, color=C["rc_even"], lw=0.6, ls=(0, (2, 1.5)))
D.text(0, len(H3_ROWS) + 0.1 - 0.0, f"equivalence zone ±{margin:.2f}", ha="center", va="bottom", fontsize=4.8, color=C["rc_even"])
for y_, (lab, h3, ghost) in zip(yh, H3_ROWS):
    g = h3["gamma_lag_minus_lead"]
    lo, hi = h3["ci95_gamma_dd_cons"]
    col = C["faint"] if ghost else (C["ink"] if not lab.startswith("  ") else C["ctrl_dark"])
    D.errorbar(g, y_, xerr=[[g - lo], [hi - g]], fmt="o", ms=3.0 if not lab.startswith("  ") else 2.5, color=col, elinewidth=0.9,
               capsize=1.0, capthick=0.5, mfc="white" if ghost else col, mew=0.8)
    D.text(-0.06, y_, lab.strip(), transform=D.get_yaxis_transform(), ha="right", va="center",
           fontsize=SMALL_PT if not lab.startswith("  ") else 4.8, color=C["muted"] if ghost or lab.startswith("  ") else C["ink"])
    rc = C["faint"] if ghost else C["accent"]
    R.barh(y_, h3["lag_to_lead_ratio"], height=0.55, color=rc, alpha=1.0 if not ghost else 0.9)
    R.text(h3["lag_to_lead_ratio"] + 0.04, y_, f"{h3['lag_to_lead_ratio']:.2f}×", va="center", ha="left", fontsize=4.8,
           color=C["muted"] if ghost else C["ink"])
D.text(-0.06, yh[4] + 0.62, "OK-Seq lineages:", transform=D.get_yaxis_transform(), ha="right", va="center", fontsize=4.6,
       color=C["muted"], style="italic")
D.set_xlim(-0.42, 0.42)
D.set_ylim(yh.min() - 0.6, len(H3_ROWS) - 0.15)
D.set_yticks([])
D.spines["left"].set_visible(False)
D.set_xticks([-0.3, 0, 0.3])
D.set_xticklabels(["−0.3", "0", "0.3"])
D.set_xlabel("Δγ, lagging − leading")
R.axvline(1.0, color=C["ink"], lw=0.5)
R.set_xlim(0, 2.6)
R.set_ylim(D.get_ylim())
R.set_yticks([])
R.spines["left"].set_visible(False)
R.set_xticks([0, 1, 2])
R.set_xlabel("lagging : leading\nmutation rate", linespacing=1.05)
R.text(1.06, len(H3_ROWS) + 0.1, "1 = equal", ha="left", va="bottom", fontsize=4.8, color=C["muted"])

cv.save("fig4_somatic")
