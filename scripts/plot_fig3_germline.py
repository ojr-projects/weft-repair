"""Figure 3 — Orthogonal symmetry split in human germline and selection-free de
novo mutations: RC-even duplex mechanics upstream vs RC-odd transversion
splitting downstream.  Deterministic; reads only committed artifacts.

Inputs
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
    ("1000G chr22", "DEV", dev, None, "pop"),
    ("1000G chr18", "VAL_DEV", val, None, "pop"),
    ("1000G chr20", "VAULT_FINAL", vf, vf["family2_pass_at_005"], "pop"),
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

LEG = [
    ("", "All data here are germline: inherited variation in 1000 Genomes and HGDP, and brand-new (de novo) mutations found by sequencing parents and "
     "children (deCODE, CEPH). De novo mutations have not yet been filtered by natural selection, so they show the raw mutation process. "
     "H4a/H4b and H5a/H5b are called Mech-H4 and VCN-H5 in the text."),
    ("a,", "The same symmetry split as Fig. 2a, applied to two places around the mutated C (red ring); both strands shown, the lower one faded. Upstream pairs (−5,−4) and (−5,−3) are tested for the RC-even "
     "part, which a fixed 3-number DNA-shape model (stacking energy ΔG, Roll, Twist) captures. The downstream pair (+2,+3) is tested for the RC-odd part, "
     "which should separate transversions (C>G, C>A) from transitions (C>T)."),
    ("b,", "How many mutations each dataset contributes (log scale). The three 1000G chromosomes come from the same people, so they replicate across the genome "
     "but not across individuals; deCODE and HGDP add new individuals. CEPH is about 22 times smaller than deCODE."),
    ("c,", "Upstream: for each dataset, how strongly the RC-even (blue) and RC-odd (orange) parts explain the (−5,−4) and (−5,−3) pair, as a conditional χ² "
     "(RC-even has 6 degrees of freedom, RC-odd 3; the number is their ratio). Light-blue triangles: a 3-number physical model (stacking energy ΔG, Roll, Twist) "
     "on its own. Blue sits far right of orange everywhere it has power: the upstream effect is mostly symmetric DNA mechanics."),
    ("d,", "Downstream: z-score of the RC-odd (+2,+3) term for C>G vs C>T (black circles) and C>A vs C>T (blue squares); grey diamonds compare the two "
     "transversions with each other. The shaded zone is |z| < 1.96 (not significant). Both transversions differ from C>T, but not from each other. CEPH points the same way but is "
     f"underpowered (its pre-registered pooled-transversion test reaches z = {ceph_tv:+.2f}). Hollow row: HGDP singletons (variants seen once)."),
    ("e,", "deCODE mutations split by the parent they came from (black circles C>G vs C>T, blue squares C>A vs C>T; bars = 95% CI). Fathers contribute about four times more mutations "
     f"({par['paternal']['n_pass_noncpg_snvs']:,} vs {par['maternal']['n_pass_noncpg_snvs']:,}), so maternal estimates are noisier, "
     f"but the (+2,+3) pattern does not differ between parents (2×2 test p = {p_dd_cg:.2f} for C>G, {p_dd_ca:.2f} for C>A)."),
]

cv = fs.Canvas(panel_h_mm=126, legend=LEG,
               title="Fig. 3 | In the germline, upstream flank effects are symmetric DNA mechanics while downstream (+2,+3) separates transversions.")

# ================================================================ panel a — duplex schematic
cv.label("a", 0, 0)
A = cv.blank(4, 1, 104, 50)
cell = 6.9
x0 = 14
pos = [-6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4]
top = ["G", "A", "C", "T", "A", "T", "C", "A", "G", "T", "C"]
comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
yt, yb = 13, 22.5
for i, o in enumerate(pos):
    x = x0 + i * cell
    fs.base_tile(A, x + 0.25, yt + 0.25, cell - 0.5, top[i], fs=ANNOT_PT + 0.4)
    fs.base_tile(A, x + 0.25, yb + 0.25, cell - 0.5, comp[top[i]], fs=ANNOT_PT + 0.4, alpha=0.55)
    A.plot([x + cell / 2] * 2, [yt + cell, yb], color=C["faint"], lw=0.5, zorder=1, ls=(0, (1, 1)))
    A.text(x + cell / 2, yt - 1.0, f"{o:+d}".replace("-", "−") if o else "0", ha="center", va="bottom", fontsize=SMALL_PT,
           color=C["ink"] if o in (-5, -4, -3, 2, 3) else C["muted"], fontweight="bold" if o in (-5, -4, -3, 2, 3) else "normal")
from matplotlib.patches import FancyBboxPatch  # noqa: E402
for o0, o1, col in ((-5, -3, C["rc_even"]), (2, 3, C["rc_odd"])):
    xa = x0 + pos.index(o0) * cell - 0.2
    xb = x0 + pos.index(o1) * cell + cell + 0.2
    A.add_patch(FancyBboxPatch((xa, yt - 0.2), xb - xa, yb + cell + 0.2 - (yt - 0.2), boxstyle="round,pad=0,rounding_size=1.0",
                               fc="none", ec=col, lw=1.1, zorder=5))
xc = x0 + pos.index(0) * cell
A.add_patch(FancyBboxPatch((xc - 0.1, yt - 0.1), cell + 0.2, cell + 0.2, boxstyle="round,pad=0,rounding_size=0.7", fc="none",
                           ec=fs.MUT["C>T"], lw=1.4, zorder=6))
A.text(x0 - 1.0, yt + cell / 2, "5′", ha="right", va="center", fontsize=SMALL_PT)
A.text(x0 - 1.0, yb + cell / 2, "3′", ha="right", va="center", fontsize=SMALL_PT)
xe = x0 + len(pos) * cell
A.text(xe + 1.0, yt + cell / 2, "3′", ha="left", va="center", fontsize=SMALL_PT)
A.text(xe + 1.0, yb + cell / 2, "5′", ha="left", va="center", fontsize=SMALL_PT)
# upstream callout
ux0 = x0 + pos.index(-5) * cell
ux1 = x0 + pos.index(-3) * cell + cell
A.text(ux0 - 9, yb + cell + 3.6, "upstream (−5,−4), (−5,−3)\nRC-even: same from both strands\n= duplex mechanics (ΔG, Roll, Twist)",
       ha="left", va="top", fontsize=SMALL_PT, color=C["rc_even"], linespacing=1.15, fontweight="bold")
dx0 = x0 + pos.index(2) * cell
dx1 = x0 + pos.index(3) * cell + cell
A.text(dx0 - 4, yb + cell + 3.6, "downstream (+2,+3)\nRC-odd: strand-specific\n= which base replaces C",
       ha="left", va="top", fontsize=SMALL_PT, color=C["rc_odd"], linespacing=1.15, fontweight="bold")
# outcome key
ky = 4.0
A.text(x0, ky, "outcomes compared at the C:", fontsize=SMALL_PT, va="center", color=C["ink"])
kx = x0 + 34
for lab, col in [("C>T  transition", fs.MUT["C>T"]), ("C>G  transversion", fs.MUT["C>G"]), ("C>A  transversion", fs.MUT["C>A"])]:
    A.add_patch(Rectangle((kx, ky - 1.2), 2.4, 2.4, fc=col, ec="none"))
    A.text(kx + 3.2, ky, lab, fontsize=SMALL_PT, va="center")
    kx += 23

# ================================================================ panel b — dataset sizes
cv.label("b", 112, 0)
B = cv.ax(134, 4, 33, 40)
labs = [c[0] for c in COH]
yy = np.arange(len(COH))[::-1]
for y_, (lab, sub, fam, _, kind) in zip(yy, COH):
    n = fam["n_pass_noncpg_snvs"]
    col = C["ink"] if kind == "dnm" else C["ctrl"]
    B.barh(y_, n, color=col, height=0.62)
    B.text(n * 1.12, y_, f"{n:,}", va="center", ha="left", fontsize=SMALL_PT)
    B.text(-0.04, y_ + 0.14, lab, transform=B.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT)
    B.text(-0.04, y_ - 0.24, sub, transform=B.get_yaxis_transform(), ha="right", va="center", fontsize=4.6, color=C["muted"])
B.set_xscale("log")
B.set_xlim(3e3, 1.4e7)
B.set_yticks([])
B.spines["left"].set_visible(False)
B.set_xlabel("non-CpG SNVs analysed")
B.set_xticks([1e4, 1e5, 1e6])
B.set_xticklabels(["10⁴", "10⁵", "10⁶"])
B.plot([1.012] * 2, [2.6, 5.4], transform=B.get_yaxis_transform(), color=C["muted"], lw=0.6, clip_on=False)
B.text(1.04, 4.0, "same\nindividuals", transform=B.get_yaxis_transform(), fontsize=4.6, color=C["muted"], va="center", linespacing=1.0)
h = [Rectangle((0, 0), 1, 1, fc=C["ctrl"], label="population variants"), Rectangle((0, 0), 1, 1, fc=C["ink"], label="de novo mutations")]
B.legend(handles=h, loc="lower right", bbox_to_anchor=(1.02, 0.05), frameon=False, fontsize=SMALL_PT, handlelength=1.0,
         borderaxespad=0, labelspacing=0.3)

# ================================================================ panel c — RC-even vs RC-odd upstream
cv.label("c", 0, 56)
xmax = 125
for j, (key, title) in enumerate([("H4a_m5m4_biophys", "(−5,−4)"), ("H4b_m5m3_palindromic", "(−5,−3)")]):
    Cx = cv.ax(24 + j * 27, 67.5, 23, 48.5)
    for y_, (lab, sub, fam, pa, kind) in zip(yy, COH):
        h4 = fam[key]
        ev, od = h4["T_cond_RC_even_given_odd"], h4["T_cond_RC_odd_given_even"]
        weak = lab.startswith("CEPH")
        Cx.plot([od, ev], [y_, y_], color=C["faint"], lw=1.2, zorder=1)
        Cx.plot(ev, y_, "o", ms=3.4, color=C["rc_even"], zorder=3, mfc="white" if weak else C["rc_even"], mew=0.8)
        Cx.plot(od, y_, "o", ms=3.4, color=C["rc_odd"], zorder=3, mfc="white" if weak else C["rc_odd"], mew=0.8)
        ph = h4["T_dG_Roll_Twist_3df_sand"]
        Cx.plot(ph, y_ + 0.28, "v", ms=3.0, color=C["sky"], zorder=4, mfc="white" if weak else C["sky"], mew=0.8)
        if not weak:
            Cx.text(max(ev, od) + 7, y_ - 0.02, f"{ev / od:.1f}×", ha="left", va="center", fontsize=4.8, color=C["rc_even"])
        if j == 0:
            Cx.text(-0.08, y_, lab, transform=Cx.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT)
    Cx.set_xlim(0, xmax)
    Cx.set_ylim(-0.6, len(COH) - 0.4)
    Cx.set_yticks([])
    Cx.spines["left"].set_visible(False)
    Cx.set_xticks([0, 50, 100])
    Cx.set_title(title, fontsize=ANNOT_PT, pad=2)
    if j == 0:
        Cx.set_xlabel("conditional χ²", x=1.08)
h = [Line2D([], [], marker="o", ls="", color=C["rc_even"], ms=3.4, label="RC-even (6 df)"),
     Line2D([], [], marker="o", ls="", color=C["rc_odd"], ms=3.4, label="RC-odd (3 df)"),
     Line2D([], [], marker="v", ls="", color=C["sky"], ms=3.0, label="ΔG·Roll·Twist only (3 df)"),
     Line2D([], [], marker="o", ls="", color=C["ctrl_dark"], mfc="white", ms=3.4, label="underpowered")]
fig = cv.fig
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(cv.fx(6), cv.fy(56.0)), ncol=2, frameon=False, fontsize=SMALL_PT,
           handletextpad=0.2, columnspacing=0.8)

# ================================================================ panel d — H5 forest
cv.label("d", 80, 56)
D = cv.ax(103, 64, 38, 52)
rows = COH[:5] + [("HGDP singletons", "AC = 1", hgdp_s, None, "sec")] + COH[5:]
yd = np.arange(len(rows))[::-1].astype(float)
D.axvspan(-1.96, 1.96, color="#F3F3F3", lw=0, zorder=0)
D.axvline(0, color=C["faint"], lw=0.6)
for z in (-1.96, 1.96):
    D.axvline(z, color=C["ctrl"], lw=0.5, ls=(0, (2, 1.5)))
for y_, (lab, sub, fam, pa, kind) in zip(yd, rows):
    za = fam["H5a_VCN_CG_vs_CT"]["Z_odd_cond_rc_even6_sand"]
    zb = fam["H5b_VCN_CA_vs_CT"]["Z_odd_cond_rc_even6_sand"]
    zs = fam["H5_secondary_VCN_CG_vs_CA"]["Z_odd_cond_rc_even6_sand"]
    hollow = kind == "sec" or lab.startswith("CEPH")
    D.plot(za, y_ + 0.2, "o", ms=3.4, color=fs.MUT["C>G"], mfc="white" if hollow else fs.MUT["C>G"], mew=0.8, zorder=3)
    D.plot(zb, y_ - 0.02, "s", ms=3.1, color=fs.MUT["C>A"], mfc="white" if hollow else fs.MUT["C>A"], mew=0.8, zorder=3)
    D.plot(zs, y_ - 0.24, "D", ms=2.5, color=C["ctrl_dark"], mfc="white" if hollow else C["ctrl_dark"], mew=0.7)
    D.text(-0.05, y_, lab, transform=D.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT,
           color=C["muted"] if kind == "sec" else C["ink"])
D.set_xlim(-3, 10)
D.set_ylim(-0.7, len(rows) - 0.3)
D.set_yticks([])
D.spines["left"].set_visible(False)
D.set_xticks([-2, 0, 2, 4, 6, 8, 10])
D.set_xlabel("RC-odd (+2,+3) z-score")
h = [Line2D([], [], marker="o", ls="", color=fs.MUT["C>G"], ms=3.4, label="C>G vs C>T"),
     Line2D([], [], marker="s", ls="", color=fs.MUT["C>A"], ms=3.1, label="C>A vs C>T"),
     Line2D([], [], marker="D", ls="", color=C["ctrl_dark"], ms=2.5, label="C>G vs C>A")]
D.legend(handles=h, loc="center right", bbox_to_anchor=(1.03, 0.3), frameon=False, fontsize=SMALL_PT, handletextpad=0.1,
         borderaxespad=0, labelspacing=0.25)

# ================================================================ panel e — parent of origin
cv.label("e", 146, 56)
E = cv.ax(159, 66, 18, 42)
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
E.text(0.5, 1.43, f"mother vs father\np = {p_dd_cg:.2f} (C>G)\np = {p_dd_ca:.2f} (C>A)", ha="center", va="top", fontsize=4.8,
       linespacing=1.05)
cv.text(152, 59.5, "deCODE parent of origin", fontsize=SMALL_PT, color=C["muted"])

cv.save("fig3_germline")
