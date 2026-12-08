"""Extended Data Figure 1 — Stage-0 pan-cancer pairwise interaction atlas across 11
mutational processes, external-tumour effect-size replication, and the POLE
downstream-only footprint. Adapted (re-drawn, not copied) from panels a-c of the
WEFT v1 atlas figure; WEFT v1 panel d (10.3-bp nucleosome wave) is deliberately
excluded (reserved for weft-phase). Deterministic; reads only committed artifacts.

Inputs (byte-identical copies of WEFT v1 benchmarks/results/, see weft_v1_discovery/README.md)
  weft_v1_discovery/results/a1_nonpcawg/wgs_dd/*.order2.tsv        (11 contrasts, external WGS)
  weft_v1_discovery/results/a1_nonpcawg/wes_dd/WES_SBS10a_vs_SBS5_C.{order1,order2}.tsv, .summary.json
  weft_v1_discovery/results/p5_pcawg/p5_confirmed_order2.tsv       (PCAWG validation, 244 confirmed pairs)
  weft_v1_discovery/results/a1_nonpcawg/wgs_scan/*.order2.tsv      (external WGS per-process scans)
"""
from __future__ import annotations

import csv

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import figstyle as fs
from figstyle import ANNOT_PT, AX_LABEL_PT, C, SMALL_PT, TICK_PT

R = fs.ROOT / "weft_v1_discovery" / "results"


def rd(p):
    with open(p) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# Orientation hues for this figure (upstream / spanning / downstream of the mutated base)
UP, SPAN, DOWN = C["sky"], "#555555", C["accent"]


def side_col(o1, o2):
    return UP if o2 < 0 else (DOWN if o1 > 0 else SPAN)


# ---- panel a data ------------------------------------------------------------
TILES = [  # (title, subtitle baseline, file, expected n sig, expected max G2, title colour)
    ("SBS2", "APOBEC · vs SBS5", "wgs_dd/SBS2_vs_SBS5_C", 11, 276, C["sbs2"]),
    ("SBS13", "APOBEC · vs SBS5", "wgs_dd/SBS13_vs_SBS5_C", 7, 251, C["sbs13"]),
    ("SBS7a", "UV light · vs SBS5", "wgs_dd/SBS7a_vs_SBS5_C", 15, 424, C["ink"]),
    ("SBS4", "tobacco · vs SBS5", "wgs_dd/SBS4_vs_SBS5_C", 4, 177, C["ink"]),
    ("SBS18", "oxidative · vs SBS5", "wgs_dd/SBS18_vs_SBS5_C", 4, 177, C["ink"]),
    ("SBS17a", "T>C, cause unknown · vs SBS3", "wgs_dd/SBS17a_vs_SBS3_T", 34, 676, C["ink"]),
    ("SBS17b", "T>G, cause unknown · vs SBS3", "wgs_dd/SBS17b_vs_SBS3_T", 58, 788, C["ink"]),
    ("SBS28", "T>G, cause unknown · vs SBS3", "wgs_dd/SBS28_vs_SBS3_T", 9, 119, C["ink"]),
    ("SBS22", "aristolochic acid · vs SBS3", "wgs_dd/SBS22_vs_SBS3_T", 5, 312, C["ink"]),
    ("MMR-deficient", "T-centred sites · vs SBS3", "wgs_dd/MMR_MSI_T_vs_SBS3_T", 48, 248, C["ink"]),
    ("POLE (SBS10a)", "exomes · vs SBS5", "wes_dd/WES_SBS10a_vs_SBS5_C", 5, 67, C["ink"]),
    ("SBS1 vs SBS5", "negative control", "wgs_dd/SBS1_vs_SBS5_C", 0, 0, C["ctrl_dark"]),
]
atlas = []
for title, sub, f, n_exp, mx_exp, tcol in TILES:
    rows = [r for r in rd(R / "a1_nonpcawg" / f"{f}.order2.tsv") if r["excluded"] != "1"]
    assert len(rows) == 378, (f, len(rows))
    sig = sorted(((int(r["off1"]), int(r["off2"]), float(r["g2_dd"])) for r in rows if float(r["p_adj"]) <= 0.05),
                 key=lambda t: t[2])
    mx = max((s[2] for s in sig), default=0.0)
    assert len(sig) == n_exp and round(mx) == mx_exp, (f, len(sig), mx)
    atlas.append((title, sub, sig, mx, tcol))
G_LO, G_HI = 20.0, 1000.0  # common log-G2 scale for arc height


def arc_h(g, hmax):
    return hmax * (0.18 + 0.82 * np.clip((np.log10(g) - np.log10(G_LO)) / (np.log10(G_HI) - np.log10(G_LO)), 0, 1))


# ---- panel b data ------------------------------------------------------------
conf = [r for r in rd(R / "p5_pcawg" / "p5_confirmed_order2.tsv") if r["confirmed"] == "True"]
assert len(conf) == 244
scan, xs, ys, rep, coh = {}, [], [], [], []
no_scan = set()
for r in conf:
    c = r["cohort"]
    p = R / "a1_nonpcawg" / "wgs_scan" / f"{c}.order2.tsv"
    if not p.exists():
        no_scan.add(c)
        continue
    if c not in scan:
        scan[c] = {(int(x["off1"]), int(x["off2"])): x for x in rd(p) if x["excluded"] != "1"}
    k = (int(r["off1"]), int(r["off2"]))
    if k not in scan[c]:
        continue
    a, b = float(r["kl2_val"]), float(scan[c][k]["kl_2"])
    if a > 0 and b > 0:
        xs.append(a), ys.append(b), rep.append(float(scan[c][k]["p_adj"]) <= 0.05), coh.append(c)
xs, ys, rep = np.array(xs), np.array(ys), np.array(rep)
r_log = float(np.corrcoef(np.log10(xs), np.log10(ys))[0, 1])
med = float(np.median(ys / xs))
n_unrep = int((~rep).sum())
n_noscan = sum(1 for r in conf if r["cohort"] in no_scan)
assert len(xs) == 232 and round(r_log, 3) == 0.908 and round(med, 2) == 0.89 and n_unrep == 13
assert no_scan == {"SBS12", "SBS36", "SBS40_C"} and n_noscan == 12

# ---- panel c data ------------------------------------------------------------
summ = fs.load("weft_v1_discovery/results/a1_nonpcawg/wes_dd/WES_SBS10a_vs_SBS5_C.summary.json")
thr1 = summ["gpd_o1"]["threshold"]
o1 = [r for r in rd(R / "a1_nonpcawg/wes_dd/WES_SBS10a_vs_SBS5_C.order1.tsv") if r["excluded"] != "1"]
off1 = np.array([int(r["offset"]) for r in o1])
g1 = np.array([float(r["g2_dd"]) for r in o1])
s1 = np.array([float(r["p_adj"]) <= 0.05 for r in o1])
assert int(s1.sum()) == summ["sig_005_o1"] == 17 and abs(thr1 - 11.091962) < 1e-6
pole_rows = [r for r in rd(R / "a1_nonpcawg/wes_dd/WES_SBS10a_vs_SBS5_C.order2.tsv") if r["excluded"] != "1"]
n_up = sum(1 for r in pole_rows if int(r["off2"]) < 0)
n_dn = sum(1 for r in pole_rows if int(r["off1"]) > 0)
n_sp = len(pole_rows) - n_up - n_dn
pole_sig = atlas[10][2]
assert (n_up, n_sp, n_dn) == (91, 196, 91) and len(pole_sig) == summ["sig_005_o2"] == 5
assert all(o1_ > 0 for o1_, _, _ in pole_sig) and max(o2_ for _, o2_, _ in pole_sig) == 6
g_at = dict(zip(off1, g1))

# ---- legend ------------------------------------------------------------------
LEG = [
    ("", "Exploratory, Stage 0 work carried over from the earlier WEFT v1 study. It came before, and motivated, the pre-registered tests in the "
     "main figures, and is shown here only as background. Each process is compared with a matched baseline process that mutates the same "
     "central base (C-centred processes against clock-like SBS5; T-centred ones against SBS3). A pairwise interaction means that the bases at "
     "two flank positions jointly change how often the process strikes, beyond what each position does on its own. Positions ±1 are left out "
     "because they are part of the signature's own trinucleotide definition."),
    ("a,", "One tile per process, all in tumours outside PCAWG (external whole genomes; POLE from external exomes). The horizontal line is the "
     "±15 bp window around the mutated base (dark block, offset 0). Each arc joins two positions whose interaction survives genome-wide "
     "family-wise error control (FWER ≤ 0.05, 378 pairs tested per tile). Taller, thicker arcs = larger G² (likelihood-ratio strength), on "
     f"one log scale shared by all tiles (key in the last tile). Arc colour: both positions upstream (blue), both downstream (orange), or one "
     "either side (grey). Processes differ in how many pairs they show (4 to 58), how far the arcs reach, and which side they sit on. The "
     "SBS1-vs-SBS5 control, two clock-like processes, gives no pairs at all."),
    ("b,", f"Each dot is one pair confirmed on held-out PCAWG validation donors, placed by its interaction strength there (x) and in the "
     f"external tumours (y). Strength is the interaction-only part of the Kullback–Leibler divergence (KL$_2$, nats), an effect size rather than a significance score, so it does not grow with "
     f"cohort size. Points on the dashed 1:1 line would have identical strength in both cohorts; the dotted line marks the median ratio "
     f"({med:.2f}×). Open red rings: {n_unrep} pairs not significant in the external scan. Of the 244 confirmed pairs, {n_noscan} "
     f"(SBS12, SBS36, SBS40) have no external scan to compare with and are not shown."),
    ("c,", f"POLE exonuclease-domain mutations (SBS10a) against SBS5, external exomes. Top: each single flank position tested on its own "
     f"(order 1; coloured = FWER ≤ 0.05; dashed line = permutation cutoff, G² = {thr1:.1f}). {int(s1.sum())} positions on both sides of the "
     f"mutated base are enriched, with the strongest at −2. Bottom: the pairwise test. All 5 significant pairs lie downstream, within +2..+6, "
     f"although 91 upstream, {n_sp} straddling and 91 downstream pairs were tested. Bilateral single-position enrichment with "
     "downstream-only pairs is the pattern that motivated the polymerase-barrier tests in Fig. 2."),
]

cv = fs.Canvas(panel_h_mm=142, legend=LEG,
               title="Extended Data Fig. 1 | Stage-0 pan-cancer flank-interaction atlas, external replication and POLE footprint.")
fig = cv.fig

# ===== panel a =================================================================
cv.label("a", 2, 2)
cv.text(8, 2.6, "Pairwise flank interactions in external tumours, 11 mutational processes + control (±15 bp, common scale)",
        fontsize=AX_LABEL_PT, style="italic")
fs.stage_tag(fig, cv.fx(139.5), cv.fy(4.4), "Stage 0 · exploratory", C["ctrl_dark"])
X0, Y0, TW, TH, GX, GY = 6.0, 9.0, 41.5, 21.0, 2.3, 3.2
HMAX = 15.0
for idx, (title, sub, sig, mx, tcol) in enumerate(atlas):
    rr, cc = divmod(idx, 4)
    x, y = X0 + cc * (TW + GX), Y0 + rr * (TH + GY)
    is_ctrl = idx == 11
    A = cv.ax(x, y, TW, TH)
    A.set_xlim(-17, 17)
    A.set_ylim(-3.6, 21.6)
    A.set_xticks([]), A.set_yticks([])
    for sp in A.spines.values():
        sp.set_color(C["faint"]), sp.set_linewidth(0.4)
    if is_ctrl:
        A.set_facecolor("#F4F4F4")
    A.plot([-15, 15], [0, 0], color=C["ink"], lw=0.6, zorder=3)
    A.add_patch(Rectangle((-0.5, -0.7), 1.0, 1.4, fc=C["ink"], ec="none", zorder=4))
    for tk in (-15, -10, -5, 5, 10, 15):
        A.plot([tk, tk], [-0.45, 0.45], color=C["ink"], lw=0.4, zorder=3)
    for tk in (-15, 0, 15):
        A.text(tk, -1.1, "0" if tk == 0 else f"{tk:+d}".replace("-", "−"), ha="center", va="top",
               fontsize=SMALL_PT - 0.6, color=C["muted"])
    for o1_, o2_, g in sig:
        f = arc_h(g, HMAX) / HMAX
        fs.pair_arc(A, o1_, o2_, arc_h(g, HMAX), side_col(o1_, o2_), lw=0.35 + 1.1 * f, alpha=0.45 + 0.5 * f,
                    z=2 + f)
    A.text(-16.2, 21.0, title, ha="left", va="top", fontsize=ANNOT_PT, fontweight="bold", color=tcol)
    A.text(-16.2, 17.7, sub, ha="left", va="top", fontsize=SMALL_PT - 0.4, color=C["muted"])
    cnt = f"{len(sig)} pairs" if sig else "0 pairs"
    A.text(16.2, 21.0, cnt, ha="right", va="top", fontsize=ANNOT_PT, color=C["ink"],
           fontweight="bold" if not is_ctrl else "normal")
    if sig:
        A.text(16.2, 17.7, f"max G² {mx:,.0f}", ha="right", va="top", fontsize=SMALL_PT - 0.4, color=C["muted"])
    if is_ctrl:  # shared height key
        for gref, xc in ((30, -9.0), (100, -2.0), (300, 5.0), (1000, 12.0)):
            h = arc_h(gref, HMAX)
            fs.pair_arc(A, xc - 2.2, xc + 2.2, h, C["ctrl"], lw=0.35 + 1.1 * h / HMAX, alpha=0.9)
            A.text(xc, h + 0.4, f"{gref:,}", ha="center", va="bottom", fontsize=SMALL_PT - 0.6, color=C["ctrl_dark"])
        A.text(-16.2, 15.2, "arc-height key (G²)", ha="left", va="top", fontsize=SMALL_PT - 0.4, color=C["ctrl_dark"],
               style="italic")
# orientation key under the grid
ky = Y0 + 3 * TH + 2 * GY + 2.6
K = cv.blank(X0, ky - 1.5, 172, 3.2)
kx = 0.0
for lab, col in (("both positions upstream (−)", UP), ("one either side", SPAN), ("both downstream (+)", DOWN)):
    K.plot([kx, kx + 4.5], [1.6, 1.6], color=col, lw=1.3, solid_capstyle="round")
    K.text(kx + 5.6, 1.6, lab, va="center", fontsize=ANNOT_PT, color=C["ink"])
    kx += 40
K.text(172, 1.6, "offsets in bp from the mutated base (dark block); ±1 excluded", ha="right", va="center",
       fontsize=ANNOT_PT, color=C["muted"], style="italic")

# ===== panel b =================================================================
by = 89.0
cv.label("b", 2, by - 4.5)
cv.text(8, by - 3.9, "Effect sizes replicate in external tumours", style="italic")
B = cv.ax(17, by + 1.5, 46, 44)
lo, hi = 7e-5, 6e-2
B.plot([lo, hi], [lo, hi], color=C["ink"], lw=0.7, ls="--", zorder=2)
B.plot([lo, hi], [lo * med, hi * med], color=C["muted"], lw=0.6, ls=":", zorder=2)
B.scatter(xs[rep], ys[rep], s=7, c=C["rc_even"], alpha=0.55, edgecolor="white", lw=0.2, zorder=3)
B.scatter(xs[~rep], ys[~rep], s=11, facecolors="none", edgecolors=C["fail"], lw=0.7, zorder=4)
B.set_xscale("log"), B.set_yscale("log")
B.set_xlim(lo, hi), B.set_ylim(lo, hi)
B.set_aspect("equal")
fs.despine(B)
B.tick_params(labelsize=TICK_PT, length=2, width=0.5)
B.set_xlabel("PCAWG validation KL$_2$ (nats)", fontsize=AX_LABEL_PT)
B.set_ylabel("external tumours KL$_2$ (nats)", fontsize=AX_LABEL_PT)
B.text(0.04, 0.97, f"n = {len(xs)} pairs\nlog–log r = {r_log:.3f}\nmedian ratio {med:.2f}×", transform=B.transAxes,
       ha="left", va="top", fontsize=ANNOT_PT, color=C["ink"], linespacing=1.25)
B.text(0.97, 0.86, "1:1", transform=B.transAxes, ha="right", fontsize=SMALL_PT, color=C["ink"])
B.legend(handles=[Line2D([], [], ls="none", marker="o", ms=3, mfc=C["rc_even"], mec="white", alpha=0.7,
                         label="replicated"),
                  Line2D([], [], ls="none", marker="o", ms=3.4, mfc="none", mec=C["fail"], mew=0.7,
                         label=f"not replicated ({n_unrep})")],
         loc="lower right", frameon=False, fontsize=ANNOT_PT, handletextpad=0.2, borderaxespad=0.2)

# ===== panel c =================================================================
cx, cw = 84.0, 92.0
cv.label("c", 72, by - 4.5)
cv.text(78, by - 3.9, "POLE: single positions enriched on both sides, pairs only downstream", style="italic")
Ct = cv.ax(cx, by + 1.5, cw, 27)
cols = [(UP if o < 0 else DOWN) if s else C["faint"] for o, s in zip(off1, s1)]
Ct.bar(off1, g1, width=0.72, color=cols, edgecolor="none", zorder=3)
Ct.set_yscale("symlog", linthresh=30, linscale=0.6)
Ct.axhline(thr1, color=C["ink"], lw=0.6, ls="--", zorder=2)
Ct.set_xlim(-15.8, 15.8), Ct.set_ylim(0, 6000)
Ct.set_yticks([0, 10, 30, 100, 1000])
Ct.set_yticklabels(["0", "10", "30", "100", "1,000"])
Ct.set_xticks([])
fs.despine(Ct, bottom=False)
Ct.spines["bottom"].set_visible(False)
Ct.tick_params(labelsize=TICK_PT, length=2, width=0.5)
Ct.set_ylabel("single-position G²", fontsize=AX_LABEL_PT)
for o, dx in ((-2, 0), (-4, 0), (2, 0), (3, 0.3)):
    Ct.text(o + dx, g_at[o] * 1.18, f"{g_at[o]:,.0f}", ha="center", va="bottom", fontsize=SMALL_PT - 0.4,
            color=UP if o < 0 else DOWN)
Ct.text(15.5, thr1 * 1.15, f"cutoff {thr1:.1f}", ha="right", va="bottom", fontsize=SMALL_PT - 0.4, color=C["ink"])
Ct.text(-15.4, 3500, f"{int((s1 & (off1 < 0)).sum())} upstream", ha="left", va="top", fontsize=ANNOT_PT, color=UP,
        fontweight="bold")
Ct.text(15.4, 3500, f"{int((s1 & (off1 > 0)).sum())} downstream", ha="right", va="top", fontsize=ANNOT_PT,
        color=DOWN, fontweight="bold")
Ct.text(0, 3500, "order 1", ha="center", va="top", fontsize=SMALL_PT, color=C["muted"], style="italic")

Cb = cv.ax(cx, by + 30.0, cw, 15)
Cb.set_xlim(-15.8, 15.8), Cb.set_ylim(-5.6, 6.6)
Cb.axis("off")
Cb.plot([-15, 15], [0, 0], color=C["ink"], lw=0.6)
Cb.add_patch(Rectangle((-0.5, -0.45), 1.0, 0.9, fc=C["ink"], ec="none", zorder=4))
for tk in range(-15, 16, 5):
    Cb.plot([tk, tk], [-0.35, 0.35], color=C["ink"], lw=0.4)
    Cb.text(tk, -0.7, "0" if tk == 0 else f"{tk:+d}".replace("-", "−"), ha="center", va="top", fontsize=TICK_PT)
Cb.text(0, -2.6, "offset from mutated C (bp)", ha="center", va="top", fontsize=AX_LABEL_PT)
for o1_, o2_, g in pole_sig:
    fs.pair_arc(Cb, o1_, o2_, 1.2 + 1.3 * (o2_ - o1_), DOWN, lw=1.1, z=3)
Cb.text(15.4, 5.6, "5 significant pairs, all within +2..+6", ha="right", va="top", fontsize=ANNOT_PT,
        color=DOWN, fontweight="bold")
Cb.text(-15.4, 5.6, "order 2", ha="left", va="top", fontsize=SMALL_PT, color=C["muted"], style="italic")
for lab, xc, col in ((f"0 / {n_up} upstream", -9.0, UP), (f"0 / {n_sp} straddling", -2.2, SPAN)):
    Cb.text(xc, 2.6, lab, ha="center", va="center", fontsize=SMALL_PT, color=col)
Cb.text(11.8, 2.6, f"5 / {n_dn} downstream", ha="center", va="center", fontsize=SMALL_PT, color=DOWN)

cv.save("edfig1_pancancer_atlas")
