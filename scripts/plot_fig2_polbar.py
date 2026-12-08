"""Figure 2 — WEFT-PolBar: pan-signature generalisation of the (+2,+3)/(-3,-2)
RC-odd interaction, unseen-sample attribution, and calibrated anti-mixture
falsification.  Deterministic; reads only committed artifacts.

Inputs
  polbar/results/vault_final_audit3_results.json   (nonPCAWG WGS + 1000G chr20)
  polbar/results/val_dev_audit2_results.json       (PCAWG VAL_DEV, context markers + H3)
"""
from __future__ import annotations

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import figstyle as fs
from figstyle import ANNOT_PT, C, SMALL_PT

V = fs.load("polbar/results/vault_final_audit3_results.json")
VD = fs.load("polbar/results/val_dev_audit2_results.json")
NP = V["nonpcawg"]

# ---------------------------------------------------------------- data
H1A = NP["H1a_class_arms"]
H1C = NP["H1c_single_trinuc_arms"]
H4 = V["H4_1000g_chr20_sbs5_transfer"]
H1B = NP["H1b_purity_arms"]
H2 = NP["H2_unseen_sample_gamma_te"]
H3 = NP["H3_polarity_correlation"]
H3v = VD["pcawg"]["H3_polarity_correlation"]
assert H3["status"].startswith("OMITTED_WITHDRAWN")
vd_h1b = VD["pcawg"]["H1b_purity_arms"]["arms"]


def pretty(arm: str) -> str:
    a = arm.replace("__p23", " (+2,+3)").replace("__m32", " (−3,−2)")
    a = a.replace("_CTT>G", " CTT>G").replace("_TCC>T", " TCC>T").replace("_TCA>G", " TCA>G")
    a = a.replace("__p70", ", P≥0.70").replace("__p95", ", P≥0.95")
    return a


ledger = []  # (group, label, dLL, folds_str, pass)
for k, v in H1A["arms"].items():
    ledger.append(("H1a", pretty(k), v["dLL_M3_vs_M2"], v["folds_dLL_M3_vs_M2"], v["pass"]))
for k, v in H1C["arms"].items():
    ledger.append(("H1c", pretty(k), v["dLL_M3_vs_M2"], v["folds_dLL_M3_vs_M2"], v["pass"]))
for k, v in H4["cells"].items():
    ledger.append(("H4", "germline " + pretty(k), v["reanch_dLL_M3_vs_M2"], "", v["pass"]))

claims = []
for k, v in H1B["claim_arms"].items():
    m = v["matched_D95_purity"]
    o = v["runtime_calibrated_mixture_oracle"]
    fam = o["families"]
    draws_min = min(f["min_R_proj_matched"] for f in fam.values())
    draws_max = max(f["max_R_proj_matched"] for f in fam.values())
    nrep = sum(f["n_reps"] for f in fam.values())
    claims.append(dict(arm=k, R=m["R_proj_matched"], ci=m["R_proj_matched_ci95"], exp=o["max_expected_R_proj"],
                       dmin=draws_min, dmax=draws_max, nrep=nrep, ok=v["pass"], diag=False,
                       vd=vd_h1b[k]["matched_D95_purity"]["R_proj_matched"] if k in vd_h1b else None))
for k, v in H1B["diagnostic_non_claim_arms"].items():
    m = v["matched_D95_purity"]
    o = v["runtime_calibrated_mixture_oracle"]
    fam = o["families"]
    claims.append(dict(arm=k, R=m["R_proj_matched"], ci=m["R_proj_matched_ci95"], exp=o["max_expected_R_proj"],
                       dmin=min(f["min_R_proj_matched"] for f in fam.values()),
                       dmax=max(f["max_R_proj_matched"] for f in fam.values()),
                       nrep=sum(f["n_reps"] for f in fam.values()), ok=v["pass"], diag=True,
                       vd=vd_h1b[k]["matched_D95_purity"]["R_proj_matched"], vd_ci=vd_h1b[k]["matched_D95_purity"]["R_proj_matched_ci95"]))
assert all(c["nrep"] == 32 for c in claims)
sbs2 = next(c for c in claims if c["arm"].startswith("SBS2"))
sbs40 = H1A["arms"]["SBS40 C>A__p23"]
h2 = [(k, v) for k, v in H2["pairs"].items()]
auc_lo = min(v["gamma_te_AUC_frozen_dev_delta"] for _, v in h2)
auc_hi = max(v["gamma_te_AUC_frozen_dev_delta"] for _, v in h2)
ctl_lo = min(v["m2_zero_odd_ctrl_mean_AUC"] for _, v in h2)
ctl_hi = max(v["m2_zero_odd_ctrl_mean_AUC"] for _, v in h2)

LEG = [
    ("", "WEFT-PolBar asks whether one specific kind of neighbour-pair effect, the 'RC-odd' part of the (+2,+3) or (−3,−2) interaction, is a general "
     "feature of many mutational processes or just an artefact of mixing signatures. All data: nonPCAWG tumours and 1000 Genomes chr20, analysed once "
     "after the analysis plan was frozen (VAULT_FINAL)."),
    ("a,", "The 16 possible base pairs at two flank positions are first stripped of single-position effects, leaving 9 numbers. A fixed reverse-complement "
     "symmetry splits these 9 into 6 'RC-even' and 3 'RC-odd' directions with no fitted weights. Models are nested: each adds one ingredient to the last."),
    ("b,", "Anti-mixture test. If the RC-odd signal came from contamination by other signatures, it should shrink in the purest samples (ratio R well below 1). "
     f"Grey bars: range of R across 32 simulated contaminated mixtures (ticks = expected value). Black: observed R with 95% CI, which stays near 1 and sits above "
     f"every simulated mixture except for SBS2, whose CI lower end ({sbs2['ci'][0]:.3f}) dips just below the highest draw ({sbs2['dmax']:.3f}). SBS2 donors are "
     "a subset of the SBS13 cohort, so SBS13/SBS2 count as one coupled breast APOBEC signal, independent of the primary SBS17b result. Open circles: earlier PCAWG VAL_DEV split."),
    ("c,", "Does adding the RC-odd term (M3 vs M2) predict held-out data better? Each dot is the gain in log-likelihood on unseen samples (log scale); "
     "H1a/H1c arms pass when the gain is positive in at least 4 of 5 cross-validation folds (right-hand numbers) and in a frozen-template transfer; "
     "H4 germline cells pass above +5 nats (dashed line). "
     f"SBS40 C>A is the one honest miss ({sbs40['folds_dLL_M3_vs_M2']} folds, n = {sbs40['n_mut']:,} mutations in {sbs40['K']} samples)."),
    ("d,", f"Can a frozen RC-odd template tell which process made a new sample's mutations? AUC {auc_lo:.2f}–{auc_hi:.2f} (bars = 95% CI) versus "
     f"{ctl_lo:.2f}–{ctl_hi:.2f} for control models with the RC-odd term set to zero (open circles; 0.5 = coin toss)."),
    ("Withdrawn.", f"A cross-signature correlation (H3) seen in the discovery split (ρ = {H3['dev_rho']:.2f}) shrank to {H3['val_dev_rho']:.2f} in VAL_DEV "
     f"(one-sided permutation p = {H3['val_dev_p_one_perm']:.2f}) and was withdrawn before the final test, so it is not claimed."),
]

cv = fs.Canvas(panel_h_mm=131, legend=LEG,
               title="Fig. 2 | The RC-odd flank interaction generalises across mutational processes and is not explained by signature mixing.")

# ================================================================ panel a — schematic
cv.label("a", 0, 0)
A = cv.blank(4, 1, 88, 57)
# mini strand with the two tested pairs
cell = 3.0
xs0 = 8
pos = [-5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5]
for i, o in enumerate(pos):
    x = xs0 + i * cell
    if o == 0:
        fs.base_cell(A, x, 3, cell, "N", fc="#444444", color="white", bold=True, fs=SMALL_PT)
    else:
        fc = "#FBE3D3" if o in (2, 3, -3, -2) else "#F1F1F1"
        A.add_patch(Rectangle((x, 3), cell, cell, fc=fc, ec="white", lw=0.5))
    A.text(x + cell / 2, 7.5, f"{o:+d}".replace("-", "−") if o else "0", ha="center", va="top", fontsize=4.6, color=C["muted"])
A.text(xs0 + len(pos) * cell + 1.5, 4.5, "mutated base and the two tested flank pairs\n(−3,−2) and (+2,+3)", fontsize=SMALL_PT,
       va="center", color=C["ink"], linespacing=1.1)
# 4x4 -> 3x3 -> 6 + 3
gx, gy, gs = 4, 15, 2.6
for r in range(4):
    for c in range(4):
        A.add_patch(Rectangle((gx + c * gs, gy + r * gs), gs, gs, fc="#E7E7E7", ec="white", lw=0.5))
A.text(gx + 2 * gs, gy + 4 * gs + 1.3, "16 base pairs", ha="center", va="top", fontsize=SMALL_PT)
fs.arrow(A, gx + 4 * gs + 1.2, gy + 2 * gs, gx + 4 * gs + 9.5, gy + 2 * gs, ms=4)
A.text(gx + 4 * gs + 5.3, gy + 2 * gs - 1.2, "remove\nsingle-site\neffects", ha="center", va="bottom", fontsize=4.6, color=C["muted"],
       linespacing=1.0)
hx = gx + 4 * gs + 10.5
for r in range(3):
    for c in range(3):
        A.add_patch(Rectangle((hx + c * gs, gy + 0.5 * gs + r * gs), gs, gs, fc="#BDBDBD", ec="white", lw=0.5))
A.text(hx + 1.5 * gs, gy + 4 * gs + 1.3, "9-df interaction", ha="center", va="top", fontsize=SMALL_PT)
fs.arrow(A, hx + 3 * gs + 1.2, gy + 2 * gs, hx + 3 * gs + 9.5, gy + 2 * gs, ms=4)
A.text(hx + 3 * gs + 5.3, gy + 2 * gs - 1.2, "reverse-\ncomplement\nsymmetry", ha="center", va="bottom", fontsize=4.6, color=C["muted"],
       linespacing=1.0)
ex = hx + 3 * gs + 10.5
for i in range(6):
    A.add_patch(Rectangle((ex + (i % 3) * gs, gy - 0.4 + (i // 3) * gs), gs, gs, fc=C["rc_even"], ec="white", lw=0.5))
for i in range(3):
    A.add_patch(Rectangle((ex + i * gs, gy + 2.9 * gs), gs, gs, fc=C["rc_odd"], ec="white", lw=0.5))
A.text(ex + 3 * gs + 1.2, gy + 0.6 * gs, "RC-even (6 df)\nsymmetric under\nstrand swap", fontsize=SMALL_PT, va="center", color=C["rc_even"],
       linespacing=1.05)
A.text(ex + 3 * gs + 1.2, gy + 3.4 * gs, "RC-odd (3 df)\nflips sign under\nstrand swap", fontsize=SMALL_PT, va="center", color=C["rc_odd"],
       fontweight="bold", linespacing=1.05)
# nested model ladder
ly = 41
labels = [("M0", "pentanucleotide\nopportunity"), ("M1", "+ single-site\nflanks"), ("M2", "+ RC-even\n(6 df)"), ("M3", "+ RC-odd\n(3 df)")]
bw, gap = 14.6, 3.0
for i, (m, d) in enumerate(labels):
    x = 2 + i * (bw + gap)
    ec = C["rc_odd"] if m == "M3" else (C["rc_even"] if m == "M2" else C["ink"])
    fs.box(A, x, ly, bw, 9.6, "", fc="white", ec=ec, lw=0.7 if m in ("M2", "M3") else 0.5)
    A.text(x + bw / 2, ly + 2.2, m, ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold", color=ec)
    A.text(x + bw / 2, ly + 6.3, d, ha="center", va="center", fontsize=4.7, linespacing=1.0)
    if i:
        A.text(x - gap / 2, ly + 4.8, "⊂", ha="center", va="center", fontsize=ANNOT_PT, family="DejaVu Sans")
fs.box(A, 2 + 4 * (bw + gap) - 0.6, ly, 13.8, 9.6, "", fc="#F6F6F6", ec=C["ctrl_dark"], style=(0, (2, 1)))
A.text(2 + 4 * (bw + gap) + 6.3, ly + 2.2, "mixG", ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold", color=C["ctrl_dark"])
A.text(2 + 4 * (bw + gap) + 6.3, ly + 6.3, "mixture,\nnested in M3", ha="center", va="center", fontsize=4.7, linespacing=1.0)
A.text(2, ly - 2.2, "nested models compared on held-out samples", fontsize=SMALL_PT, color=C["muted"], va="bottom")

# ================================================================ panel b — purity retention vs mixture ceiling
cv.label("b", 97, 0)
B = cv.ax(130, 13, 46, 38)
rows = claims
yy = np.arange(len(rows))[::-1].astype(float)
yy[-1] -= 0.35  # separate diagnostic row
B.axvline(1.0, color=C["faint"], lw=0.6, zorder=0)
B.text(1.0, len(rows) - 0.35, "full retention", fontsize=SMALL_PT, color=C["muted"], ha="center", va="bottom")
for y, r in zip(yy, rows):
    B.add_patch(Rectangle((r["dmin"], y - 0.22), r["dmax"] - r["dmin"], 0.44, fc="#D9D9D9", ec="none", zorder=1))
    B.plot([r["exp"]] * 2, [y - 0.3, y + 0.3], color=C["ctrl_dark"], lw=0.9, zorder=2)
    col = C["ctrl_dark"] if r["diag"] else C["ink"]
    B.errorbar(r["R"], y, xerr=[[r["R"] - r["ci"][0]], [r["ci"][1] - r["R"]]], fmt="o", ms=3.2, color=col, elinewidth=0.9,
               capsize=1.2, capthick=0.6, zorder=4)
    if r["vd"] is not None:
        B.plot(r["vd"], y + 0.34, "o", ms=2.4, mfc="white", mec=col, mew=0.6, zorder=3)
    lab = pretty(r["arm"])
    B.text(0.165, y, lab + ("\n(diagnostic only)" if r["diag"] else ""), ha="right", va="center", fontsize=SMALL_PT,
           color=col, linespacing=1.0, transform=B.get_yaxis_transform() if False else B.transData)
B.set_xlim(0.2, 1.32)
B.set_ylim(-0.95, len(rows) - 0.1)
B.set_yticks([])
B.spines["left"].set_visible(False)
B.set_xlabel("signal retained in purest samples, R\n(P ≥ 0.95 vs P ≥ 0.70; 1 = no loss)", linespacing=1.1)
B.set_xticks([0.4, 0.6, 0.8, 1.0, 1.2])
vd7 = next(r for r in rows if r["diag"])
B.text(vd7["vd"] - 0.03, yy[-1] + 0.40, f"VAL_DEV {vd7['vd']:.3f} (failed)", fontsize=4.8, color=C["ctrl_dark"], va="center",
       ha="right")
h = [Rectangle((0, 0), 1, 1, fc="#D9D9D9", ec="none", label="32 simulated mixtures"),
     Line2D([], [], color=C["ctrl_dark"], lw=0.9, label="mixture expectation"),
     Line2D([], [], color=C["ink"], marker="o", ms=3, lw=0, label="observed (VAULT_FINAL)"),
     Line2D([], [], color=C["ink"], marker="o", ms=2.4, mfc="white", lw=0, label="PCAWG VAL_DEV")]
B.legend(handles=h, loc="lower center", bbox_to_anchor=(0.2, 1.06), ncol=2, frameon=False, fontsize=SMALL_PT, handlelength=1.4,
         columnspacing=0.8, labelspacing=0.3, borderaxespad=0)

# ================================================================ panel c — generalisation ledger
cv.label("c", 0, 63)
Cc = cv.ax(44, 66, 40, 58)
groups = [("H1a", "signature classes, nonPCAWG"), ("H1c", "single trinucleotide, nonPCAWG"), ("H4", "germline, 1000G chr20")]
y = 1.2
ys, yl = [], []
group_spans = {}
for g, _ in groups:
    items = [r for r in ledger if r[0] == g]
    start = y
    for r in items:
        ys.append(y)
        yl.append(r)
        y += 1
    group_spans[g] = (start, y - 1)
    y += 1.5
ys = np.array(ys)
for yv, r in zip(ys, yl):
    col = C["ink"] if r[4] else C["fail"]
    Cc.plot([3.6, r[2]], [yv, yv], color=C["band"], lw=1.6, zorder=1, solid_capstyle="butt")
    Cc.plot(r[2], yv, "o", ms=3.0, color=col, zorder=3, mec="white", mew=0.3)
    Cc.text(3.6, yv, r[1], ha="right", va="center", fontsize=SMALL_PT, color=col, transform=Cc.transData)
    Cc.text(1.03, yv, r[3] if r[3] else "–", ha="left", va="center", fontsize=SMALL_PT, color=col,
            transform=Cc.get_yaxis_transform())
Cc.text(1.03, -1.1, "folds", ha="left", va="center", fontsize=SMALL_PT, color=C["muted"], transform=Cc.get_yaxis_transform())
Cc.set_xscale("log")
Cc.set_xlim(3.6, 6000)
Cc.set_ylim(ys.max() + 0.7, -1.7)
Cc.set_yticks([])
Cc.spines["left"].set_visible(False)
Cc.set_xlabel("held-out gain, M3 vs M2 (nats)")
Cc.set_xticks([5, 10, 100, 1000])
Cc.set_xticklabels(["5", "10", "100", "1,000"])
for g, txt in groups:
    a, b = group_spans[g]
    Cc.text(-1.0, a - 0.95, f"{g} · " + txt.replace("\n", " "), transform=Cc.get_yaxis_transform(), ha="left", va="center",
            fontsize=SMALL_PT, fontweight="bold", color=C["ink"])
h4a, h4b = group_spans["H4"]
Cc.plot([5.0, 5.0], [h4a - 0.5, h4b + 0.5], color=C["ctrl_dark"], lw=0.6, ls=(0, (2, 1.5)), zorder=0)
Cc.text(5.4, h4a - 0.95, "H4 threshold (+5 nats)", fontsize=4.6, color=C["ctrl_dark"], va="center", ha="left")
p1 = H1A["pass_count"], H1A["total"]
p3 = H1C["pass_count"], H1C["total"]
p4 = H4["pass_count"], H4["total"]
cv.text(4, 125.5, f"H1a {p1[0]}/{p1[1]} · H1c {p3[0]}/{p3[1]} · H4 {p4[0]}/{p4[1]} pass", fontsize=SMALL_PT, color=C["ink"], fontweight="bold")

# ================================================================ panel d — H2 attribution AUC
cv.label("d", 97, 63)
D = cv.ax(124, 70, 30, 46)
names = {"SBS17b_vs_SBS5__T>G": "SBS17b vs SBS5\nT>G", "SBS17b_vs_SBS40__T>G": "SBS17b vs SBS40\nT>G",
         "SBS13_vs_SBS5__C>G": "SBS13 vs SBS5\nC>G", "SBS7a_vs_SBS2__C>T": "SBS7a vs SBS2\nC>T"}
yy = np.arange(len(h2))[::-1]
D.axvline(0.5, color=C["faint"], lw=0.6)
for y_, (k, v) in zip(yy, h2):
    a = v["gamma_te_AUC_frozen_dev_delta"]
    lo, hi = v["gamma_te_ci95"]
    D.errorbar(a, y_, xerr=[[a - lo], [hi - a]], fmt="o", ms=3.0, color=C["rc_odd"], elinewidth=0.9, capsize=1.2, capthick=0.6)
    D.plot(v["m2_zero_odd_ctrl_mean_AUC"], y_, "o", ms=3.0, mfc="white", mec=C["ctrl_dark"], mew=0.7)
    D.text(0.365, y_, names[k] + f"\nn = {v['nA']}/{v['nB']}", ha="right", va="center", fontsize=4.8, linespacing=1.0)
D.set_xlim(0.38, 1.0)
D.set_ylim(-0.6, len(h2) - 0.4)
D.set_yticks([])
D.spines["left"].set_visible(False)
D.set_xticks([0.5, 0.75, 1.0])
D.set_xlabel("AUC, unseen samples")
D.text(0.5, len(h2) - 0.45, "chance", ha="center", va="bottom", fontsize=4.8, color=C["muted"])
h = [Line2D([], [], color=C["rc_odd"], marker="o", ms=3, lw=0.9, label="frozen RC-odd\ntemplate"),
     Line2D([], [], color=C["ctrl_dark"], marker="o", ms=3, mfc="white", lw=0, label="control: RC-odd\nset to zero")]
D.legend(handles=h, loc="upper left", bbox_to_anchor=(1.02, 1.0), frameon=False, fontsize=SMALL_PT, handlelength=1.2,
         labelspacing=0.9, borderaxespad=0)

assert abs(H3v["spearman_rho"] - H3["val_dev_rho"]) < 1e-3

cv.save("fig2_polbar")
