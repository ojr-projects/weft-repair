"""Figure 2 — WEFT-PolBar: pan-signature generalisation of the (+2,+3)/(-3,-2)
RC-odd interaction, unseen-sample attribution, and calibrated anti-mixture
falsification.  Deterministic; reads only committed artefacts.

Inputs
  polbar/results/vault_final_audit3_results.json   (nonPCAWG WGS + 1000G chr20)
  polbar/results/val_dev_audit2_results.json       (PCAWG VAL_DEV, context markers + H3)
  polbar/results/v01_polbar_gate_steps1to3.json    (PCAWG DEV atlas: theta_9 per arm; exploratory)
"""
from __future__ import annotations

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Rectangle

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


# ---------------------------------------------------------------- V4 mechanics (re-implemented without scipy; parity-checked)
ATL = fs.load("polbar/results/v01_polbar_gate_steps1to3.json")["pcawg_dev_atlas"]["atlas"]
_CH = {"R": np.array([1, -1, 1, -1.0]), "S": np.array([-1, 1, 1, -1.0]), "K": np.array([-1, -1, 1, 1.0])}
_NAMES = ("RR", "SS", "KK", "RS", "SR", "RK", "KR", "SK", "KS")
Q_V4 = np.column_stack([0.25 * np.outer(_CH[n[0]], _CH[n[1]]).reshape(16) for n in _NAMES])
_s2 = 1 / np.sqrt(2)
B_EVEN = np.zeros((9, 6))
B_EVEN[0, 0] = B_EVEN[1, 1] = B_EVEN[2, 2] = 1
B_EVEN[[5, 6], 3] = [_s2, _s2]
B_EVEN[[3, 4], 4] = [_s2, -_s2]
B_EVEN[[7, 8], 5] = [_s2, -_s2]
B_ODD = np.zeros((9, 3))
B_ODD[[5, 6], 0] = [_s2, -_s2]
B_ODD[[3, 4], 1] = [_s2, _s2]
B_ODD[[7, 8], 2] = [_s2, _s2]
for _k, _v in ATL.items():  # parity with the stored RC-odd projections of every development-set arm
    _o = _v["opp_norm_full"]
    assert np.abs(B_ODD.T @ np.array(_o["theta_9"]) - np.array(_o["theta_odd_marg"])).max() < 1e-4, _k
EX = "SBS17b T>G"
th = np.array(ATL[EX]["opp_norm_full"]["theta_9"])
M_full = (Q_V4 @ th).reshape(4, 4)
M_even = (Q_V4 @ B_EVEN @ B_EVEN.T @ th).reshape(4, 4)
M_odd = (Q_V4 @ B_ODD @ B_ODD.T @ th).reshape(4, 4)
assert np.abs(M_full - M_even - M_odd).max() < 1e-9
IDX = {b: i for i, b in enumerate("ACGT")}
COMP = {"A": "T", "C": "G", "G": "C", "T": "A"}
cell1 = (IDX["G"], IDX["T"])           # (+2 = G, +3 = T)
cell2 = (IDX[COMP["T"]], IDX[COMP["G"]])  # strand swap -> (A, C)
assert abs(M_even[cell1] - M_even[cell2]) < 1e-9 and abs(M_odd[cell1] + M_odd[cell2]) < 1e-9
CONF_ARMS = {k.split("__")[0] for k in H1A["arms"]}
odd_share_ex = ATL[EX]["opp_norm_full"]["odd_share_of_T9"]

def mf(v):
    return f"{v:+.2f}".replace("-", "\u2212")


LEG = [
    ("", "Is the (+2,+3) / (−3,−2) neighbour-pair effect a general feature of many mutational processes, or an artefact of mixing signatures? "
     "The ledger (e) tests whether adding the strand-polar 'RC-odd' part improves prediction (M3 vs M2), the classifier (c) scores tumours on that part, and the confirmatory data (b, c, e) are external tumours outside PCAWG and 1000 Genomes chromosome 20, "
     "independent of all model fitting."),
    ("a)", f"How the split works, on real numbers. Left: DNA has two strands, so the same pair of neighbours can be read two ways; the base pair (G,T) at "
     f"(+2,+3) is (A,C) when read from the other strand. Right: the measured (+2,+3) interaction for SBS17b T>G (4×4 log-odds after removing "
     f"single-position effects; PCAWG development set) splits exactly into two tables. In the RC-even part, strand partners always carry the same value (outlined "
     f"pair: {mf(M_even[cell1])} and {mf(M_even[cell2])}); in the RC-odd part they always carry opposite values ({mf(M_odd[cell1])} and "
     f"{mf(M_odd[cell2])}). The split uses no fitted weights. Bottom: the nested models; each adds one ingredient to the last."),
    ("b)", "Anti-mixture test. If the RC-odd signal came from contamination by other signatures, it should shrink in the purest samples (ratio R well below 1). "
     f"Grey bars: range of R across 32 simulated contaminated mixtures (ticks = expected value). Black: observed R with 95% CI for SBS17b and SBS13, which stays near 1 and "
     f"sits above every simulated mixture. Dark grey rows are not counted as evidence: all SBS2 samples are also SBS13 samples and its CI lower end ({sbs2['ci'][0]:.3f}) dips "
     f"below the highest draw ({sbs2['dmax']:.3f}), and SBS7a lost its signal in held-out PCAWG donors. Open circles: held-out PCAWG donors."),
    ("c)", f"Can a frozen RC-odd template tell which process made a new sample's mutations? AUC {auc_lo:.2f}–{auc_hi:.2f} (orange, bars = 95% CI) versus "
     f"{ctl_lo:.2f}–{ctl_hi:.2f} for control models with the RC-odd term set to zero (open circles; 0.5 = coin toss)."),
    ("d)", f"Exploratory atlas of {len(ATL)} signature × mutation-class arms (PCAWG development set, used to choose the arms later tested). x: share of each arm's 9-number "
     "interaction carried by the 3 RC-odd directions; with no preference it would be about 1/3 (dashed). Filled = RC-odd term significant with "
     "donor-clustered errors (p < 0.05); dot area ~ number of mutations; orange = above 1/3, blue = below; bold = arms carried into the confirmatory test (e)."),
    ("e)", "Does adding the RC-odd term (M3 vs M2) predict held-out data better? Each dot is the gain in log-likelihood on unseen samples (log scale); "
     "signature-class and single-trinucleotide arms pass when the gain is positive in at least 4 of 5 cross-validation folds (right-hand numbers) and in a frozen-template transfer; "
     "germline cells pass above +5 nats (dashed line). "
     f"SBS40 C>A is the one honest miss ({sbs40['folds_dLL_M3_vs_M2']} folds, n = {sbs40['n_mut']:,} mutations in {sbs40['K']} samples). "
     f"A cross-signature correlation seen in the discovery split (ρ = {H3['dev_rho']:.2f}) shrank to {H3['val_dev_rho']:.2f} in held-out PCAWG donors "
     f"(one-sided permutation p = {H3['val_dev_p_one_perm']:.2f}) and is not claimed."),
]

cv = fs.Canvas(panel_h_mm=184, legend=LEG,
               title="Fig. 2 | The (+2,+3) flank interaction generalises across mutational processes and is not explained by simulated signature mixing.")
fig = cv.fig

# ================================================================ panel a — mechanics
cv.label("a", 0, 0)
A = cv.blank(3, 2, 58, 44)
ts = 6.2
x0 = 8.0
top = [("N", 0), ("A", 1), ("G", 2), ("T", 3)]
yt, yb = 9.0, 17.5
for i, (b, o) in enumerate(top):
    x = x0 + i * (ts + 0.6)
    if b == "N":
        fs.box(A, x, yt, ts, ts, "", fc="#444444", ec="none", r=0.5)
        A.text(x + ts / 2, yt + ts / 2, "T", ha="center", va="center", fontsize=ANNOT_PT + 0.4, color="white", fontweight="bold")
        fs.box(A, x, yb, ts, ts, "", fc="#9A9A9A", ec="none", r=0.5)
        A.text(x + ts / 2, yb + ts / 2, "A", ha="center", va="center", fontsize=ANNOT_PT + 0.4, color="white", fontweight="bold")
    else:
        fs.base_tile(A, x, yt, ts, b, fs=ANNOT_PT + 0.4)
        fs.base_tile(A, x, yb, ts, COMP[b], fs=ANNOT_PT + 0.4, alpha=0.6)
    A.text(x + ts / 2, yt - 0.9, "0" if o == 0 else f"+{o}", ha="center", va="bottom", fontsize=SMALL_PT, color=C["muted"])
A.text(x0 - 0.8, yt + ts / 2, "5′", ha="right", va="center", fontsize=SMALL_PT)
A.text(x0 - 0.8, yb + ts / 2, "3′", ha="right", va="center", fontsize=SMALL_PT)
xe = x0 + 4 * (ts + 0.6)
A.text(xe + 1.3, yt + ts / 2, "3′", ha="left", va="center", fontsize=SMALL_PT)
A.text(xe + 1.3, yb + ts / 2, "5′", ha="left", va="center", fontsize=SMALL_PT)
gx0 = x0 + 2 * (ts + 0.6) - 0.5
gx1 = x0 + 4 * (ts + 0.6) - 0.1
A.add_patch(FancyBboxPatch((gx0, yt - 0.5), gx1 - gx0, ts + 1.0, boxstyle="round,pad=0,rounding_size=0.8", fc="none", ec=C["ink"], lw=0.9))
A.add_patch(FancyBboxPatch((gx0, yb - 0.5), gx1 - gx0, ts + 1.0, boxstyle="round,pad=0,rounding_size=0.8", fc="none", ec=C["ink"], lw=0.9,
                           ls=(0, (2, 1))))
A.text(xe + 7.6, yt + ts / 2, "pair (G,T)\nread 5′→3′", fontsize=SMALL_PT, va="center", ha="left", linespacing=1.05, fontweight="bold")
A.text(xe + 7.6, yb + ts / 2, "other strand,\nread 5′→3′: (A,C)", fontsize=SMALL_PT, va="center", ha="left", linespacing=1.05,
       color=C["ctrl_dark"])
A.annotate("", xy=(xe + 6.3, yb + ts / 2), xytext=(xe + 6.3, yt + ts / 2), arrowprops=dict(arrowstyle="<|-|>", lw=0.7, color=C["ink"],
                                                                                            mutation_scale=5))
A.text(1, 28.8, "strand swap: (x, y) → (complement y, complement x)", fontsize=SMALL_PT, color=C["ink"], va="center")
A.text(1, 33.4, "RC-even: partners equal · RC-odd: partners opposite", fontsize=SMALL_PT, color=C["ink"], va="center")
A.text(1, 37.2, "9 interaction numbers = 6 RC-even + 3 RC-odd", fontsize=SMALL_PT, color=C["muted"], va="center")

# three real tables
vmax = 0.45
TS = 25.0
tx = [66, 102, 138]
ty = 8.0
titles = [(f"{EX} (+2,+3)\nmeasured interaction", C["ink"]), ("RC-even part\n6 directions", C["rc_even"]),
          ("RC-odd part\n3 directions", C["rc_odd"])]
for j, (M, (ttl, col)) in enumerate(zip((M_full, M_even, M_odd), titles)):
    ax_ = cv.ax(tx[j], ty, TS, TS)
    fs.tile4(ax_, M, vmax, fs=4.5, show_rows=True, show_cols=True)
    ax_.tick_params(labelsize=5.0, pad=0.8)
    ax_.set_title(ttl, fontsize=SMALL_PT, color=col, fontweight="bold", pad=2.5, linespacing=1.05)
    if j:
        for (r_, c_), ls in ((cell1, "-"), (cell2, "-")):
            ax_.add_patch(Rectangle((c_ - 0.5, r_ - 0.5), 1, 1, fc="none", ec=col, lw=1.6, ls=ls, zorder=5))
    else:
        for (r_, c_) in (cell1, cell2):
            ax_.add_patch(Rectangle((c_ - 0.5, r_ - 0.5), 1, 1, fc="none", ec=C["ink"], lw=1.2, zorder=5))
    if j == 0:
        ax_.set_ylabel("base at +2", fontsize=SMALL_PT, labelpad=1)
    ax_.set_xlabel("base at +3", fontsize=SMALL_PT, labelpad=1)
cv.text(tx[0] + TS + 4.4, ty + TS / 2 + 1.6, "=", fontsize=11, ha="center", va="center")
cv.text(tx[1] + TS + 4.4, ty + TS / 2 + 1.6, "+", fontsize=11, ha="center", va="center")
cv.text(tx[1] + TS / 2, ty + TS + 8.2, f"G,T {M_even[cell1]:+.2f}  =  A,C {M_even[cell2]:+.2f}".replace("-", "−"), fontsize=SMALL_PT,
        ha="center", color=C["rc_even"], fontweight="bold")
cv.text(tx[2] + TS / 2, ty + TS + 8.2, f"G,T {M_odd[cell1]:+.2f}  vs  A,C {M_odd[cell2]:+.2f}".replace("-", "−"), fontsize=SMALL_PT,
        ha="center", color=C["rc_odd"], fontweight="bold")
cv.text(tx[0] + TS / 2, ty + TS + 8.2, f"RC-odd share of signal: {odd_share_ex:.0%}", fontsize=SMALL_PT, ha="center", color=C["muted"])
ck = cv.ax(tx[2] + TS + 3.5, ty + 3, 1.6, TS - 6)
import matplotlib as _mpl  # noqa: E402
cb = _mpl.colorbar.ColorbarBase(ck, cmap=fs.lor_cmap(), norm=_mpl.colors.Normalize(-vmax, vmax))
cb.set_ticks([-0.4, 0, 0.4])
cb.set_ticklabels(["−0.4", "0", "+0.4"])
cb.ax.tick_params(labelsize=4.6, length=1.5, pad=0.8)
cb.outline.set_linewidth(0.3)

# nested model ladder
L = cv.blank(3, 47, 176, 13)
labels = [("M0", "pentanucleotide opportunity"), ("M1", "+ single-site flanks"), ("M2", "+ RC-even (6)"), ("M3", "+ RC-odd (3)")]
bw, gap = 30.0, 4.5
L.text(0, 1.2, "nested models compared on held-out samples:", fontsize=SMALL_PT, color=C["muted"], va="center")
for i, (m, d) in enumerate(labels):
    x = 1 + i * (bw + gap)
    ec = C["rc_odd"] if m == "M3" else (C["rc_even"] if m == "M2" else C["ink"])
    fs.box(L, x, 3.5, bw, 8.5, "", fc="white", ec=ec, lw=0.8 if m in ("M2", "M3") else 0.5)
    L.text(x + bw / 2, 5.9, m, ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold", color=ec)
    L.text(x + bw / 2, 9.6, d, ha="center", va="center", fontsize=SMALL_PT)
    if i:
        L.text(x - gap / 2, 7.75, "⊂", ha="center", va="center", fontsize=ANNOT_PT + 1, family="DejaVu Sans")
xm = 1 + 4 * (bw + gap)
fs.box(L, xm, 3.5, 34, 8.5, "", fc="#F6F6F6", ec=C["ctrl_dark"], style=(0, (2, 1)))
L.text(xm + 17, 5.9, "mixG", ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold", color=C["ctrl_dark"])
L.text(xm + 17, 9.6, "signature mixture, nested in M3", ha="center", va="center", fontsize=SMALL_PT)
L.text(xm - gap / 2, 7.75, "⊃", ha="center", va="center", fontsize=ANNOT_PT + 1, family="DejaVu Sans")

# ================================================================ panel b — purity retention vs mixture ceiling
cv.label("b", 0, 64)
B = cv.ax(30, 78, 38, 34)
rows = claims
yy = np.arange(len(rows))[::-1].astype(float)
yy[-1] -= 0.35
B.axvline(1.0, color=C["faint"], lw=0.6, zorder=0)
B.text(1.0, len(rows) - 0.35, "full retention", fontsize=SMALL_PT, color=C["muted"], ha="center", va="bottom")
for y, r in zip(yy, rows):
    B.add_patch(Rectangle((r["dmin"], y - 0.22), r["dmax"] - r["dmin"], 0.44, fc="#D9D9D9", ec="none", zorder=1))
    B.plot([r["exp"]] * 2, [y - 0.3, y + 0.3], color=C["ctrl_dark"], lw=0.9, zorder=2)
    coupled = r["arm"].startswith("SBS2 ")  # every SBS2 sample is also an SBS13 sample: not an independent anchor
    col = C["ctrl_dark"] if r["diag"] or coupled else C["ink"]
    B.errorbar(r["R"], y, xerr=[[r["R"] - r["ci"][0]], [r["ci"][1] - r["R"]]], fmt="o", ms=3.2, color=col, elinewidth=0.9,
               capsize=1.2, capthick=0.6, zorder=4)
    if r["vd"] is not None:
        B.plot(r["vd"], y + 0.34, "o", ms=2.4, mfc="white", mec=col, mew=0.6, zorder=3)
    lab = pretty(r["arm"])
    B.text(0.18, y, lab + ("\n(diagnostic only)" if r["diag"] else "\n(subset of SBS13)" if coupled else ""), ha="right", va="center", fontsize=SMALL_PT,
           color=col, linespacing=1.0)
B.set_xlim(0.2, 1.32)
B.set_ylim(-0.95, len(rows) - 0.1)
B.set_yticks([])
B.spines["left"].set_visible(False)
B.set_xlabel("signal retained in purest samples, R\n(P ≥ 0.95 vs P ≥ 0.70; 1 = no loss)", linespacing=1.1)
B.set_xticks([0.4, 0.6, 0.8, 1.0, 1.2])
vd7 = next(r for r in rows if r["diag"])
B.text(vd7["vd"] - 0.03, yy[-1] + 0.40, f"held-out {vd7['vd']:.3f} (failed)", fontsize=4.8, color=C["ctrl_dark"], va="center", ha="right")
h = [Rectangle((0, 0), 1, 1, fc="#D9D9D9", ec="none", label="32 simulated mixtures"),
     Line2D([], [], color=C["ctrl_dark"], lw=0.9, label="mixture expectation"),
     Line2D([], [], color=C["ink"], marker="o", ms=3, lw=0, label="observed (external tumours)"),
     Line2D([], [], color=C["ink"], marker="o", ms=2.4, mfc="white", lw=0, label="held-out PCAWG donors")]
B.legend(handles=h, loc="lower center", bbox_to_anchor=(0.1, 1.07), ncol=2, frameon=False, fontsize=SMALL_PT, handlelength=1.4,
         columnspacing=0.8, labelspacing=0.3, borderaxespad=0)

# ================================================================ panel c — H2 attribution AUC
cv.label("c", 76, 64)
Dd = cv.ax(97, 72, 20, 40)
names = {"SBS17b_vs_SBS5__T>G": "SBS17b vs SBS5\nT>G", "SBS17b_vs_SBS40__T>G": "SBS17b vs SBS40\nT>G",
         "SBS13_vs_SBS5__C>G": "SBS13 vs SBS5\nC>G", "SBS7a_vs_SBS2__C>T": "SBS7a vs SBS2\nC>T"}
yy = np.arange(len(h2))[::-1]
Dd.axvline(0.5, color=C["faint"], lw=0.6)
for y_, (k, v) in zip(yy, h2):
    a = v["gamma_te_AUC_frozen_dev_delta"]
    lo, hi = v["gamma_te_ci95"]
    Dd.errorbar(a, y_, xerr=[[a - lo], [hi - a]], fmt="o", ms=3.0, color=C["rc_odd"], elinewidth=0.9, capsize=1.2, capthick=0.6)
    Dd.plot(v["m2_zero_odd_ctrl_mean_AUC"], y_, "o", ms=3.0, mfc="white", mec=C["ctrl_dark"], mew=0.7)
    Dd.text(0.37, y_, names[k] + f"\nn = {v['nA']}/{v['nB']}", ha="right", va="center", fontsize=4.8, linespacing=1.0)
Dd.set_xlim(0.38, 1.0)
Dd.set_ylim(-0.6, len(h2) - 0.4)
Dd.set_yticks([])
Dd.spines["left"].set_visible(False)
Dd.set_xticks([0.5, 0.75, 1.0])
Dd.set_xticklabels(["0.5", "0.75", "1"])
Dd.set_xlabel("AUC, unseen samples")
Dd.text(0.5, len(h2) - 0.45, "chance", ha="center", va="bottom", fontsize=4.8, color=C["muted"])

# ================================================================ panel d — DEV atlas of RC-odd share
cv.label("d", 122, 64)
At = cv.ax(146, 70, 30, 102)
arms = sorted(ATL.items(), key=lambda kv: kv[1]["opp_norm_full"]["odd_share_of_T9"])
ya = np.arange(len(arms)).astype(float)
At.axvline(1 / 3, color=C["ctrl_dark"], lw=0.6, ls=(0, (2, 1.5)), zorder=0)
At.text(1 / 3, len(arms) - 0.2, "no preference\n(3 of 9 = 1/3)", ha="center", va="bottom", fontsize=4.6, color=C["ctrl_dark"],
        linespacing=1.0, bbox=dict(fc="white", ec="none", pad=0.3))
nmax = max(v["n_mut"] for _, v in arms)
for y_, (k, v) in zip(ya, arms):
    o = v["opp_norm_full"]
    sh = o["odd_share_of_T9"]
    sig = o["p_odd_cr1"] < 0.05
    col = C["rc_odd"] if sh > 1 / 3 else C["rc_even"]
    At.plot([1 / 3, sh], [y_, y_], color=col, lw=0.8, alpha=0.55, zorder=1)
    At.scatter([sh], [y_], s=4 + 26 * np.log10(v["n_mut"]) / np.log10(nmax) ** 1 * (np.log10(v["n_mut"]) / np.log10(nmax)),
               c=[col] if sig else ["white"], edgecolors=col, linewidths=0.7, zorder=3)
    bold = k in CONF_ARMS
    At.text(-0.02, y_, k, transform=At.get_yaxis_transform(), ha="right", va="center", fontsize=4.7,
            fontweight="bold" if bold else "normal", color=C["ink"] if bold else C["ctrl_dark"])
At.set_xlim(0, 0.85)
At.set_ylim(-0.8, len(arms) + 1.6)
At.set_yticks([])
At.spines["left"].set_visible(False)
At.set_xticks([0, 1 / 3, 0.5, 0.75])
At.set_xticklabels(["0", "1/3", "0.5", "0.75"])
At.set_xlabel("RC-odd share of the\n9-number interaction", linespacing=1.05)
At.text(0.84, 1.2, "more\nRC-odd →", ha="right", va="center", fontsize=4.6, color=C["rc_odd"], linespacing=1.0)

# ================================================================ panel e — generalisation ledger
cv.label("e", 0, 120)
Cc = cv.ax(44, 124, 52, 54)
groups = [("H1a", "signature classes, external tumours"), ("H1c", "single trinucleotides, external tumours"),
          ("H4", "germline, 1000 Genomes chr20")]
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
    Cc.text(1.03, yv, r[3] if r[3] else "–", ha="left", va="center", fontsize=SMALL_PT, color=col, transform=Cc.get_yaxis_transform())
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
    Cc.text(-0.76, a - 0.95, txt, transform=Cc.get_yaxis_transform(), ha="left", va="center",
            fontsize=SMALL_PT, fontweight="bold", color=C["ink"])
h4a, h4b = group_spans["H4"]
Cc.plot([5.0, 5.0], [h4a - 0.5, h4b + 0.5], color=C["ctrl_dark"], lw=0.6, ls=(0, (2, 1.5)), zorder=0)
Cc.text(5.4, h4a - 0.95, "germline threshold (+5 nats)", fontsize=4.6, color=C["ctrl_dark"], va="center", ha="left")
p1 = H1A["pass_count"], H1A["total"]
p3 = H1C["pass_count"], H1C["total"]
p4 = H4["pass_count"], H4["total"]
cv.text(6, 122.2, f"pass: signature classes {p1[0]}/{p1[1]} · single trinucleotides {p3[0]}/{p3[1]} · germline {p4[0]}/{p4[1]}", fontsize=SMALL_PT, color=C["ink"], fontweight="bold")

assert abs(H3v["spearman_rho"] - H3["val_dev_rho"]) < 1e-3
cv.save("fig2_polbar")
