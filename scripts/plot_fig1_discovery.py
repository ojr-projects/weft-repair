"""Figure 1 — Stage-0 discovery: long-range context interactions and the
two-stage (hairpin recognition vs downstream outcome) decomposition of APOBEC
mutagenesis.  Deterministic; reads only committed artefacts.

Inputs
  weft_v1_discovery/results/p5_pcawg/p5_pcawg_summary.json
  weft_v1_discovery/results/p5_pcawg/p5_confirmed_order2.tsv
  weft_v1_discovery/results/a1_nonpcawg/a1_summary.json
  weft_v1_discovery/results/a2_mechanistic/a2_summary.json
  weft_v1_discovery/results/e6_100null_audit.json
  weft_v1_discovery/results/second_pass_closure/second_pass_closure.json
    (vendored byte-identical from ../WEFT/benchmarks/results/second_pass_closure/,
     WEFT commit 43252f5, sha256 eb0b85b6...; the stem series counted from the true
     closing pair (-3,+1) that replaced the a2 (-4,+2) series under WEFT v1 audit
     steer 8 / seventh-pass item 1)
"""
from __future__ import annotations

import csv
from collections import defaultdict

import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Arc, Rectangle

import figstyle as fs
from figstyle import ANNOT_PT, AX_LABEL_PT, C, SMALL_PT, TICK_PT

# ---------------------------------------------------------------- data
p5 = fs.load("weft_v1_discovery/results/p5_pcawg/p5_pcawg_summary.json")
a1 = fs.load("weft_v1_discovery/results/a1_nonpcawg/a1_summary.json")
a2 = fs.load("weft_v1_discovery/results/a2_mechanistic/a2_summary.json")
e6 = fs.load("weft_v1_discovery/results/e6_100null_audit.json")
clo = fs.load("weft_v1_discovery/results/second_pass_closure/second_pass_closure.json")

o2 = p5["order2_overall"]
N_CONF = o2["val_confirmed"]  # 244
N_FROZEN = o2["disc_frozen"]  # 275
BLIND = [
    ("independent flanks\n(pmsignature)", o2["invisible_pmsignature"]),
    ("joint, within ±2 bp\n(mutation_motif)", o2["invisible_mutation_motif_pm2bp"]),
    ("9-mer context\n(±4 bp)", o2["invisible_baymer_9mer_pm4bp"]),
]
# nonPCAWG external replication of PCAWG-confirmed pairs (summed over shared cohorts)
rep_tot = rep_ok = 0
for r in a1["wgs_scan"]:
    pr = r["pcawg_rep"]
    if "pcawg_confirmed" in pr:
        rep_tot += pr["pcawg_confirmed"]
        rep_ok += pr["nonpcawg_rep_fwer"]
assert (rep_ok, rep_tot) == (252, 275), (rep_ok, rep_tot)
dd_pc = {f"{r['sig']}_vs_{r['baseline']}": r for r in p5["factorial_dd_specificity"]}
dd_np = {r["contrast"]: r for r in a1["wgs_dd"]}
neg_pc = dd_pc["SBS1_vs_SBS5_C"]["dd_confirmed"]
neg_np = dd_np["SBS1_vs_SBS5_C"]["sig_maxt"]

# confirmed order-2 pairs (aggregate across cohorts)
pairs = defaultdict(lambda: {"n": 0, "g2": 0.0, "maxabs": 0})
with open(fs.ROOT / "weft_v1_discovery/results/p5_pcawg/p5_confirmed_order2.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        if row["confirmed"] != "True":
            continue
        k = (int(row["off1"]), int(row["off2"]))
        pairs[k]["n"] += 1
        pairs[k]["g2"] = max(pairs[k]["g2"], float(row["g2_val"]))
        pairs[k]["maxabs"] = int(row["max_abs"])
assert sum(v["n"] for v in pairs.values()) == N_CONF
n_beyond2 = sum(v["n"] for v in pairs.values() if v["maxabs"] > 2)
n_beyond4 = sum(v["n"] for v in pairs.values() if v["maxabs"] > 4)
assert n_beyond2 == o2["invisible_mutation_motif_pm2bp"] and n_beyond4 == o2["invisible_baymer_9mer_pm4bp"]

st = clo["steer8"]["true_stem_titration"]  # stem counted from closing pair (-3,+1)
assert st["nonPCAWG_SBS2"]["loop3_from_m3_p1"][1]["or"] == 0.987  # one closing pair alone: no effect
p95 = clo["steer10_p95_hyper"]
lad = [(k, p95[k]["top6"][0]) for k in ("all_p95", "linear_no_stem_p95", "tca_linear_no_stem_p95")]
assert all(t[:2] == [2, 3] for _, t in lad)  # (+2,+3) tops every like-for-like rung
dis = a2["sbs2_vs_sbs13_dissection"]
lin = np.array(dis["nonPCAWG"]["linear_stem0"]["key_pairs"]["(2, 3)"]["lor_diff_16"])
hp = np.array(dis["nonPCAWG"]["hairpin_stem2plus"]["key_pairs"]["(2, 3)"]["lor_diff_16"])
r_np = dis["nonPCAWG"]["r16_pos23_linear_vs_hairpin"]
r_pc = dis["PCAWG_val"]["r16_pos23_linear_vs_hairpin"]
assert abs(np.corrcoef(lin, hp)[0, 1] - r_np) < 1e-3
g2_lin23 = dis["nonPCAWG"]["linear_stem0"]["key_pairs"]["(2, 3)"]["g2_dd"]
g2_lin42 = dis["nonPCAWG"]["linear_stem0"]["key_pairs"]["(-4, 2)"]["g2_dd"]
p_lin23 = dis["nonPCAWG"]["linear_stem0"]["key_pairs"]["(2, 3)"]["p_adj"]
p_lin42 = dis["nonPCAWG"]["linear_stem0"]["key_pairs"]["(-4, 2)"]["p_adj"]
null_ma = e6[0]["orders"]

# ---------------------------------------------------------------- legend
LEG = [
    ("", "Everything in this figure comes from the exploratory weft scan plus its external replication, not from the later "
     "confirmatory tests (Figs 3–5). A 'pairwise interaction' means two flanking bases influence where a mutation lands jointly, "
     "beyond what each base does on its own."),
    ("a)", f"The scan looks at every pair (and triple) of bases within ±15 bp of each mutated base. Brackets show the window that other types of model are built to describe. "
     f"PCAWG tumours were split 50/50 by donor: interactions found in one half ({N_FROZEN} frozen pairs) were re-tested in the other half, "
     f"then in independent external tumours."),
    ("b)", f"Map of every confirmed interaction: an arc joins the two flank positions it links, thicker for a stronger effect (G² in the held-out half). "
     f"Above the line: the APOBEC signatures SBS2 (pink) and SBS13 (green). Below: clock-like SBS1 + SBS5 (black) and all other cohorts (grey). Shaded columns "
     f"mark the ±2 and ±4 bp windows of other models; {n_beyond2} of {N_CONF} interactions lie outside ±2 bp and {n_beyond4} outside ±4 bp. The tallest "
     f"APOBEC arc is the hairpin stem pair (−4,+2); the closing pair (−3,+1) touches +1, which the scan leaves out by design. A (+2,+3) arc also appears in clock-like signatures, so what is specific to APOBEC is not that (+2,+3) matters "
     f"but that it differs between SBS2 and SBS13 (e)."),
    ("c)", f"Top: share of the {N_CONF} confirmed interactions that lie outside what each type of model was built to describe. Those models estimate mutation rates or signatures rather than search for distant pairs, so the bars show complementary scope, not a fault. Bottom: how many frozen interactions re-appear in unseen data. "
     f"The built-in negative control (SBS1 vs SBS5 clock-like signatures) gives zero hits in both cohorts, so the scan is not simply finding noise."),
    ("d)", "APOBEC prefers a C sitting at the 3′ end of a 3-base hairpin loop (−2..0). Stem length (x axis) counts Watson–Crick pairs outward from the "
     "closing pair (−3,+1). One closing pair alone does nothing (≈1.0×); from two pairs on, APOBEC mutations (SBS2, SBS13) become steadily more enriched "
     "(odds ratio vs matched background; bars = 95% CI), to about 4× at ≥5 pairs in two independent cohorts. The clock-like control (SBS5) stays near 1."),
    ("e)", f"The 4×4 grids show which (+2,+3) base combinations favour SBS2 (C>T, pink) over SBS13 (C>G/C>A, green), at sites with no stem pair at (−4,+2) "
     f"versus sites with a stem of ≥2 pairs. The pattern is nearly the same (r = {r_np:.2f} over the 16 cells in external tumours; {r_pc:.2f} in held-out PCAWG donors), "
     f"so the split does not need a hairpin. Caution: the 'no stem' class can still be paired at the closing pair (−3,+1). A like-for-like rerun at high APOBEC "
     f"purity (P ≥ 0.95) keeps (+2,+3) as the top pair: G² {lad[0][1][2]:.0f} in all sites, {lad[1][1][2]:.0f} with every hairpin removed, and "
     f"{lad[2][1][2]:.0f} (p = {fs.fmt_p(lad[2][1][3])}) in hairpin-free TCA only."),
    ("f)", "Summary model: hairpin recognition is shared by SBS2 and SBS13 (upstream positions), whereas which mutation results is decided later by downstream "
     "context. Mapping the outcome step onto uracil processing is the canonical model and is tested directly in Figs 4–5."),
]

cv = fs.Canvas(panel_h_mm=160, legend=LEG,
               title="Fig. 1 | Exhaustive context scanning reveals long-range interactions and splits APOBEC mutagenesis into two stages.")
fig = cv.fig

# ================================================================ panel a — design schematic
cv.label("a", 0, 0)
A = cv.blank(4, 1, 96, 66)
cell = 2.6
x0 = 7.0
offs = list(range(-15, 16))
yrow = 26
for i, o in enumerate(offs):
    x = x0 + i * cell
    if o == 0:
        fs.base_cell(A, x, yrow, cell, "C", fc=fs.MUT["C>T"], color="white", bold=True, fs=SMALL_PT)
    else:
        fc = "#F4F4F4" if abs(o) > 4 else ("#E2E2E2" if abs(o) > 2 else "#CFCFCF")
        A.add_patch(Rectangle((x, yrow), cell, cell, fc=fc, ec="white", lw=0.4))
for o in (-15, -10, -5, 5, 10, 15):
    i = offs.index(o)
    A.text(x0 + i * cell + cell / 2, yrow - 1.4, f"{o:+d}".replace("-", "−"), ha="center", va="center", fontsize=SMALL_PT, color=C["muted"])
A.text(x0 + 15 * cell + cell / 2, yrow - 1.4, "0", ha="center", va="center", fontsize=SMALL_PT, color=C["muted"])


def bracket(y, lo, hi, txt, col, lw=0.8):
    xl = x0 + offs.index(lo) * cell
    xr = x0 + offs.index(hi) * cell + cell
    A.plot([xl, xl, xr, xr], [y + 1.2, y, y, y + 1.2], color=col, lw=lw, solid_capstyle="butt")
    A.text(xr + 1.2, y + 0.2, txt, ha="left", va="center", fontsize=SMALL_PT, color=col)


bracket(20.0, -2, 2, "mutation_motif (±2 bp)", C["ctrl_dark"])
bracket(16.2, -4, 4, "9-mer models (±4 bp)", C["ctrl_dark"])
bracket(12.4, -15, 15, "", C["ink"], lw=1.0)
A.text(x0 + 31 * cell / 2, 10.4, "weft: all pairs and triples within ±15 bp (exhaustive, max-T corrected)",
       ha="center", va="bottom", fontsize=SMALL_PT, color=C["ink"], fontweight="bold")
A.text(x0, 6.6, "pmsignature: each flank position on its own (no pairs)", fontsize=SMALL_PT, color=C["ctrl_dark"], va="bottom")
# data flow
fy = 38.0
fs.box(A, 2, fy, 24, 10, "PCAWG WGS\n19 signature cohorts", fc="#F7F7F7", fs=SMALL_PT)
fs.box(A, 33, fy - 3, 23, 7.2, "discovery half\n(frozen 275 pairs)", fc="white", fs=SMALL_PT)
fs.box(A, 33, fy + 5.8, 23, 7.2, "held-out half\n(unseen donors)", fc="white", fs=SMALL_PT)
fs.box(A, 64, fy + 5.8, 29, 7.2, f"{N_CONF}/{N_FROZEN} confirmed", fc="#EAF4EF", ec=C["sbs13"], fs=SMALL_PT, weight="bold")
fs.box(A, 64, fy - 3, 29, 7.2, f"external tumours: {rep_ok}/{rep_tot}\nreplicate (FWER ≤ 0.05)", fc="#EAF4EF", ec=C["sbs13"], fs=SMALL_PT)
fs.arrow(A, 26, fy + 3, 33, fy + 0.6, ms=4)
fs.arrow(A, 26, fy + 7, 33, fy + 9.4, ms=4)
fs.arrow(A, 56, fy + 0.6, 56, fy + 0.6, ms=1)
fs.arrow(A, 44.5, fy + 4.2, 44.5, fy + 5.8, ms=4)
fs.arrow(A, 56, fy + 9.4, 64, fy + 9.4, ms=4)
fs.arrow(A, 56, fy + 0.6, 64, fy + 0.6, ms=4)
A.text(2, fy + 14.5, f"Null calibration: 100 trinucleotide-matched null screens on real sequence, order-2 FWER {null_ma['o2']['fwer_005']}/100, "
       f"mean λ = {null_ma['o2']['mean_lambda']:.3f}", fontsize=SMALL_PT, color=C["muted"], va="top")
fs.stage_tag(A, 2, 2.2, "Exploratory discovery + external replication", C["ctrl_dark"])

# ================================================================ panel b — calibrated pair-arc map (WEFT draft 1h style)
cv.label("b", 104, 0)
rows_conf = []
with open(fs.ROOT / "weft_v1_discovery/results/p5_pcawg/p5_confirmed_order2.tsv") as fh:
    for row in csv.DictReader(fh, delimiter="\t"):
        if row["confirmed"] == "True":
            rows_conf.append((row["cohort"], int(row["off1"]), int(row["off2"]), float(row["g2_val"])))
assert len(rows_conf) == N_CONF
APO = [r for r in rows_conf if r[0] in ("SBS2", "SBS13")]
CLK = [r for r in rows_conf if r[0] in ("SBS1", "SBS5_C")]
OTH = [r for r in rows_conf if r[0] not in ("SBS2", "SBS13", "SBS1", "SBS5_C")]
n_oth_coh = len({r[0] for r in OTH})
g2max = max(r[3] for r in rows_conf)
B = cv.ax(106, 3, 72, 62)
B.set_xlim(-15.9, 15.9)
B.set_ylim(-16.5, 15.5)
B.axis("off")
for lim, fc in ((4, "#F2F2F2"), (2, "#E4E4E4")):
    B.add_patch(Rectangle((-lim - 0.5, -15.0), 2 * lim + 1, 26.5, fc=fc, ec="none", zorder=0))
B.text(-4.4, -14.8, "±4", fontsize=SMALL_PT, color=C["ctrl_dark"], ha="left", va="bottom")
B.text(-2.4, -14.8, "±2", fontsize=SMALL_PT, color=C["ctrl_dark"], ha="left", va="bottom")


def hgt(p, q, above=True):
    return (3.7 if above else 2.6) * np.sqrt(q - p)


for co, p, q, g in OTH:
    fs.pair_arc(B, p, q, hgt(p, q, False), C["faint"], 0.35 + 1.6 * g / g2max, above=False, alpha=0.55, z=1)
for co, p, q, g in CLK:
    fs.pair_arc(B, p, q, hgt(p, q, False), C["ink"], 0.5 + 2.4 * g / g2max, above=False, alpha=0.9, z=2)
for co, p, q, g in sorted(APO, key=lambda r: r[3]):
    col = C["sbs2"] if co == "SBS2" else C["sbs13"]
    fs.pair_arc(B, p, q, hgt(p, q), col, 0.5 + 3.4 * g / g2max, above=True, alpha=0.9, z=3)
# axis with positions and the mutated C
B.plot([-15.5, 15.5], [0, 0], color=C["ink"], lw=0.7, zorder=4)
for o in range(-15, 16):
    B.plot([o, o], [-0.35, 0.35], color=C["ink"], lw=0.4, zorder=4)
B.add_patch(Rectangle((-0.5, -0.9), 1.0, 1.8, fc=fs.MUT["C>T"], ec="none", zorder=5))
B.text(0, 0, "C", ha="center", va="center", fontsize=SMALL_PT, color="white", fontweight="bold", zorder=6)
for o in (-15, -10, -5, 5, 10, 15):
    B.text(o, -1.0, f"{o:+d}".replace("-", "−"), ha="center", va="top", fontsize=SMALL_PT, color=C["muted"], zorder=6,
           bbox=dict(fc="white", ec="none", pad=0.2, alpha=0.85))
# labels for headline arcs
g42 = {co: g for co, p, q, g in APO if (p, q) == (-4, 2)}
g23 = {co: g for co, p, q, g in APO if (p, q) == (2, 3)}
B.annotate(f"(−4,+2) hairpin stem pair\nG² {g42['SBS2']:.0f} SBS2 · {g42['SBS13']:.0f} SBS13", xy=(-1.0, hgt(-4, 2) + 0.2), xytext=(-15.5, 13.8),
           fontsize=SMALL_PT, color=C["ink"], ha="left", va="center", linespacing=1.05,
           arrowprops=dict(arrowstyle="-", lw=0.5, color=C["muted"], shrinkA=0, shrinkB=0))
B.annotate(f"(+2,+3) downstream\nG² {g23['SBS2']:.0f} SBS2 · {g23['SBS13']:.0f} SBS13", xy=(2.6, hgt(2, 3) + 0.1), xytext=(6.5, 11.5),
           fontsize=SMALL_PT, color=C["ink"], ha="left", va="center", linespacing=1.05,
           arrowprops=dict(arrowstyle="-", lw=0.5, color=C["muted"], shrinkA=0, shrinkB=0))
B.text(15.6, 6.4, f"APOBEC · {len(APO)} pairs", ha="right", va="center", fontsize=ANNOT_PT, fontweight="bold", color=C["ink"])
B.text(15.6, 4.6, "SBS2", ha="right", va="center", fontsize=SMALL_PT, color=C["sbs2"], fontweight="bold")
B.text(11.9, 4.6, "SBS13", ha="right", va="center", fontsize=SMALL_PT, color=C["sbs13"], fontweight="bold")
B.text(15.6, -13.0, f"clock-like SBS1 + SBS5 · {len(CLK)} pairs", ha="right", va="center", fontsize=SMALL_PT, color=C["ink"], fontweight="bold")
B.text(15.6, -14.9, f"{n_oth_coh} other cohorts · {len(OTH)} pairs", ha="right", va="center", fontsize=SMALL_PT, color=C["ctrl_dark"])
B.text(-15.6, 4.2, f"outside ±2 bp: {n_beyond2}/{N_CONF}\noutside ±4 bp: {n_beyond4}/{N_CONF}", fontsize=SMALL_PT, ha="left", va="center",
       color=C["ink"], fontweight="bold", linespacing=1.1)
B.text(-15.6, 8.6, "arc width ~ G²\n(held-out half)", fontsize=SMALL_PT, color=C["muted"], ha="left", va="center", linespacing=1.05)

# ================================================================ panel c — complementary scope + replication
cv.label("c", 0, 70)
C1 = cv.ax(25, 74, 30, 21)
vals = [b[1] / N_CONF * 100 for b in BLIND]
yy = np.arange(len(BLIND))[::-1]
C1.barh(yy, vals, color=C["ctrl_dark"], height=0.62)
C1.barh(yy, [100 - v for v in vals], left=vals, color=C["band"], height=0.62)
for y_, (lab, n) in zip(yy, BLIND):
    C1.text(-3, y_, lab, ha="right", va="center", fontsize=SMALL_PT, linespacing=1.0)
    C1.text(min(n / N_CONF * 100, 97) - 1.5, y_, f"{n}/{N_CONF}", ha="right", va="center", fontsize=SMALL_PT, color="white",
            fontweight="bold")
C1.set_yticks([])
C1.set_xlim(0, 100)
C1.set_xticks([0, 50, 100])
C1.spines["left"].set_visible(False)
C1.set_xlabel("confirmed interactions\nbeyond model scope (%)", labelpad=1)

C2 = cv.ax(25, 110, 30, 12)
rep = [("held-out PCAWG half", N_CONF, N_FROZEN), ("external tumours", rep_ok, rep_tot)]
yy2 = np.arange(2)[::-1]
for y_, (lab, k, n) in zip(yy2, rep):
    C2.barh(y_, k / n * 100, color=C["sbs13"], height=0.6)
    C2.barh(y_, 100 - k / n * 100, left=k / n * 100, color=C["band"], height=0.6)
    C2.text(-3, y_, lab, ha="right", va="center", fontsize=SMALL_PT)
    C2.text(k / n * 100 - 1.5, y_, f"{k}/{n}", ha="right", va="center", fontsize=SMALL_PT, color="white", fontweight="bold")
C2.set_yticks([])
C2.set_xlim(0, 100)
C2.set_xticks([0, 50, 100])
C2.spines["left"].set_visible(False)
C2.set_xlabel("frozen interactions replicated (%)", labelpad=1)
cv.text(4, 128.5, f"negative control SBS1 vs SBS5:\n{neg_pc} hits (PCAWG), {neg_np} hits (external)", fontsize=SMALL_PT, color=C["muted"])

# ================================================================ panel d — hairpin titration
cv.label("d", 62, 70)
D = cv.ax(75, 76, 40, 46)
series = [
    ("PCAWG_val_SBS2", C["sbs2"], "-", "o", "SBS2"),
    ("PCAWG_val_SBS13", C["sbs13"], "-", "o", "SBS13"),
    ("nonPCAWG_SBS2", C["sbs2"], (0, (2.2, 1.2)), "s", None),
    ("nonPCAWG_SBS13", C["sbs13"], (0, (2.2, 1.2)), "s", None),
    ("nonPCAWG_SBS5C", C["ctrl"], (0, (2.2, 1.2)), "s", "SBS5 control"),
]
for j, (key, col, ls, mk, lab) in enumerate(series):
    rows = st[key]["loop3_from_m3_p1"]
    x = np.array([r["L"] for r in rows]) + (-0.09 if "nonPCAWG" not in key else 0.09)
    y = np.array([r["or"] for r in rows])
    lo = np.array([r["ci95"][0] for r in rows])
    hi = np.array([r["ci95"][1] for r in rows])
    z = 2 if "SBS5" in key else 3
    D.errorbar(x, y, yerr=[y - lo, hi - y], color=col, ls=ls, marker=mk, ms=2.4, lw=0.8, elinewidth=0.5, capsize=0,
               zorder=z, mfc=col if mk == "o" else "white", mec=col, mew=0.6)
D.set_yscale("log", base=2)
D.set_yticks([0.75, 1, 1.5, 2, 3, 4])
D.set_yticklabels(["0.75", "1", "1.5", "2", "3", "4"])
D.set_ylim(0.72, 5.2)
D.set_xticks(range(6))
D.set_xticklabels(["0", "1", "2", "3", "4", "≥5"])
D.set_xlabel("stem pairs from closing pair (−3,+1)")
D.set_ylabel("odds ratio vs matched background")
D.axhline(1, color=C["faint"], lw=0.5, zorder=0)
end = {k: st[k]["loop3_from_m3_p1"][-1]["or"] for k in ("PCAWG_val_SBS2", "PCAWG_val_SBS13", "nonPCAWG_SBS2", "nonPCAWG_SBS13")}
D.set_xlim(-0.35, 6.3)
D.text(5.22, end["PCAWG_val_SBS13"], f"{end['PCAWG_val_SBS2']:.2f}×\n{end['PCAWG_val_SBS13']:.2f}×", fontsize=SMALL_PT,
       ha="left", va="center", color=C["ink"], linespacing=1.0)
D.text(5.22, end["nonPCAWG_SBS13"] * 0.98, f"{end['nonPCAWG_SBS2']:.2f}×\n{end['nonPCAWG_SBS13']:.2f}×", fontsize=SMALL_PT,
       ha="left", va="center", color=C["muted"], linespacing=1.0)
from matplotlib.lines import Line2D  # noqa: E402

h = [Line2D([], [], color=C["sbs2"], lw=1.2, label="SBS2"), Line2D([], [], color=C["sbs13"], lw=1.2, label="SBS13"),
     Line2D([], [], color=C["ctrl"], lw=1.2, label="SBS5 (ctrl)"),
     Line2D([], [], color=C["ink"], lw=0.8, marker="o", ms=2.4, label="held-out PCAWG"),
     Line2D([], [], color=C["ink"], lw=0.8, ls=(0, (2.2, 1.2)), marker="s", ms=2.4, mfc="white", label="external")]
D.legend(handles=h, loc="upper left", frameon=False, fontsize=SMALL_PT, handlelength=1.8, borderaxespad=0.2, labelspacing=0.25)
# ================================================================ panel e — hairpin-independence of (+2,+3)
cv.label("e", 121, 70)
lim = 0.42
cmap = LinearSegmentedColormap.from_list("sbs13_sbs2", [C["sbs13"], "#FFFFFF", C["sbs2"]])
bases = "ACGT"
for k, (vec, ttl) in enumerate([(lin, "no stem pair\nat (−4,+2)"), (hp, "hairpin\n(stem ≥ 2 bp)")]):
    E = cv.ax(130 + k * 23, 79, 17, 17)
    E.imshow(vec.reshape(4, 4), cmap=cmap, vmin=-lim, vmax=lim)
    E.set_xticks(range(4))
    E.set_xticklabels(list(bases), fontsize=SMALL_PT, family="DejaVu Sans Mono")
    E.set_yticks(range(4))
    E.set_yticklabels(list(bases), fontsize=SMALL_PT, family="DejaVu Sans Mono")
    E.tick_params(length=0, pad=1)
    for sp in E.spines.values():
        sp.set_visible(False)
    E.set_title(ttl, fontsize=SMALL_PT, pad=2, linespacing=1.0)
    E.set_xlabel("+3 base", fontsize=SMALL_PT, labelpad=1)
    if k == 0:
        E.set_ylabel("+2 base", fontsize=SMALL_PT, labelpad=1)
# colour bar
CB = cv.ax(172, 80, 1.6, 15)
grad = np.linspace(-lim, lim, 100).reshape(-1, 1)
CB.imshow(grad, aspect="auto", cmap=cmap, origin="lower", extent=[0, 1, -lim, lim])
CB.yaxis.tick_right()
CB.set_xticks([])
CB.set_yticks([-0.4, 0, 0.4])
CB.tick_params(labelsize=SMALL_PT, length=1.5, pad=1)
for sp in CB.spines.values():
    sp.set_visible(False)
CB.text(1.0, 0.43, "SBS2", fontsize=SMALL_PT, color=C["sbs2"], ha="center", va="bottom", transform=CB.get_yaxis_transform())
CB.text(1.0, -0.45, "SBS13", fontsize=SMALL_PT, color=C["sbs13"], ha="center", va="top", transform=CB.get_yaxis_transform())
ES = cv.ax(136, 106, 24, 17)
ES.axhline(0, color=C["faint"], lw=0.4)
ES.axvline(0, color=C["faint"], lw=0.4)
ES.plot([-0.4, 0.45], [-0.4, 0.45], color=C["faint"], lw=0.5, ls=(0, (2, 1.5)))
colors16 = [cmap((v + lim) / (2 * lim)) for v in lin]
ES.scatter(lin, hp, s=9, c=colors16, edgecolors=C["ink"], lw=0.3, zorder=3)
ES.set_xlim(-0.4, 0.45)
ES.set_ylim(-0.4, 0.45)
ES.set_xticks([-0.3, 0, 0.3])
ES.set_yticks([-0.3, 0, 0.3])
ES.set_xlabel("no-stem log-odds diff.", fontsize=SMALL_PT, labelpad=1)
ES.set_ylabel("hairpin", fontsize=SMALL_PT, labelpad=1)
ES.tick_params(labelsize=SMALL_PT)
ES.text(-0.38, 0.43, f"r = {r_np:.3f}\n16 cells", fontsize=SMALL_PT, va="top", ha="left", fontweight="bold")
cv.text(162, 106, f"no (−4,+2) stem,\nexternal tumours:\n(+2,+3) G² = {g2_lin23:.0f}\n(p = {fs.fmt_p(p_lin23)})\n(−4,+2) G² = {g2_lin42:.1f}\n(n.s.)",
        fontsize=SMALL_PT, color=C["muted"], linespacing=1.05)

# ================================================================ panel f — two-stage model
cv.label("f", 0, 133)
F = cv.blank(4, 133, 174, 27)
# stage boxes
F.add_patch(Rectangle((2, 1), 62, 25, fc="#F6F6F6", ec="none"))
F.add_patch(Rectangle((70, 1), 102, 25, fc="#FBF3EC", ec="none"))
F.text(4, 2.2, "Stage 1 · shared by SBS2 and SBS13: target recognition", fontsize=ANNOT_PT, fontweight="bold", va="top")
F.text(72, 2.2, "Stage 2 · hairpin-independent: which mutation results", fontsize=ANNOT_PT, fontweight="bold", va="top", color=C["rc_odd"])
F.text(4, 7.0, "• stem-length dose response (d)\n• stem pairs (−3,+1), (−4,+2)\n• loop −2..0, C at its 3′ end", fontsize=SMALL_PT, va="top",
       linespacing=1.25)
# stem-loop cartoon: closing pair (-3,+1), 3-nt loop -2..0 with target C at its 3' end (WEFT v1 steer 8)
from matplotlib.patches import Circle  # noqa: E402
hx, r_nt, dxp = 33.0, 0.85, 1.5
pair_y = [23.0, 20.6, 18.2]  # (-5,+3), (-4,+2), (-3,+1) closing pair
lc_y, R = 13.2, 2.75
ang = np.linspace(222, -42, 3)
loop_xy = [(hx + R * np.cos(np.radians(a)), lc_y - R * np.sin(np.radians(a))) for a in ang]
# backbone
path = [(hx - dxp, y) for y in pair_y] + loop_xy + [(hx + dxp, y) for y in pair_y[::-1]]
F.plot([q[0] for q in path], [q[1] for q in path], color=C["muted"], lw=0.5, zorder=1)
for k, yb in enumerate(pair_y):
    for dx in (-dxp, dxp):
        F.add_patch(Circle((hx + dx, yb), r_nt, fc="#E4E4E4", ec=C["ink"], lw=0.35, zorder=3))
    F.plot([hx - dxp + r_nt, hx + dxp - r_nt], [yb, yb], color=C["ink"], lw=0.6, zorder=2)
    F.text(hx - dxp - 1.2, yb, ["−5", "−4", "−3"][k], fontsize=4.4, ha="right", va="center", color=C["muted"])
    F.text(hx + dxp + 1.2, yb, ["+3", "+2", "+1"][k], fontsize=4.4, ha="left", va="center", color=C["muted"])
for o, (px, py) in zip(range(-2, 1), loop_xy):
    tgt = o == 0
    F.add_patch(Circle((px, py), r_nt, fc=fs.MUT["C>T"] if tgt else "white", ec=C["ink"], lw=0.35, zorder=3))
    if tgt:
        F.text(px, py, "C", fontsize=4.2, ha="center", va="center", color="white", fontweight="bold", zorder=4)
F.text(hx + 3.4, 10.6, "loop", fontsize=4.6, color=C["muted"], va="center")
F.text(hx + 7.2, 20.6, "stem", fontsize=4.6, color=C["muted"], va="center")
fs.box(F, 43, 9, 19, 9, "APOBEC3A/B\ndeaminates\nC → U", fc="white", fs=SMALL_PT)
fs.arrow(F, 62, 13.5, 76, 13.5, ms=5)
fs.box(F, 76, 9, 18, 9, "uracil\nin DNA", fc="white", fs=SMALL_PT)
fs.arrow(F, 94, 12.0, 110, 10.0, ms=5)
fs.arrow(F, 94, 15.0, 110, 20.2, ms=5)
fs.box(F, 110, 6.4, 28, 7.4, "copied as T\n→ C>T  (SBS2)", fc="white", ec=C["sbs2"], fs=SMALL_PT)
fs.box(F, 110, 16.6, 28, 7.4, "excised → abasic site\n→ C>G / C>A  (SBS13)", fc="white", ec=C["sbs13"], fs=SMALL_PT)
F.text(141, 13.5, "branch choice tracks\ndownstream (+2,+3)\ncontext (e)", fontsize=SMALL_PT, va="center", color=C["rc_odd"],
       fontweight="bold", linespacing=1.15)
F.text(141, 22.5, "branch assignment = canonical\nmodel; tested in Figs 4–5", fontsize=SMALL_PT - 0.2, va="center", color=C["muted"],
       linespacing=1.1)

cv.save("fig1_discovery")
