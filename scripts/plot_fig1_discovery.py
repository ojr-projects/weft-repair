"""Figure 1 — Reverse-complement parity split, exploratory +/-15 bp scan, and the decoupling of
APOBEC hairpin targeting from downstream (+2,+3) outcome choice.  Deterministic; reads only committed artefacts.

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
from matplotlib.patches import FancyBboxPatch, Rectangle

import figstyle as fs
from figstyle import ANNOT_PT, C, SMALL_PT

# ---------------------------------------------------------------- data
p5 = fs.load("weft_v1_discovery/results/p5_pcawg/p5_pcawg_summary.json")
a1 = fs.load("weft_v1_discovery/results/a1_nonpcawg/a1_summary.json")
a2 = fs.load("weft_v1_discovery/results/a2_mechanistic/a2_summary.json")
e6 = fs.load("weft_v1_discovery/results/e6_100null_audit.json")
clo = fs.load("weft_v1_discovery/results/second_pass_closure/second_pass_closure.json")

o2 = p5["order2_overall"]
N_CONF = o2["val_confirmed"]  # 244
N_FROZEN = o2["disc_frozen"]  # 275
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
n_beyond10 = sum(v["n"] for v in pairs.values() if v["maxabs"] > 10)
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

# ---- (+2,+3) C>G-vs-C>A table (PCAWG development set) and its exact parity split
tri_dev = fs.load("results/v01_pcawg_sbs2_vs_sbs13_dev.json")["part_c_raw_maf_dev"][
    "causal_triangle_SBS2_CT_vs_SBS13_CA_vs_SBS13_CG"]["pair_2_3"]
M_full = np.array(tri_dev["SBS13_CG_vs_SBS13_CA"]["theta_4x4"])
PERM = M_full[::-1, ::-1].T  # strand swap (x, y) -> (comp y, comp x); ACGT reversed is its own complement
M_even, M_odd = (M_full + PERM) / 2, (M_full - PERM) / 2
assert np.abs(M_full.sum(0)).max() < 1e-3 and np.abs(M_full.sum(1)).max() < 1e-3  # zero-marginal
odd_share = float((M_odd ** 2).sum() / (M_full ** 2).sum())
# Sign of lor_diff_16: rust/src/ipf.rs returns condition 1 minus condition 0 = SBS13 minus SBS2, so a positive
# cell favours SBS13. Cross-checked against the development-set table stored explicitly as SBS13 minus SBS2.
th13 = np.array(tri_dev["SBS13_transv_vs_SBS2_CT"]["theta_4x4"]).reshape(16)
assert np.corrcoef(th13, lin)[0, 1] > 0.9


# ---------------------------------------------------------------- legend
def mf(v):
    return f"{v + 0.0:+.2f}".replace("-0.00", "+0.00").replace("-", "−")


cG, cA = (2, 3), (0, 1)  # (G,T) and its strand partner (A,C)
LEG = [
    ("", "Background for the paper: how the parity split works, what the exploratory scan finds, and why APOBEC raises two separate questions "
     "(which cytosine is hit, and which mutation results). All data here are exploratory or external replication; the main tests are in Figs 2 and 3."),
    ("a)", f"Left: weft tests every pair of flanking positions within ±15 bp of a mutated base (C) for an effect beyond the two bases acting separately. "
     f"Right: the parity split. Read from the opposite strand, the dinucleotide (G,T) becomes (A,C). Any 4×4 interaction table, here C>G vs C>A at (+2,+3), "
     f"is the exact sum of an RC-even table, in which strand partners are equal (outlined: {mf(M_even[cG])} and {mf(M_even[cA])}), and an RC-odd table, in "
     f"which they are opposite ({mf(M_odd[cG])} and {mf(M_odd[cA])}). A property of double-stranded DNA that looks the same from both strands can only be RC-even."),
    ("b)", f"Left: every confirmed pair as an arc joining its two positions (thicker = stronger). Above: APOBEC signatures SBS2 (pink) and SBS13 "
     f"(green). Below: clock-like SBS1 + SBS5 (black) and other cohorts (grey). Right, top: share of the {N_FROZEN} pairs found in half of PCAWG that recur in unseen "
     f"data. Right, bottom: how many confirmed pairs reach beyond a given distance, with landmarks from earlier work. Zhu et al. 2017 also tested pairs and scanned to ±10 bp, comparing "
     f"each mutation spectrum with its genomic background, and found effects beyond ±2 bp weak. They did not contrast one APOBEC outcome with another or examine hairpins, which is where the long-range pairs here arise."),
    ("c)", "Left: targeting. Stems are counted from the pair (−3,+1) that closes a 3-base loop with the target C at its 3′ end. Both APOBEC signatures rise together "
     "to about 4× at ≥5 stem pairs, while SBS5 stays near 1 (bars = 95% CI). Middle: outcome. Cells show which (+2,+3) bases favour SBS13 (green) or "
     f"SBS2 (pink); the pattern is nearly the same without a hairpin as in one (r = {r_np:.2f} external, {r_pc:.2f} held-out PCAWG). Right: at P ≥ 0.95 purity the (+2,+3) difference weakens "
     f"as sites are removed but stays the strongest pair, even in hairpin-free TCA alone (p = {fs.fmt_p(lad[2][1][3])})."),
    ("d)", "Left: why (+2,+3) is well placed to act. A polymerase reads its template 3′→5′, so it has copied +3 and +2 before reaching the lesion "
     "at 0; they sit in the new double strand behind the active site. Position +1 may matter more but is held fixed by design. Right: APOBEC makes uracil. Copied directly, it gives C>T. "
     "If it is cut out, the base put in opposite the gap decides the outcome: C gives C>G, T gives C>A and A gives C>T. So C>T mixes two routes, and C>G vs C>A is the only contrast that is purely post-excision."),
]

cv = fs.Canvas(panel_h_mm=183, legend=LEG,
               title="Fig. 1 | A strand-parity split, and why APOBEC targeting and APOBEC outcome are separate questions.")
fig = cv.fig

# ================================================================ panel a — scan window + parity split
cv.label("a", 0, 0)
A = cv.blank(3, 1, 78, 50)
fs.stage_tag(A, 2, 2.2, "Exploratory discovery + external replication", C["ctrl_dark"])
cell, x0, yrow = 2.35, 2.5, 17.0
offs = list(range(-15, 16))
for i, o in enumerate(offs):
    x = x0 + i * cell
    if o == 0:
        fs.base_cell(A, x, yrow, cell, "C", fc=fs.MUT["C>T"], color="white", bold=True, fs=SMALL_PT)
    else:
        fc = "white" if abs(o) == 1 else "#E9E9E9"
        A.add_patch(Rectangle((x, yrow), cell, cell, fc=fc, ec="#C8C8C8" if abs(o) == 1 else "white", lw=0.4))
    if o in (-15, -10, -5, 0, 5, 10, 15):
        A.text(x + cell / 2, yrow - 1.3, f"{o:+d}".replace("-", "−") if o else "0", ha="center", va="center", fontsize=SMALL_PT, color=C["muted"])
xl, xr = x0, x0 + 31 * cell
A.plot([xl, xl, xr, xr], [12.2, 11, 11, 12.2], color=C["ink"], lw=1.0, solid_capstyle="butt")
A.text((xl + xr) / 2, 10.2, "weft: every pair and triple within ±15 bp", ha="center", va="bottom", fontsize=SMALL_PT, fontweight="bold")
for a_, b_, col in ((-4, 2, C["sbs2"]), (2, 3, C["rc_odd"])):
    xa, xb = x0 + (a_ + 15.5) * cell, x0 + (b_ + 15.5) * cell
    t = np.linspace(0, np.pi, 40)
    A.plot((xa + xb) / 2 - (xb - xa) / 2 * np.cos(t), yrow + cell + 0.4 + (3.2 if b_ - a_ > 2 else 2.2) * np.sin(t), color=col, lw=1.1)
A.text(x0 + 12.5 * cell, yrow + 6.6, "(−4,+2)\nhairpin stem", ha="center", va="top", fontsize=SMALL_PT, color=C["sbs2"], linespacing=1.0)
A.text(x0 + 19.4 * cell, yrow + 6.6, "(+2,+3)\ndownstream", ha="center", va="top", fontsize=SMALL_PT, color=C["rc_odd"], linespacing=1.0)
fy = 32.5
fs.box(A, 2, fy + 2.5, 17, 9, "PCAWG\n1,831 donors", fc="#F7F7F7", fs=SMALL_PT)
fs.box(A, 25, fy - 1, 21, 7, f"half A: {N_FROZEN} pairs", fc="white", fs=SMALL_PT)
fs.box(A, 25, fy + 8, 21, 7, "half B: unseen", fc="white", fs=SMALL_PT)
fs.box(A, 52, fy + 8, 24, 7, f"{N_CONF}/{N_FROZEN} recur", fc="#EAF4EF", ec=C["sbs13"], fs=SMALL_PT, weight="bold")
fs.box(A, 52, fy - 1, 24, 7, f"external: {rep_ok}/{rep_tot}", fc="#EAF4EF", ec=C["sbs13"], fs=SMALL_PT, weight="bold")
fs.arrow(A, 19, fy + 6, 25, fy + 2.5, ms=4)
fs.arrow(A, 19, fy + 8, 25, fy + 11.5, ms=4)
fs.arrow(A, 46, fy + 2.5, 52, fy + 2.5, ms=4)
fs.arrow(A, 46, fy + 11.5, 52, fy + 11.5, ms=4)
fs.arrow(A, 35.5, fy + 6, 35.5, fy + 8, ms=4)

# strand reading + three tables
P = cv.blank(84, 1, 94, 50)
ts, px, py = 5.2, 1.5, 8.0
COMP = {"G": "C", "T": "A"}
P.text(px + ts, 3.6, "(+2,+3)", ha="center", fontsize=SMALL_PT, color=C["muted"], va="center")
for k, b in enumerate("GT"):
    fs.base_tile(P, px + k * ts + 0.15, py, ts - 0.3, b)
    fs.base_tile(P, px + k * ts + 0.15, py + 7.2, ts - 0.3, COMP[b], alpha=0.6)
P.text(px + 2 * ts + 1.2, py + ts / 2, "reads\nG,T →", fontsize=SMALL_PT, va="center", linespacing=1.0)
P.text(px + 2 * ts + 1.2, py + 7.2 + ts / 2, "← reads\nA,C", fontsize=SMALL_PT, va="center", linespacing=1.0, color=C["ctrl_dark"])
P.text(px - 0.5, 27.5, "same step,\ntwo strands", fontsize=SMALL_PT, va="center", linespacing=1.05)
P.text(px - 0.5, 37.0, "9 df\n= 6 RC-even\n+ 3 RC-odd", fontsize=SMALL_PT, va="center", linespacing=1.15, fontweight="bold")
vmax = 0.45
TS = 17.5
for j, (M, ttl, col) in enumerate(((M_full, "C>G vs C>A\nmeasured", C["ink"]), (M_even, "RC-even\npartners equal", C["rc_even"]),
                                   (M_odd, "RC-odd\npartners opposite", C["rc_odd"]))):
    X = cv.ax(110 + j * 24.2, 11, TS, TS)
    fs.tile4(X, M, vmax, fs=3.8)
    X.tick_params(labelsize=4.8, pad=0.8)
    X.set_title(ttl, fontsize=SMALL_PT, color=col, fontweight="bold", pad=2.5, linespacing=1.05)
    for r_, c_ in (cG, cA):
        X.add_patch(Rectangle((c_ - 0.5, r_ - 0.5), 1, 1, fc="none", ec=col, lw=1.3, zorder=5))
    X.set_xlabel("base at +3", fontsize=SMALL_PT, labelpad=1)
    if j == 0:
        X.set_ylabel("base at +2", fontsize=SMALL_PT, labelpad=1)
    if j < 2:
        cv.text(110 + j * 24.2 + TS + 2.4, 11 + TS / 2, "=" if j == 0 else "+", fontsize=9, ha="center", va="center")
cv.text(110 + 24.2 + TS / 2, 36.5, "all that a strand-blind\nduplex property can do", fontsize=SMALL_PT, ha="center", color=C["rc_even"], linespacing=1.05)
cv.text(110 + 48.4 + TS / 2, 36.5, "rules such a\nproperty out", fontsize=SMALL_PT, ha="center", color=C["rc_odd"], fontweight="bold", linespacing=1.05)
cv.text(110 + TS / 2, 36.5, f"{odd_share:.0%} of this\npattern is RC-odd", fontsize=SMALL_PT, ha="center", color=C["muted"], linespacing=1.05)
cv.text(110, 45, "cells: log-odds; purple = favours C>G, orange = favours C>A", fontsize=SMALL_PT, color=C["muted"])

# ================================================================ panel b — arc map, replication, reach
cv.label("b", 0, 49)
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
B = cv.ax(3, 50, 112, 46)
B.set_xlim(-15.9, 15.9)
B.set_ylim(-14.5, 13.5)
B.axis("off")


def hgt(p, q, above=True):
    return (3.7 if above else 2.6) * np.sqrt(q - p)


for co, p, q, g in OTH:
    fs.pair_arc(B, p, q, hgt(p, q, False), C["faint"], 0.35 + 1.6 * g / g2max, above=False, alpha=0.55, z=1)
for co, p, q, g in CLK:
    fs.pair_arc(B, p, q, hgt(p, q, False), C["ink"], 0.5 + 2.4 * g / g2max, above=False, alpha=0.9, z=2)
for co, p, q, g in sorted(APO, key=lambda r: r[3]):
    fs.pair_arc(B, p, q, hgt(p, q), C["sbs2"] if co == "SBS2" else C["sbs13"], 0.5 + 3.4 * g / g2max, above=True, alpha=0.9, z=3)
B.plot([-15.5, 15.5], [0, 0], color=C["ink"], lw=0.7, zorder=4)
for o in range(-15, 16):
    B.plot([o, o], [-0.35, 0.35], color=C["ink"], lw=0.4, zorder=4)
B.add_patch(Rectangle((-0.4, -0.9), 0.8, 1.8, fc=fs.MUT["C>T"], ec="none", zorder=5))
B.text(0, 0, "C", ha="center", va="center", fontsize=SMALL_PT, color="white", fontweight="bold", zorder=6)
for o in (-15, -10, -5, 5, 10, 15):
    B.text(o, -1.0, f"{o:+d}".replace("-", "−"), ha="center", va="top", fontsize=SMALL_PT, color=C["muted"], zorder=6,
           bbox=dict(fc="white", ec="none", pad=0.2, alpha=0.85))
g42 = {co: g for co, p, q, g in APO if (p, q) == (-4, 2)}
g23 = {co: g for co, p, q, g in APO if (p, q) == (2, 3)}
B.annotate(f"(−4,+2) hairpin stem pair\nG² {g42['SBS2']:.0f} SBS2 · {g42['SBS13']:.0f} SBS13", xy=(-1.6, hgt(-4, 2) - 0.1), xytext=(-15.5, 11.2),
           fontsize=SMALL_PT, ha="left", va="center", linespacing=1.05, arrowprops=dict(arrowstyle="-", lw=0.5, color=C["muted"], shrinkA=0, shrinkB=0))
B.annotate(f"(+2,+3) downstream\nG² {g23['SBS2']:.0f} SBS2 · {g23['SBS13']:.0f} SBS13", xy=(2.6, hgt(2, 3) + 0.1), xytext=(6.2, 10.6),
           fontsize=SMALL_PT, ha="left", va="center", linespacing=1.05, arrowprops=dict(arrowstyle="-", lw=0.5, color=C["muted"], shrinkA=0, shrinkB=0))
B.text(15.6, 7.0, f"APOBEC · {len(APO)} pairs", ha="right", va="center", fontsize=SMALL_PT, fontweight="bold")
B.text(15.6, 5.3, "SBS2", ha="right", va="center", fontsize=SMALL_PT, color=C["sbs2"], fontweight="bold")
B.text(13.4, 5.3, "SBS13", ha="right", va="center", fontsize=SMALL_PT, color=C["sbs13"], fontweight="bold")
B.text(15.6, -11.2, f"clock-like SBS1 + SBS5 · {len(CLK)} pairs", ha="right", va="center", fontsize=SMALL_PT, fontweight="bold")
B.text(15.6, -13.0, f"{n_oth_coh} other cohorts · {len(OTH)} pairs", ha="right", va="center", fontsize=SMALL_PT, color=C["ctrl_dark"])
B.text(-15.6, 5.6, "arc width ~ G² (half B)", fontsize=SMALL_PT, color=C["muted"], ha="left", va="center")

C2 = cv.ax(143, 52, 33, 11)
for y_, (lab, k, n) in zip((1, 0), (("held-out PCAWG half", N_CONF, N_FROZEN), ("external tumours", rep_ok, rep_tot))):
    C2.barh(y_, 100, color=C["band"], height=0.62)
    C2.barh(y_, k / n * 100, color=C["sbs13"], height=0.62)
    C2.text(-3, y_, lab, ha="right", va="center", fontsize=SMALL_PT)
    C2.text(k / n * 100 - 2, y_, f"{k}/{n}", ha="right", va="center", fontsize=SMALL_PT, color="white", fontweight="bold")
C2.set_yticks([])
C2.set_xlim(0, 100)
C2.set_xticks([0, 50, 100])
C2.spines["left"].set_visible(False)
C2.set_xlabel("pairs recurring (%)", labelpad=1)
cv.text(143, 69.6, f"control SBS1 vs SBS5: {neg_pc} and {neg_np} hits", fontsize=SMALL_PT, color=C["muted"])

RC = cv.ax(131, 74, 45, 18)
dist = np.arange(0, 16)
beyond = np.array([sum(v["n"] for v in pairs.values() if v["maxabs"] > d_) for d_ in dist])
RC.step(dist, beyond, where="post", color=C["ink"], lw=1.1)
RC.fill_between(dist, beyond, step="post", color=C["band"], lw=0)
for d_, lab, dx, dy in ((2, "Zhu 2017 (spectra vs\ngenome): weak beyond ±2", 0.7, 2), (4, "9-mer models ±4", 0.7, 6), (10, "Zhu 2017 scan\nto ±10", 0.6, 22)):
    v = beyond[d_]
    RC.plot(d_, v, "o", ms=3, color=C["rc_even"], zorder=4)
    RC.text(d_ + dx, v + dy, f"{v} · {lab}", fontsize=4.8, color=C["rc_even"], ha="left", va="bottom", linespacing=1.0)
assert beyond[2] == n_beyond2 and beyond[4] == n_beyond4 and beyond[10] == n_beyond10
RC.set_xlim(0, 15.6)
RC.set_ylim(0, 300)
RC.set_yticks([0, 100, 200])
RC.set_xticks([0, 5, 10, 15])
RC.set_xlabel("distance d from mutated base (bp)", labelpad=1)
RC.set_ylabel("pairs beyond d")

# ================================================================ panel c — targeting vs outcome
cv.label("c", 0, 99)
D = cv.ax(14, 104, 46, 35)
series = [("PCAWG_val_SBS2", C["sbs2"], "-", "o"), ("PCAWG_val_SBS13", C["sbs13"], "-", "o"),
          ("nonPCAWG_SBS2", C["sbs2"], (0, (2.2, 1.2)), "s"), ("nonPCAWG_SBS13", C["sbs13"], (0, (2.2, 1.2)), "s"),
          ("nonPCAWG_SBS5C", C["ctrl"], (0, (2.2, 1.2)), "s")]
for key, col, ls, mk in series:
    rows = st[key]["loop3_from_m3_p1"]
    x = np.array([r["L"] for r in rows]) + (-0.09 if "nonPCAWG" not in key else 0.09)
    y = np.array([r["or"] for r in rows])
    lo = np.array([r["ci95"][0] for r in rows])
    hi = np.array([r["ci95"][1] for r in rows])
    D.errorbar(x, y, yerr=[y - lo, hi - y], color=col, ls=ls, marker=mk, ms=2.4, lw=0.8, elinewidth=0.5, capsize=0,
               zorder=2 if "SBS5" in key else 3, mfc=col if mk == "o" else "white", mec=col, mew=0.6)
D.set_yscale("log", base=2)
D.set_yticks([1, 1.5, 2, 3, 4])
D.set_yticklabels(["1", "1.5", "2", "3", "4"])
D.set_ylim(0.85, 5.4)
D.set_xticks(range(6))
D.set_xticklabels(["0", "1", "2", "3", "4", "≥5"])
D.set_xlabel("stem pairs from closing pair (−3,+1)")
D.set_ylabel("odds ratio vs matched background")
D.axhline(1, color=C["faint"], lw=0.5, zorder=0)
end = {k: st[k]["loop3_from_m3_p1"][-1]["or"] for k, *_ in series}
D.set_xlim(-0.35, 6.3)
D.text(5.25, 4.45, f"{end['PCAWG_val_SBS2']:.2f}×\n{end['PCAWG_val_SBS13']:.2f}×", fontsize=SMALL_PT, ha="left", va="center", linespacing=1.0)
D.text(5.25, 3.45, f"{end['nonPCAWG_SBS2']:.2f}×\n{end['nonPCAWG_SBS13']:.2f}×", fontsize=SMALL_PT, ha="left", va="center", color=C["muted"], linespacing=1.0)
D.text(5.25, end["nonPCAWG_SBS5C"], f"{end['nonPCAWG_SBS5C']:.2f}×", fontsize=SMALL_PT, ha="left", va="center", color=C["ctrl_dark"])
from matplotlib.lines import Line2D  # noqa: E402

h = [Line2D([], [], color=C["sbs2"], lw=1.2, label="SBS2"), Line2D([], [], color=C["sbs13"], lw=1.2, label="SBS13"),
     Line2D([], [], color=C["ctrl"], lw=1.2, label="SBS5 (control)"),
     Line2D([], [], color=C["ink"], lw=0.8, marker="o", ms=2.4, label="held-out PCAWG"),
     Line2D([], [], color=C["ink"], lw=0.8, ls=(0, (2.2, 1.2)), marker="s", ms=2.4, mfc="white", label="external")]
D.legend(handles=h, loc="upper left", frameon=False, fontsize=SMALL_PT, handlelength=1.8, borderaxespad=0.2, labelspacing=0.25)
cv.text(14, 100, "Which cytosine? Hairpins raise both signatures alike", fontsize=SMALL_PT, fontweight="bold")
cv.text(72, 100, "Which mutation? (+2,+3) separates them, hairpin or not", fontsize=SMALL_PT, fontweight="bold", color=C["rc_odd"])

lim = 0.42
cmap = LinearSegmentedColormap.from_list("sbs2_sbs13", [C["sbs2"], "#FFFFFF", C["sbs13"]])
for k, (vec, ttl) in enumerate([(lin, "no stem pair at (−4,+2)"), (hp, "hairpin, stem ≥ 2 bp")]):
    E = cv.ax(78 + k * 29, 108, 23, 23)
    E.imshow(vec.reshape(4, 4), cmap=cmap, vmin=-lim, vmax=lim)
    for i in range(4):
        for j in range(4):
            v = vec.reshape(4, 4)[i, j]
            E.text(j, i, mf(v), ha="center", va="center", fontsize=4.4, color=C["ink"])
    E.set_xticks(range(4))
    E.set_xticklabels(list("ACGT"), fontsize=SMALL_PT)
    E.set_yticks(range(4))
    E.set_yticklabels(list("ACGT"), fontsize=SMALL_PT)
    E.tick_params(length=0, pad=1)
    for sp in E.spines.values():
        sp.set_visible(True)
        sp.set_color(C["faint"])
        sp.set_linewidth(0.4)
    E.set_title(ttl, fontsize=SMALL_PT, pad=2)
    E.set_xlabel("base at +3", fontsize=SMALL_PT, labelpad=1)
    if k == 0:
        E.set_ylabel("base at +2", fontsize=SMALL_PT, labelpad=1)
CB = cv.ax(88, 138, 32, 1.6)
CB.imshow(np.linspace(-lim, lim, 100).reshape(1, -1), aspect="auto", cmap=cmap, extent=[-lim, lim, 0, 1])
CB.set_yticks([])
CB.set_xticks([-0.4, 0, 0.4])
CB.set_xticklabels(["−0.4", "0", "+0.4"])
CB.tick_params(labelsize=SMALL_PT, length=1.5, pad=1)
for sp in CB.spines.values():
    sp.set_visible(False)
CB.text(-lim - 0.03, 0.5, "SBS2", fontsize=SMALL_PT, color=C["sbs2"], ha="right", va="center", fontweight="bold")
CB.text(lim + 0.03, 0.5, "SBS13", fontsize=SMALL_PT, color=C["sbs13"], ha="left", va="center", fontweight="bold")

G = cv.ax(152, 109, 24, 26)
for x_, (_, t) in enumerate(lad):
    G.bar(x_, t[2], width=0.62, color=C["rc_odd"], alpha=(1.0, 0.75, 0.5)[x_], lw=0)
    G.text(x_, t[2] + 15, f"{t[2]:,.0f}", ha="center", va="bottom", fontsize=SMALL_PT)
G.set_xticks(range(3))
G.set_xticklabels(["all", "no\nhairpin", "+ TCA\nonly"], fontsize=SMALL_PT, linespacing=1.0)
G.set_xlim(-0.6, 2.6)
G.set_ylim(0, 1150)
G.set_yticks([0, 500, 1000])
G.set_ylabel("(+2,+3) SBS2 vs SBS13, G²", fontsize=SMALL_PT)
cv.text(152, 104.5, "P ≥ 0.95, 49 tumours", fontsize=SMALL_PT, color=C["muted"])

# ================================================================ panel d — primer-template geometry + abasic chemistry
cv.label("d", 0, 145)
T = cv.blank(3, 145, 92, 38)
T.text(2, 1.2, "Geometry at the lesion", fontsize=SMALL_PT, fontweight="bold", va="top")
w, gx, yn, yt_ = 7.6, 11.0, 12.5, 20.5
pos = [5, 4, 3, 2, 1, 0, -1, -2]
T.add_patch(FancyBboxPatch((gx + 3.0 * w, yn - 3.2), 3.2 * w, yt_ - yn + w + 5.6, boxstyle="round,pad=0,rounding_size=4", fc="#F1F1F1", ec=C["faint"], lw=0.6, zorder=0))
T.text(gx + 4.95 * w, yn - 1.6, "polymerase", fontsize=SMALL_PT, color=C["muted"], ha="center", va="center")
for i, o in enumerate(pos):
    x = gx + i * w
    hot = o in (2, 3)
    if o == 0:
        T.add_patch(Rectangle((x + 0.3, yt_), w - 0.6, 6.2, fc="white", ec=fs.MUT["C>T"], lw=1.1, ls=(0, (2, 1)), zorder=3))
        T.text(x + w / 2, yt_ + 3.1, "abasic", ha="center", va="center", fontsize=4.6, color=fs.MUT["C>T"], zorder=4)
        T.add_patch(Rectangle((x + 0.3, yn), w - 0.6, 6.2, fc="white", ec=C["ink"], lw=0.7, ls=(0, (2, 1)), zorder=3))
        T.text(x + w / 2, yn + 3.1, "?", ha="center", va="center", fontsize=ANNOT_PT + 1, fontweight="bold", zorder=4)
    else:
        T.add_patch(Rectangle((x + 0.3, yt_), w - 0.6, 6.2, fc=C["rc_odd"] if hot else "#D9D9D9", ec="none", zorder=3))
        if o > 0:
            T.add_patch(Rectangle((x + 0.3, yn), w - 0.6, 6.2, fc="#F6C9A8" if hot else "#EBEBEB", ec=C["rc_odd"] if hot else "none", lw=0.6, zorder=3))
            T.plot([x + w / 2] * 2, [yn + 6.2, yt_], color=C["faint"], lw=0.8, zorder=2)
        T.text(x + w / 2, yt_ + 3.1, f"{o:+d}".replace("-", "−"), ha="center", va="center", fontsize=SMALL_PT,
               color="white" if hot else C["ink"], fontweight="bold" if hot else "normal", zorder=4)
        if o == 1:
            T.text(x + w / 2, yn + 3.1, "fixed", ha="center", va="center", fontsize=4.4, color=C["muted"], zorder=4)
for lab, yy_, e5, e3 in (("new", yn, "5′", "3′"), ("template", yt_, "3′", "5′")):
    T.text(gx - 0.8, yy_ + 3.1, f"{lab} {e5}", ha="right", va="center", fontsize=SMALL_PT)
T.text(gx + len(pos) * w + 0.6, yt_ + 3.1, "5′", ha="left", va="center", fontsize=SMALL_PT)
fs.arrow(T, gx + 6.4 * w, yn + 3.1, gx + 8.0 * w, yn + 3.1, ms=5, color=C["muted"])
T.text(gx + 7.2 * w, yn + 0.6, "copying", ha="center", va="bottom", fontsize=SMALL_PT, color=C["muted"])
T.plot([gx + 2 * w + 0.3, gx + 2 * w + 0.3, gx + 4 * w - 0.3, gx + 4 * w - 0.3], [yt_ + 8.0, yt_ + 9.4, yt_ + 9.4, yt_ + 8.0], color=C["rc_odd"], lw=0.8)
T.text(gx + 3 * w, yt_ + 10.2, "(+3, +2): copied just before the lesion,\nnow in the duplex behind the active site", ha="center", va="top",
       fontsize=SMALL_PT, color=C["rc_odd"], fontweight="bold", linespacing=1.1)
H = cv.blank(97, 145, 81, 38)
H.text(0, 1.2, "From uracil to mutation", fontsize=SMALL_PT, fontweight="bold", va="top")
fs.box(H, 0.5, 13, 11.5, 9, "uracil\n(was C)", fc="white", ec=fs.MUT["C>T"], fs=SMALL_PT)
fs.box(H, 25, 22.5, 13, 9, "abasic\nsite", fc="white", ec=fs.MUT["C>T"], fs=SMALL_PT, style=(0, (2, 1)))
fs.arrow(H, 12, 19.5, 25, 26.5, ms=5)
H.text(16.8, 26.6, "UNG\ncuts out", fontsize=SMALL_PT, ha="center", va="center", color=C["muted"], linespacing=1.0)
out = [(7.0, "C>T", "SBS2", fs.MUT["C>T"], C["sbs2"]), (21.0, "C>A", "SBS13", "#1590BA", C["sbs13"]), (31.0, "C>G", "SBS13", C["ink"], C["sbs13"])]
for yc_, mut, sig, col, sc in out:
    fs.box(H, 58, yc_ - 3.4, 13, 7.2, "", fc="white", ec=col, lw=0.8)
    H.text(64.5, yc_ - 1.1, mut, ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold", color=col)
    H.text(64.5, yc_ + 1.9, sig, ha="center", va="center", fontsize=4.8, color=sc, fontweight="bold")
fs.arrow(H, 12, 15.0, 57.6, 5.8, ms=5)
H.text(32, 8.4, "copied directly", fontsize=SMALL_PT, ha="center", va="bottom", rotation=0, color=C["ink"],
       bbox=dict(fc="white", ec="none", pad=0.4))
for yc_, ins, yl in ((9.2, "insert A", 16.2), (21.0, "insert T", 22.8), (31.0, "insert C (REV1)", 30.6)):
    fs.arrow(H, 38, 27, 57.6, yc_, ms=5, color=C["rc_odd"], lw=0.9)
    H.text(46.5, yl, ins, fontsize=SMALL_PT, ha="center", va="center", color=C["rc_odd"], bbox=dict(fc="white", ec="none", pad=0.4), zorder=5)
H.plot([72.2, 73.4, 73.4, 72.2], [18, 18, 34, 34], color=C["rc_odd"], lw=0.8)
H.text(74.0, 26, "purely\npost-\nexcision", fontsize=SMALL_PT, ha="left", va="center", color=C["rc_odd"], fontweight="bold", linespacing=1.05)
H.text(72.4, 7.0, "two\nroutes", fontsize=SMALL_PT, ha="left", va="center", color=C["muted"], linespacing=1.05)

cv.save("fig1_discovery")
