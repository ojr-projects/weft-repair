"""Figure 5 — Normal human epithelium, yeast Ung1 stage dissection, and the
sample-size boundaries of the Phase 3 extensions. Deterministic; reads only
committed artifacts.

Inputs
  results/p3c_normal_tissue_confirmatory.json
  results/p3e_causal_yeast_aid_confirmatory.json
  results/p3_posthoc_audit4_repro.json   (post-hoc, non-confirmatory donor-concentration audit)
"""
from __future__ import annotations

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

import figstyle as fs
from figstyle import ANNOT_PT, C, SMALL_PT

p3c = fs.load("results/p3c_normal_tissue_confirmatory.json")
p3e = fs.load("results/p3e_causal_yeast_aid_confirmatory.json")
rep = fs.load("results/p3_posthoc_audit4_repro.json")

N1 = p3c["family_p3c_1_normal_apobec"]
WANG = N1["P3C-1A_Wang2023_Normal_SmallIntestine"]
LAW = N1["P3C-1B_Lawson2020_Normal_Bladder_WGS"]
POOL = N1["secondary_P3C-1_pooled"]
N2 = p3c["family_p3c_2_duplex_and_panbody"]
NANO = N2["P3C-2A_Abascal2021_NanoSeq"]
MOORE = N2["P3C-2B_Moore2021_PanBody_exclSB"]
PUZ = p3e["family_p3e_1_puzon_yeast"]
TAY = p3e["family_p3e_2_taylor_yeast_deaminases"]["confirmatory"]
MAC = p3e["family_p3e_3_machado_bcell_aid"]["confirmatory"]
CONC = rep["p3c_donor_concentration"]

wc = WANG["confirmatory"]["counts"]
cg_ca = wc["n_cg"] / wc["n_ca"]
law_sf = LAW["confirmatory"]["H1a_CG_vs_CA"]["p_signflip_1s_pos"]
law_k = LAW["confirmatory"]["H1a_CG_vs_CA"]["K_inf_donors"]
mo = CONC["moore2021_excl_small_intestine"]
na = CONC["abascal2021_nanoseq"]
shared = set(CONC["donor_overlaps_atomic"]["wang_vs_moore"])
assert WANG["confirmatory"]["family_pass_at_005"] == {"H1a": True, "H1b": False, "H2a": True, "H2b": True}
assert sum(PUZ["confirmatory"]["family_pass_at_005"].values()) == 5
assert sum(MOORE["confirmatory"]["family_pass_at_005"].values()) == 3
assert sum(NANO["confirmatory"]["family_pass_at_005"].values()) == 0
assert abs(sum(d["share_pct"] for d in mo["top_donors"][:3]) - mo["top3_cum_share_pct"]) < 0.02
pc = PUZ["confirmatory"]
ps = PUZ["secondary"]["stage2_ung1_excision_CT_vs_ung1_CT"]


def m(s):
    return s.replace("-", "−")


def clipped_ci(ax, y, g, lo, hi, xl, color, marker="o", ms=3.0, mfc=None, lw=0.9, z=3):
    a, b = max(lo, xl[0]), min(hi, xl[1])
    ax.plot([a, b], [y, y], color=color, lw=lw, solid_capstyle="butt", zorder=z)
    for end, clip, mk in ((a, lo < xl[0], "<"), (b, hi > xl[1], ">")):
        if clip:
            ax.plot(end, y, marker=mk, ms=2.6, color=color, mew=0, zorder=z)
        else:
            ax.plot([end, end], [y - 0.13, y + 0.13], color=color, lw=0.5, zorder=z)
    if xl[0] <= g <= xl[1]:
        ax.plot(g, y, marker=marker, ms=ms, color=color, mfc=mfc or color, mew=0.8, zorder=z + 1)


# ------------------------------------------------------------------ legend
LEG = [
    ("", "The (+2,+3) RC-odd signal is followed outside cancer: into normal human tissue and into yeast in which the uracil-removal step can be switched off. "
     "γ is defined as in Fig. 4 (0 = two mutation types use downstream context identically)."),
    ("a)", f"Normal tissue that carries APOBEC mutations. C>G vs C>A is positive in small-intestine crypts (Wang 2023) and bladder urothelium (Lawson 2020), and "
     f"the direct C>G vs C>T contrast is strongly positive in both. Lawson rests on {law_k} donors and its exact sign-flip test gives p = {law_sf:.3f}, "
     f"so treat it as supportive, not decisive. Wang fails the C>A-vs-C>T bound (red ×): its C>G:C>A ratio is only {cg_ca:.2f}:1, consistent with extra non-APOBEC C>A "
     "(for example SBS18) diluting the class. Hollow = both cohorts pooled (secondary). Grey = low-burden duplex NanoSeq (Abascal 2021), "
     "exploratory only and far too wide to read; arrowheads mark intervals cut at the panel edge."),
    ("b)", "Why yeast helps. APOBEC turns C into uracil (U). Copying straight over U gives C>T. If the enzyme Ung1 first cuts U out, the empty "
     "(abasic) site is copied by error-prone polymerases that insert C or A, giving C>G or C>A. Deleting UNG1 (ung1Δ) closes the lower route."),
    ("c)", "Yeast APOBEC clones (Puzon 2026; mph1Δ background, Ung1 intact) pass all 5 pre-registered tests. Contrasts that cross the Ung1 step (orange) "
     "are positive, while C>T-vs-C>T controls with and without Ung1 sit at 0. This is consistent with the signal arising after uracil excision; it "
     "does not prove it. Taylor 2013 yeast AID/APOBEC3G and Machado 2022 human B-cell AID were not detected, but their intervals are so wide that "
     "this is 'not measurable at this sample size', not 'absent'."),
    ("d)", f"Germline-style tests (Fig. 3) on all normal somatic mutations. Top: share of mutations from each donor. In Moore 2021, 3 donors give "
     f"{mo['top3_cum_share_pct']:.1f}% of calls (effective donors ≈ {mo['k_eff_inv_herfindahl_calls']:.1f}), and those same 3 donors are also in "
     "Wang 2023 (hatched), so Moore is not an independent replication and may carry germline leakage. Bottom: Holm-adjusted p for the four Fig. 3 tests (two upstream shape pairs; downstream C>G and C>A, each vs C>T); Moore "
     "passes 3/4, NanoSeq 0/4. In NanoSeq, donor-clustered errors could not be evaluated (effective clusters ≈ 1)."),
    ("e)", "Where detection stops. Each point is one γ estimate. x = mutations in the two compared classes; y = half-width of its 95% CI. Filled "
     "points exclude 0. Below the dotted line a yeast-sized effect (γ ≈ 0.25) could be seen; the failed cohorts all sit above it. Shaded band in a: the ±0.25 C>A-vs-C>T bound. "
     "The Machado B-cell vs non-AID contrast (a difference of differences with no single count) is omitted."),
]

cv = fs.Canvas(panel_h_mm=128, legend=LEG,
               title="Fig. 5 | The (+2,+3) signal is present in normal human epithelium and appears in yeast only along the uracil-excision route.")

# ================================================================ panel a — normal tissue forest (3 small multiples)
cv.label("a", 0, 0)
rows_a = [
    ("Wang 2023", f"small-intestine crypts · {WANG['confirmatory']['counts']['n_donors']} donors", WANG["confirmatory"], "main"),
    ("Lawson 2020", f"bladder urothelium · {LAW['confirmatory']['counts']['n_donors']} donors", LAW["confirmatory"], "main"),
    ("Pooled", f"secondary · {POOL['counts']['n_donors']} donors", POOL, "pool"),
    ("NanoSeq", f"Abascal 2021 · exploratory", NANO["exploratory_tcw_apobec"], "nano"),
]
cols = [("H1a_CG_vs_CA", "C>G vs C>A"), ("H1b_CA_vs_CT_lt025", "C>A vs C>T (bound)"), ("direct_CG_vs_CT", "direct  C>G vs C>T")]
xl = (-0.5, 1.4)
ya = np.array([3.0, 2.0, 1.0, -0.1])
for j, (key, title) in enumerate(cols):
    A = cv.ax(36 + j * 20.5, 7, 18, 34)
    A.patch.set_alpha(0)
    if key.startswith("H1b"):
        A.axvspan(-0.25, 0.25, color=C["band"], lw=0, zorder=0)
    A.axvline(0, color=C["faint"], lw=0.6, zorder=1)
    for y_, (nm, sub, blk, kind) in zip(ya, rows_a):
        h = blk[key]
        col = {"main": C["ink"], "pool": C["ink"], "nano": C["ctrl"]}[kind]
        clipped_ci(A, y_, h["gamma_hat"], *h["ci95_gamma_t"], xl, col, mfc="white" if kind == "pool" else None)
        if key.startswith("H1b") and nm == "Wang 2023":
            A.text(h["ci95_gamma_t"][1] + 0.16, y_ - 0.36, f"C>G:C>A\n{cg_ca:.2f}:1", ha="center", va="top", fontsize=4.0,
                   color=C["fail"], linespacing=1.0)
            A.text(h["ci95_gamma_t"][1] + 0.08, y_, "×", color=C["fail"], fontsize=7, ha="left", va="center", family="DejaVu Sans",
                   fontweight="bold")
        if j == 0:
            A.text(-0.12, y_ + 0.14, nm, transform=A.get_yaxis_transform(), ha="right", va="center", fontsize=SMALL_PT,
                   color=C["muted"] if kind == "nano" else C["ink"])
            A.text(-0.12, y_ - 0.24, sub, transform=A.get_yaxis_transform(), ha="right", va="center", fontsize=4.5, color=C["muted"])
    A.set_xlim(*xl)
    A.set_ylim(-0.75, 3.6)
    A.set_yticks([])
    A.spines["left"].set_visible(False)
    A.set_xticks([0, 0.5, 1.0])
    A.set_xticklabels(["0", "0.5", "1"])
    A.set_title(title, fontsize=SMALL_PT, pad=2, fontweight="bold", color=C["ink"])
    if j == 1:
        A.set_xlabel("γ (+2,+3) RC-odd")
    if j == 0:
        A.text(0.53, 1.62, f"sign-flip p = {law_sf:.3f}", ha="center", va="top", fontsize=4.4, color=C["muted"])


# ================================================================ panel b — Ung1 pathway schematic
cv.label("b", 99, 0)
B = cv.blank(102, 2, 77, 48)
# substrate
B.text(2.6, 5, "5′", fontsize=SMALL_PT, va="center", ha="right")
fs.base_tile(B, 3.4, 2.6, 4.8, "T", fs=ANNOT_PT)
fs.base_tile(B, 9.3, 2.6, 4.8, "C", fs=ANNOT_PT, ec=fs.MUT["C>T"], lw=1.4)
fs.base_tile(B, 15.2, 2.6, 4.8, "A", fs=ANNOT_PT)
B.text(20.8, 5, "3′", fontsize=SMALL_PT, va="center", ha="left")
fs.arrow(B, 11.7, 8.2, 11.7, 15.8, ms=5)
B.text(13, 12, "APOBEC\ndeaminates", fontsize=SMALL_PT, va="center", ha="left", color=C["muted"], linespacing=1.05)
fs.base_cell(B, 9.2, 16.5, 5, "U", fc="#FCE8E8", ec=fs.MUT["C>T"], fs=ANNOT_PT, bold=True)
# upper route: replicate over U -> C>T
fs.arrow(B, 14.6, 18.0, 50, 9.0, ms=5, color=C["ink"])
B.text(30, 10.2, "copy over U", fontsize=SMALL_PT, rotation=-14.5, ha="center", va="bottom", color=C["ink"])
fs.box(B, 51, 5.0, 22, 8.5, "", fc="white", ec=fs.MUT["C>T"], lw=0.8)
B.text(62, 7.3, "C>T", ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold", color=fs.MUT["C>T"])
B.text(62, 11.3, "SBS2-like", ha="center", va="center", fontsize=4.7, color=C["muted"])
# lower route: Ung1 excision -> abasic -> TLS -> C>G / C>A
fs.arrow(B, 14.6, 20.5, 25.5, 30.5, ms=5, color=C["rc_odd"], lw=0.9)
B.text(17.5, 28.0, "Ung1\ncuts U out", fontsize=SMALL_PT, ha="right", va="center", color=C["rc_odd"], fontweight="bold", linespacing=1.05)
fs.box(B, 25.8, 28.0, 12.5, 7.0, "", fc="white", ec=C["rc_odd"], lw=0.8, style=(0, (2, 1)))
B.text(32.05, 31.5, "abasic\nsite", ha="center", va="center", fontsize=4.8, color=C["rc_odd"], linespacing=1.0)
fs.arrow(B, 38.6, 31.5, 50.5, 26.0, ms=5, color=C["rc_odd"], lw=0.9)
fs.arrow(B, 38.6, 31.5, 50.5, 38.0, ms=5, color=C["rc_odd"], lw=0.9)
B.text(32.05, 36.0, "error-prone copying\ninserts C or A", fontsize=4.6, ha="center", va="top", color=C["muted"], linespacing=1.0)
fs.box(B, 51, 21.5, 22, 8.5, "", fc="white", ec=C["ink"], lw=0.8)
B.text(62, 23.8, "C>G", ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold", color=C["ink"])
B.text(62, 27.8, "SBS13-like", ha="center", va="center", fontsize=4.7, color=C["muted"])
fs.box(B, 51, 33.5, 22, 8.5, "", fc="white", ec=fs.MUT["C>A"], lw=0.8)
B.text(62, 35.8, "C>A", ha="center", va="center", fontsize=ANNOT_PT, fontweight="bold", color="#1590BA")
B.text(62, 39.8, "SBS13-like", ha="center", va="center", fontsize=4.7, color=C["muted"])
# ung1 delta block
B.plot([19.5, 22.6], [23.5, 26.5], color=C["fail"], lw=1.3)
B.plot([19.5, 22.6], [26.5, 23.5], color=C["fail"], lw=1.3)
B.text(1, 43.5, "ung1Δ: lower route closed → U can only give C>T", fontsize=SMALL_PT, color=C["fail"], ha="left", va="center")

# ================================================================ panel c — yeast + AID forest
cv.label("c", 0, 54)
Cx = cv.ax(41, 60, 26, 56)
rows_c = [
    ("E1a", "C>G vs C>T", "mph1Δ, TCN", pc["E1a_mph1_TCN_CG_vs_CT"], "cross"),
    ("E1b", "C>G vs C>A", "mph1Δ, TCN", pc["E1b_mph1_TCN_CG_vs_CA"], "cross"),
    ("E1e", "C>G vs ung1Δ C>T", "", pc["E1e_mph1_CG_vs_ung1_CT"], "cross"),
    ("ctrl", "mph1Δ C>T vs ung1Δ C>T", "", ps["mph1_CT_vs_ung1_CT"], "ctrl"),
    ("ctrl", "WT C>T vs ung1Δ C>T", "", ps["WT_CT_vs_ung1_CT"], "ctrl"),
    ("E2a", "AID + A3G yeast", "Taylor 2013", TAY["E2a_BY4741_AIDs_plus_A3Gs_CG_vs_CT"], "nd"),
    ("E2b", "AID alone yeast", "Taylor 2013", TAY["E2b_BY4741_AIDs_alone_CG_vs_CT"], "nd"),
    ("E3a", "B-cell IG, WRC", "Machado 2022", MAC["E3a_MemB_IG_WRC_CG_vs_CT"], "nd"),
    ("E3c", "B-cell vs non-AID", "Machado 2022", MAC["E3c_MemB_vs_NonAID_WRC_dd"], "nd"),
]
yc = np.array([8.6, 7.6, 6.6, 5.2, 4.2, 2.8, 1.8, 0.8, -0.2])
xlc = (-1.0, 1.6)
Cx.axvline(0, color=C["faint"], lw=0.6)
for y_, (tid, lab, sub, h, kind) in zip(yc, rows_c):
    g = h.get("gamma_hat", h.get("gamma_dd"))
    lo, hi = h.get("ci95_gamma_t") or h.get("ci95_gamma_dd_t")
    col = {"cross": C["accent"], "ctrl": C["ctrl_dark"], "nd": C["sky"]}[kind]
    clipped_ci(Cx, y_, g, lo, hi, xlc, col, marker="s" if kind == "ctrl" else "o", mfc="white" if kind == "nd" else None)
    Cx.text(-0.06, y_ + (0.12 if sub else 0), lab, transform=Cx.get_yaxis_transform(), ha="right", va="center", fontsize=4.9)
    if sub:
        Cx.text(-0.06, y_ - 0.3, sub, transform=Cx.get_yaxis_transform(), ha="right", va="center", fontsize=4.3, color=C["muted"])
    if tid != "ctrl":
        Cx.text(-0.92, y_ + 0.12, "", fontsize=4)
for yhead, txt, col in ((9.35, "Puzon 2026 yeast APOBEC · 5/5 pass", C["accent"]), (5.85, "excision controls", C["ctrl_dark"]),
                        (3.45, "AID systems · 0/5 pass", "#3A8FC0")):
    Cx.text(-1.45, yhead, txt, transform=Cx.get_yaxis_transform(), ha="left", va="center", fontsize=4.9, fontweight="bold", color=col)
Cx.set_xlim(*xlc)
Cx.set_ylim(-0.7, 9.7)
Cx.set_yticks([])
Cx.spines["left"].set_visible(False)
Cx.set_xticks([-1, 0, 1])
Cx.set_xticklabels(["−1", "0", "1"])
Cx.set_xlabel("γ (+2,+3) RC-odd")

# ================================================================ panel d — Moore vs NanoSeq: donor concentration + holm p
cv.label("d", 71, 54)
D1 = cv.ax(84, 62, 36, 13)
for yi, (blk, name) in enumerate(((mo, "Moore 2021"), (na, "NanoSeq"))):
    left = 0.0
    yy = 1 - yi
    for d_ in blk["top_donors"]:
        ids = set(d_["donor_id"].split("/"))
        is_sh = bool(ids & shared) and blk is mo
        D1.barh(yy, d_["share_pct"], left=left, height=0.62, color=C["rc_even"] if blk is mo else C["ctrl"],
                ec="white", lw=0.4, hatch="//////" if is_sh else None, alpha=1.0)
        left += d_["share_pct"]
    D1.barh(yy, 100 - left, left=left, height=0.62, color=C["band"], ec="white", lw=0.4)
    D1.text(-2, yy, name, ha="right", va="center", fontsize=SMALL_PT)
    D1.text(101, yy, f"{blk['n_donors']} donors\neff. {blk['k_eff_inv_herfindahl_calls']:.1f}", ha="left", va="center",
            fontsize=4.3, color=C["muted"], linespacing=1.0)
D1.set_xlim(0, 100)
D1.set_ylim(-0.5, 1.5)
D1.set_yticks([])
D1.spines["left"].set_visible(False)
D1.set_xticks([0, 50, 100])
D1.tick_params(axis="x", labelsize=5.0)
D1.set_xlabel("% of mutation calls, by donor", labelpad=1)
D1.text(mo["top3_cum_share_pct"] / 2, 1.42, f"top 3 = {mo['top3_cum_share_pct']:.1f}%, also in Wang", ha="center", va="bottom", fontsize=4.4,
        color=C["rc_even"])
D2 = cv.ax(84, 87, 36, 25)
tests = [("H4a", "H4a_m5m4_dG_Roll_Twist_3df_sand"), ("H4b", "H4b_m5m3_T9_sand"), ("H5a", "H5a_VCN_CG_vs_CT_Zodd_sand_2s"),
         ("H5b", "H5b_VCN_CA_vs_CT_Zodd_sand_2s")]
xs = np.arange(4)
for off, blk, col in ((-0.18, MOORE, C["rc_even"]), (0.18, NANO, C["ctrl"])):
    hp = blk["confirmatory"]["family_holm_p"]
    vals = [-np.log10(hp[k]) for _, k in tests]
    D2.bar(xs + off, vals, width=0.34, color=col, lw=0)
    for x_, v in zip(xs + off, vals):
        if v == 0:
            D2.text(x_, 0.06, "p=1", ha="center", va="bottom", fontsize=3.9, color=C["muted"], rotation=90)
D2.axhline(-np.log10(0.05), color=C["fail"], lw=0.6, ls=(0, (2, 1.5)))
D2.text(-0.5, -np.log10(0.05) + 0.06, "p = 0.05", ha="left", va="bottom", fontsize=4.4, color=C["fail"])
D2.set_xticks(xs)
D2.set_xticklabels(["up\n(−5,−4)", "up\n(−5,−3)", "down\nC>G/C>T", "down\nC>A/C>T"], fontsize=4.7)
D2.set_ylabel("−log$_{10}$ Holm p")
D2.set_ylim(0, 3.6)
D2.set_xlim(-0.55, 3.55)
h = [Rectangle((0, 0), 1, 1, color=C["rc_even"], label="Moore 2021 · 3/4"), Rectangle((0, 0), 1, 1, color=C["ctrl"], label="NanoSeq · 0/4")]
D2.legend(handles=h, loc="upper right", frameon=False, fontsize=4.6, handlelength=0.9, handleheight=0.7, borderaxespad=0.1,
          bbox_to_anchor=(1.0, 1.03))

# ================================================================ panel e — detection boundary
cv.label("e", 124, 54)
E = cv.ax(136, 62, 40, 50)


def n_of(h):
    if "n_a_informative" in h:
        return h["n_a_informative"] + h["n_b_informative"]
    return h["n_a"] + h["n_b"]


wc_ = WANG["confirmatory"]
lc_ = LAW["confirmatory"]
pts = [
    ("Wang H1a", wc_["H1a_CG_vs_CA"], "normal"), ("Wang direct", wc_["direct_CG_vs_CT"], "normal"),
    ("Lawson H1a", lc_["H1a_CG_vs_CA"], "normal"), ("Lawson direct", lc_["direct_CG_vs_CT"], "normal"),
    ("NanoSeq H1a", NANO["exploratory_tcw_apobec"]["H1a_CG_vs_CA"], "nano"),
    ("NanoSeq direct", NANO["exploratory_tcw_apobec"]["direct_CG_vs_CT"], "nano"),
    ("E1a", pc["E1a_mph1_TCN_CG_vs_CT"], "yeast"), ("E1b", pc["E1b_mph1_TCN_CG_vs_CA"], "yeast"),
    ("E1e", pc["E1e_mph1_CG_vs_ung1_CT"], "yeast"),
    ("Taylor E2a", TAY["E2a_BY4741_AIDs_plus_A3Gs_CG_vs_CT"], "aid"), ("Taylor E2b", TAY["E2b_BY4741_AIDs_alone_CG_vs_CT"], "aid"),
    ("Machado E3a", MAC["E3a_MemB_IG_WRC_CG_vs_CT"], "aid"),
]
DISP = {"Wang H1a": "Wang C>G/C>A", "Lawson H1a": "Lawson C>G/C>A", "NanoSeq H1a": "NanoSeq C>G/C>A",
        "E1a": "yeast C>G/C>T", "E1b": "yeast C>G/C>A", "E1e": "yeast vs ung1Δ",
        "Taylor E2a": "Taylor AID+A3G", "Taylor E2b": "Taylor AID", "Machado E3a": "Machado B-cell"}
colmap = {"normal": C["ink"], "nano": C["ctrl"], "yeast": C["accent"], "aid": C["sky"]}
offs = {"Wang H1a": (-4, 5), "Wang direct": (4, -4), "Lawson H1a": (4, 2), "Lawson direct": (-4, -5),
        "NanoSeq H1a": (3, 7), "NanoSeq direct": (4, 0), "E1a": (-4, 0), "E1b": (4, 0), "E1e": (0, -6),
        "Taylor E2a": (-4, 0), "Taylor E2b": (4, 0), "Machado E3a": (4, 0)}
for name, h, kind in pts:
    lo, hi = h["ci95_gamma_t"]
    hw = (hi - lo) / 2
    n = n_of(h)
    excl = lo > 0 or hi < 0
    col = colmap[kind]
    E.plot(n, hw, "o", ms=3.4, color=col, mfc=col if excl else "white", mew=0.9, zorder=3)
    dx, dy = offs[name]
    E.annotate(DISP.get(name, name), (n, hw), xytext=(dx, dy), textcoords="offset points", fontsize=4.3, ha="left" if dx > 0 else ("right" if dx < 0 else "center"),
               va="center", color=C["muted"])
E.axhline(0.25, color=C["ink"], lw=0.5, ls=(0, (1, 1.2)))
E.text(1.4e5, 0.265, "γ ≈ 0.25 detectable below", ha="right", va="bottom", fontsize=4.4, color=C["ink"])
E.set_xscale("log")
E.set_yscale("log")
E.set_xlim(150, 1.5e5)
E.set_ylim(0.08, 10)
E.set_yticks([0.1, 0.25, 1, 3, 10])
E.set_yticklabels(["0.1", "0.25", "1", "3", "10"])
E.set_xlabel("informative mutations (2 classes)")
E.set_ylabel("95% CI half-width")
h = [Line2D([], [], marker="o", ls="", color=colmap[k], ms=3, label=l)
     for k, l in (("normal", "normal tissue"), ("nano", "NanoSeq"), ("yeast", "yeast APOBEC"), ("aid", "AID (yeast, B cell)"))]
E.legend(handles=h, loc="upper right", frameon=False, fontsize=4.4, handletextpad=0.1, borderaxespad=0.1, labelspacing=0.25)

cv.save("fig5_normal_yeast")
