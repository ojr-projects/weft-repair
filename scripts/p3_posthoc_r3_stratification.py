#!/usr/bin/env python3
"""Post-hoc stratification & plain-language effect sizes for Round-3 manuscript polish:
  1. Co-primary SBS13 C>G vs SBS2 C>T alongside SBS13 C>G vs C>A across all 4 cohorts
     at P >= 0.70 and high-purity P >= 0.95 (with raw C>G:C>A & C>G:C>T ratios).
  2. Dual-contrast replication-strand (OK-Seq RFD) TOST (±0.30) for BOTH C>G vs C>T
     and C>G vs C>A across all 4 cohorts + unified confounder_dual_contrast_matrix.
  3. Trinucleotide-stratum homogeneity (TCA, TCC, TCG, TCT) + Cochran's Q across TCN.
  4. Tumour-type / organ-group stratification + informative donor breakdown + Cochran's Q.
  5. Plain-English 16-dinucleotide (+2,+3) raw ratios and donor x trinucleotide
     Mantel-Haenszel odds ratios (RBG + delete-1 donor jackknife SE) + single-position
     +2 and +3 marginals.

Read-only with respect to all frozen confirmatory scripts and outputs.
Outputs: results/p3_posthoc_r3_stratification.json
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
import pyBigWig
from scipy.stats import chi2, norm, pearsonr, spearmanr, t as t_dist

ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = ROOT / "src"
SCRIPTS_DIR = ROOT / "scripts"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from weft_repair import inference as wi, phys as wp
import v03_val_dev_confirmatory as v03
import v04_vault_final_confirmatory as v04
import p3b_pog570_somatic_confirmatory as p3b
import p3_posthoc_ytca_and_tcr as post1

OUT_JSON = ROOT / "results" / "p3_posthoc_r3_stratification.json"
BASES = "ACGT"
DINUCS = [a + b for a in BASES for b in BASES]
TCN_STRATA: List[Tuple[str, int]] = [
    ("TCA", 3 * 4 + 0),
    ("TCC", 3 * 4 + 1),
    ("TCG", 3 * 4 + 2),
    ("TCT", 3 * 4 + 3),
]

FROZEN_FILES = {
    "PCAWG_dev": ROOT / "results" / "v03_dev_dryrun_confirmatory.json",
    "PCAWG_val_dev": ROOT / "results" / "v03_val_dev_confirmatory.json",
    "nonPCAWG_WGS": ROOT / "results" / "v04_vault_final_confirmatory.json",
    "POG570_WGS": ROOT / "results" / "p3b_pog570_somatic_confirmatory_v2_strandfix.json",
}


# ---------------------------------------------------------------------------
# Canonical tumour-type grouping across PCAWG, nonPCAWG, and POG570
# ---------------------------------------------------------------------------

def map_organ_group(raw_label: str) -> str:
    """Map cohort-specific cancer-type strings onto shared organ-level groups."""
    s = (raw_label or "").strip()
    if s in ("BRCA",) or s.startswith("Breast-"):
        return "Breast"
    if s in ("BLCA",) or s.startswith("Bladder-"):
        return "Bladder"
    if s in ("HNSC",) or s.startswith("Head-"):
        return "Head_and_Neck"
    if s in ("CERV",) or s.startswith("Cervix-"):
        return "Cervix"
    if s in ("LUNG",) or s.startswith("Lung-"):
        return "Lung"
    if s in ("ESCA",) or s.startswith("Eso-"):
        return "Oesophagus"
    if s in ("STAD",) or s.startswith("Stomach-"):
        return "Stomach"
    if s in ("COLO",) or s.startswith("ColoRect-"):
        return "Colorectal"
    if s in ("UCEC",) or s.startswith("Uterus-"):
        return "Uterus"
    if s in ("OV",) or s.startswith("Ovary-"):
        return "Ovary"
    if s in ("PANC",) or s.startswith("Panc-"):
        return "Pancreas"
    if s in ("CHOL",) or s.startswith("Biliary-"):
        return "Biliary"
    if s in ("PRAD",) or s.startswith("Prost-"):
        return "Prostate"
    if s in ("SKCM", "UVM") or "Melanoma" in s:
        return "Melanoma"
    if s in ("ALL", "AML", "LYMP") or s.startswith(("Lymph-", "Blood-", "Myeloid-")):
        return "Lymphoid_Leukaemia"
    return "Other"


# ---------------------------------------------------------------------------
# Statistical helpers: CR1, Cochran's Q, RFD TOST, and Mantel-Haenszel OR
# ---------------------------------------------------------------------------

def safe_eval_h1_pair(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    b_23: np.ndarray,
    *,
    seed: int = 2026121151,
) -> dict:
    """Thin wrapper over post1.eval_h1_pair returning uniform schema even when K < 2."""
    n_a = int(np.sum(m_a))
    n_b = int(np.sum(m_b))
    res = post1.eval_h1_pair(arr20, tri_arr, donor_arr, m_a, m_b, b_23, seed=seed)
    res["n_a_total_subset"] = n_a
    res["n_b_total_subset"] = n_b
    res["ratio_b_over_a"] = round(float(n_b / max(n_a, 1)), 4) if n_a > 0 else None
    return res


def cochrans_q(entries: Sequence[dict], *, min_k_inf: int = 3) -> dict:
    """Inverse-variance Cochran's Q homogeneity test over subgroup H1 estimates."""
    valid = [
        e for e in entries
        if (not e.get("too_few_clusters", True))
        and int(e.get("K_inf", 0)) >= min_k_inf
        and math.isfinite(float(e.get("se_conservative", float("inf"))))
        and float(e.get("se_conservative", 0.0)) > 0.0
    ]
    if len(valid) < 2:
        return {"k_strata": len(valid), "underpowered": True}
    g = np.array([float(e["gamma_hat"]) for e in valid], dtype=np.float64)
    w = np.array([1.0 / (float(e["se_conservative"]) ** 2) for e in valid], dtype=np.float64)
    w_sum = float(np.sum(w))
    g_fe = float(np.sum(w * g) / w_sum)
    se_fe = 1.0 / math.sqrt(w_sum)
    q_stat = float(np.sum(w * ((g - g_fe) ** 2)))
    df = len(valid) - 1
    p_het = float(chi2.sf(q_stat, df=df))
    i2 = max(0.0, (q_stat - df) / q_stat) * 100.0 if q_stat > 0 else 0.0
    return {
        "k_strata": len(valid),
        "gamma_fixed_eff": round(g_fe, 4),
        "se_fixed_eff": round(se_fe, 4),
        "Q": round(q_stat, 3),
        "df": int(df),
        "p_het": float(f"{p_het:.3e}"),
        "I2_pct": round(i2, 1),
    }


def eval_rfd_dd(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    m_lag: np.ndarray,
    m_lead: np.ndarray,
    b_23: np.ndarray,
    *,
    margin: float = 0.30,
) -> dict:
    """Exact replica of v03/v04/p3b H3 RFD lagging-vs-leading dd + delete-1 donor jackknife TOST."""
    i2, i3 = v03.OFF_IDX_20[2], v03.OFF_IDX_20[3]
    idx00 = np.flatnonzero(m_lead & m_a)
    idx01 = np.flatnonzero(m_lead & m_b)
    idx10 = np.flatnonzero(m_lag & m_a)
    idx11 = np.flatnonzero(m_lag & m_b)
    if any(len(x) == 0 for x in (idx00, idx01, idx10, idx11)):
        return {"too_few_clusters": True, "counts_leadA_leadB_lagA_lagB": [len(idx00), len(idx01), len(idx10), len(idx11)]}

    all_idx = np.concatenate([idx00, idx01, idx10, idx11])
    cond_r = np.concatenate([
        np.zeros(len(idx00) + len(idx01), dtype=np.int8),
        np.ones(len(idx10) + len(idx11), dtype=np.int8),
    ])
    grp_r = np.concatenate([
        np.zeros(len(idx00), dtype=np.int8), np.ones(len(idx01), dtype=np.int8),
        np.zeros(len(idx10), dtype=np.int8), np.ones(len(idx11), dtype=np.int8),
    ])
    t00, t01, t10, t11 = wp.build_stratified_factorial_tables(arr20[all_idx], cond_r, grp_r, tri_arr[all_idx], i2, i3)
    r_dd = wp.score_and_fisher_factorial_dd(t00, t01, t10, t11)
    p_dd = wp.project_subspace_test(r_dd["U"], r_dd["I"], b_23[:, None])
    dg = float(p_dd["gamma"])
    se_model_dg = float(p_dd["se"])
    if not (math.isfinite(dg) and math.isfinite(se_model_dg)):
        return {
            "too_few_clusters": True,
            "unidentifiable_strata": True,
            "counts_leadA_leadB_lagA_lagB": [len(idx00), len(idx01), len(idx10), len(idx11)],
        }

    dn_r = donor_arr[all_idx]
    uniq_dr, inv_dr = np.unique(dn_r, return_inverse=True)
    K_dr = len(uniq_dr)
    if K_dr < 2:
        return {"too_few_clusters": True, "K_donors_in_dd": int(K_dr)}
    arm_r = cond_r.astype(np.int64) * 2 + grp_r.astype(np.int64)
    cell_r = arr20[all_idx, i2].astype(np.int64) * 4 + arr20[all_idx, i3].astype(np.int64)
    flat_r = ((inv_dr * 16 + tri_arr[all_idx].astype(np.int64)) * 4 + arm_r) * 16 + cell_r
    tens_r = np.bincount(flat_r, minlength=K_dr * 1024).reshape(K_dr, 16, 4, 16)
    tot_r = tens_r.sum(axis=0)

    jack_vals: List[float] = []
    for k_d in range(K_dr):
        loo = tot_r - tens_r[k_d]
        rl = wp.score_and_fisher_factorial_dd(
            [loo[s, 0].reshape(4, 4) for s in range(16)],
            [loo[s, 1].reshape(4, 4) for s in range(16)],
            [loo[s, 2].reshape(4, 4) for s in range(16)],
            [loo[s, 3].reshape(4, 4) for s in range(16)],
        )
        pk = wp.project_subspace_test(rl["U"], rl["I"], b_23[:, None])
        if math.isfinite(pk["se"]) and math.isfinite(pk["gamma"]):
            jack_vals.append(float(pk["gamma"]))
    K_jack = len(jack_vals)
    if K_jack < 2:
        return {
            "too_few_clusters": True,
            "unidentifiable_strata": True,
            "K_donors_in_dd": int(K_dr),
            "K_valid_jackknife": int(K_jack),
        }
    jack_g = np.array(jack_vals, dtype=np.float64)
    se_jack_dg = math.sqrt(((K_jack - 1.0) / K_jack) * float(np.sum((jack_g - float(np.mean(jack_g))) ** 2)))
    se_cons_dg = max(se_model_dg, se_jack_dg)

    # Normal-ref TOST matches v03/v04/p3b; also compute t_{K-1} and check CI vs +-margin + zero
    tost = wi.tost_equivalence(dg, se_cons_dg, margin=margin, df=None)
    tost_t = wi.tost_equivalence(dg, se_cons_dg, margin=margin, df=K_dr - 1)
    ci = tost["ci95"]
    bounded = bool(tost["p_tost"] < 0.05 and ci[0] > -margin and ci[1] < margin)
    excl_zero = bool(ci[0] > 0.0 or ci[1] < 0.0)
    return {
        "too_few_clusters": False,
        "K_donors_in_dd": int(K_dr),
        "n_lagging_pair": len(idx10) + len(idx11),
        "n_leading_pair": len(idx00) + len(idx01),
        "lag_to_lead_pair_ratio": round(float((len(idx10) + len(idx11)) / max(len(idx00) + len(idx01), 1)), 3),
        "counts_leadA_leadB_lagA_lagB": [len(idx00), len(idx01), len(idx10), len(idx11)],
        "gamma_lag_minus_lead": round(dg, 4),
        "se_model": round(se_model_dg, 4),
        "se_donor_jackknife_cr1": round(se_jack_dg, 4),
        "se_conservative": round(se_cons_dg, 4),
        "ci95_normal": [round(ci[0], 4), round(ci[1], 4)],
        "tost_margin": margin,
        "p_tost_normal": float(f"{tost['p_tost']:.3e}"),
        "p_tost_t_km1": float(f"{tost_t['p_tost']:.3e}"),
        "p_2s_zero_normal": float(f"{tost['secondary_2s_p_zero']:.3e}"),
        "bounded_within_pm_0.30": bounded,
        "ci_excludes_zero": excl_zero,
    }


def compute_query_bigwig_rfd_mask(chr_l: Sequence[str], pos_arr: np.ndarray, ref_is_C: np.ndarray, bw_path: Path) -> np.ndarray:
    """Query one OK-Seq RFD bigWig and orient by reference strand (LAG_SIGN_APRIORI = +1)."""
    bw = pyBigWig.open(str(bw_path))
    bw_chroms = bw.chroms()
    rfd_vals = np.full(len(pos_arr), np.nan, dtype=np.float64)
    by_ch: Dict[str, List[int]] = defaultdict(list)
    for idx_i, ch in enumerate(chr_l):
        by_ch[ch].append(idx_i)
    for ch, idxs in by_ch.items():
        if ch not in bw_chroms:
            continue
        clen = bw_chroms[ch]
        ivs = bw.intervals(ch)
        if not ivs:
            continue
        starts = np.fromiter((iv[0] for iv in ivs), dtype=np.int64, count=len(ivs))
        ends = np.fromiter((iv[1] for iv in ivs), dtype=np.int64, count=len(ivs))
        scores = np.fromiter((iv[2] for iv in ivs), dtype=np.float64, count=len(ivs))
        scores = np.where(np.abs(scores) <= 1.0 + 1e-6, scores, np.nan)
        idx_a = np.array(idxs, dtype=np.int64)
        p_a = pos_arr[idx_a]
        k_pos = np.searchsorted(starts, p_a, side="right") - 1
        valid = (k_pos >= 0) & (p_a < clen)
        kv, pv = k_pos[valid], p_a[valid]
        in_iv = pv < ends[kv]
        rfd_vals[idx_a[valid][in_iv]] = scores[kv[in_iv]]
    bw.close()
    return v03.LAG_SIGN_APRIORI * np.where(ref_is_C, rfd_vals, -rfd_vals)


def _mh_single_contrast(
    tens: np.ndarray,  # (K_d, 16_tri, 2_grp[0=A, 1=B], M_categories)
    cat_idx: int,
) -> dict:
    """Donor x trinucleotide-stratified Mantel-Haenszel OR (category cat_idx vs all others) for B over A.

    Uses Robins-Breslow-Greenland variance AND delete-1 donor jackknife SE of log(OR_MH).
    """
    a_s = tens[:, :, 1, cat_idx].astype(np.float64)  # target cat, B (e.g. C>G)
    b_s = tens[:, :, 0, cat_idx].astype(np.float64)  # target cat, A (e.g. C>A or C>T)
    tot_B = tens[:, :, 1, :].sum(axis=2).astype(np.float64)
    tot_A = tens[:, :, 0, :].sum(axis=2).astype(np.float64)
    c_s = tot_B - a_s
    d_s = tot_A - b_s
    T_s = tot_B + tot_A

    n_b_raw = int(a_s.sum())
    n_a_raw = int(b_s.sum())

    # Flatten (K_d, 16) strata with T_s > 0
    valid = (T_s > 0) & ((a_s + b_s) > 0) & ((c_s + d_s) > 0) & ((a_s + c_s) > 0) & ((b_s + d_s) > 0)
    if not np.any(valid):
        return {"n_a": n_a_raw, "n_b": n_b_raw, "or_mh": None}

    a_v, b_v, c_v, d_v, T_v = a_s[valid], b_s[valid], c_s[valid], d_s[valid], T_s[valid]
    R_v = (a_v * d_v) / T_v
    S_v = (b_v * c_v) / T_v
    R_tot = float(R_v.sum())
    S_tot = float(S_v.sum())
    if R_tot <= 0.0 or S_tot <= 0.0:
        return {"n_a": n_a_raw, "n_b": n_b_raw, "or_mh": None}

    or_mh = R_tot / S_tot
    log_or = math.log(or_mh)

    # Robins-Breslow-Greenland variance of log(OR_MH)
    P_v = (a_v + d_v) / T_v
    Q_v = (b_v + c_v) / T_v
    var_rbg = (
        float(np.sum(P_v * R_v)) / (2.0 * R_tot * R_tot)
        + float(np.sum(P_v * S_v + Q_v * R_v)) / (2.0 * R_tot * S_tot)
        + float(np.sum(Q_v * S_v)) / (2.0 * S_tot * S_tot)
    )
    se_rbg = math.sqrt(max(var_rbg, 1e-18))

    # Delete-1 donor jackknife SE of log(OR_MH) across donors contributing >= 1 valid stratum
    R_by_d = np.where(valid, (a_s * d_s) / np.maximum(T_s, 1.0), 0.0).sum(axis=1)
    S_by_d = np.where(valid, (b_s * c_s) / np.maximum(T_s, 1.0), 0.0).sum(axis=1)
    contrib = (R_by_d > 0) | (S_by_d > 0)
    R_d = R_by_d[contrib]
    S_d = S_by_d[contrib]
    K_eff_d = len(R_d)
    se_jack = 0.0
    jack_valid = False
    if K_eff_d >= 3:
        r_loo = R_tot - R_d
        s_loo = S_tot - S_d
        ok_loo = (r_loo > 0) & (s_loo > 0)
        if np.all(ok_loo):
            log_loo = np.log(r_loo[ok_loo] / s_loo[ok_loo])
            se_jack = math.sqrt(((K_eff_d - 1.0) / K_eff_d) * float(np.sum((log_loo - float(np.mean(log_loo))) ** 2)))
            jack_valid = True

    se_cons = max(se_rbg, se_jack)
    z_stat = log_or / max(se_cons, 1e-18)
    p_2s = float(2.0 * norm.sf(abs(z_stat)))
    ci_lo = math.exp(log_or - 1.96 * se_cons)
    ci_hi = math.exp(log_or + 1.96 * se_cons)
    return {
        "n_a": n_a_raw,
        "n_b": n_b_raw,
        "ratio_b_over_a": round(float(n_b_raw / n_a_raw), 4) if n_a_raw > 0 else None,
        "frac_b": round(float(n_b_raw / max(n_a_raw + n_b_raw, 1)), 4),
        "log_or_mh": round(log_or, 4),
        "se_rbg": round(se_rbg, 4),
        "se_donor_jackknife": round(se_jack, 4) if jack_valid else None,
        "jackknife_valid": jack_valid,
        "se_conservative": round(se_cons, 4),
        "or_mh": round(or_mh, 4),
        "ci95_or_mh": [round(ci_lo, 4), round(ci_hi, 4)],
        "z_mh": round(z_stat, 2),
        "p_2s_mh": float(f"{p_2s:.3e}"),
    }


def compute_plain_effect_sizes(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_ca: np.ndarray,
    m_cg: np.ndarray,
    m_ct: np.ndarray,
    b_23_cell: np.ndarray,
) -> dict:
    """Compute 16 (+2,+3) dinucleotide and single-position +2/+3 raw ratios and MH ORs."""
    i2, i3 = v03.OFF_IDX_20[2], v03.OFF_IDX_20[3]

    def _build_tensor(m0: np.ndarray, m1: np.ndarray, cat_arr: np.ndarray, n_cats: int) -> np.ndarray:
        m = m0 | m1
        y = m1[m].astype(np.int64)
        _, inv_d = np.unique(donor_arr[m], return_inverse=True)
        K_d = int(inv_d.max()) + 1 if len(inv_d) > 0 else 0
        tr = tri_arr[m].astype(np.int64)
        cat = cat_arr[m].astype(np.int64)
        flat = ((inv_d * 16 + tr) * 2 + y) * n_cats + cat
        return np.bincount(flat, minlength=K_d * 16 * 2 * n_cats).reshape(K_d, 16, 2, n_cats)

    cell16 = arr20[:, i2].astype(np.int64) * 4 + arr20[:, i3].astype(np.int64)
    b2_arr = arr20[:, i2].astype(np.int64)
    b3_arr = arr20[:, i3].astype(np.int64)

    t16_ca_cg = _build_tensor(m_ca, m_cg, cell16, 16)
    t16_ct_cg = _build_tensor(m_ct, m_cg, cell16, 16)
    tb2_ca_cg = _build_tensor(m_ca, m_cg, b2_arr, 4)
    tb2_ct_cg = _build_tensor(m_ct, m_cg, b2_arr, 4)
    tb3_ca_cg = _build_tensor(m_ca, m_cg, b3_arr, 4)
    tb3_ct_cg = _build_tensor(m_ct, m_cg, b3_arr, 4)

    dinucs = []
    for c_idx, din in enumerate(DINUCS):
        ca_cg = _mh_single_contrast(t16_ca_cg, c_idx)
        ct_cg = _mh_single_contrast(t16_ct_cg, c_idx)
        n_ca_raw = ca_cg["n_a"]
        n_cg_raw = ca_cg["n_b"]
        n_ct_raw = ct_cg["n_a"]
        dinucs.append({
            "dinucleotide": din,
            "b2": din[0],
            "b3": din[1],
            "b_23_template_weight": round(float(b_23_cell[c_idx]), 4),
            "n_cg": n_cg_raw,
            "n_ca": n_ca_raw,
            "n_ct": n_ct_raw,
            "raw_cg_over_ca": ca_cg.get("ratio_b_over_a"),
            "raw_cg_over_ct": ct_cg.get("ratio_b_over_a"),
            "CG_vs_CA_mh": ca_cg,
            "CG_vs_CT_mh": ct_cg,
        })

    # Spread & correlation against frozen template weights
    valid_ca = [d for d in dinucs if d["CG_vs_CA_mh"].get("or_mh") is not None]
    valid_ct = [d for d in dinucs if d["CG_vs_CT_mh"].get("or_mh") is not None]
    r_ca_vals = [d["raw_cg_over_ca"] for d in dinucs if d["raw_cg_over_ca"] is not None]
    r_ct_vals = [d["raw_cg_over_ct"] for d in dinucs if d["raw_cg_over_ct"] is not None]

    sp_ca_r, sp_ca_p = spearmanr(
        [d["b_23_template_weight"] for d in valid_ca],
        [d["CG_vs_CA_mh"]["log_or_mh"] for d in valid_ca],
    )
    pe_ca_r, pe_ca_p = pearsonr(
        [d["b_23_template_weight"] for d in valid_ca],
        [d["CG_vs_CA_mh"]["log_or_mh"] for d in valid_ca],
    )
    sp_ct_r, sp_ct_p = spearmanr(
        [d["b_23_template_weight"] for d in valid_ct],
        [d["CG_vs_CT_mh"]["log_or_mh"] for d in valid_ct],
    )
    pe_ct_r, pe_ct_p = pearsonr(
        [d["b_23_template_weight"] for d in valid_ct],
        [d["CG_vs_CT_mh"]["log_or_mh"] for d in valid_ct],
    )

    pos2_list, pos3_list = [], []
    for bi, bch in enumerate(BASES):
        pos2_list.append({
            "base": bch,
            "CG_vs_CA_mh": _mh_single_contrast(tb2_ca_cg, bi),
            "CG_vs_CT_mh": _mh_single_contrast(tb2_ct_cg, bi),
        })
        pos3_list.append({
            "base": bch,
            "CG_vs_CA_mh": _mh_single_contrast(tb3_ca_cg, bi),
            "CG_vs_CT_mh": _mh_single_contrast(tb3_ct_cg, bi),
        })

    dinucs_sorted_ca = sorted(valid_ca, key=lambda d: d["CG_vs_CA_mh"]["or_mh"], reverse=True)
    return {
        "n_cg_total": int(np.sum(m_cg)),
        "n_ca_total": int(np.sum(m_ca)),
        "n_ct_total": int(np.sum(m_ct)),
        "dinucleotides_16": dinucs,
        "pos_plus2_marginal": pos2_list,
        "pos_plus3_marginal": pos3_list,
        "summary": {
            "top_CG_vs_CA_dinucs": [
                {"dinucleotide": d["dinucleotide"], "or_mh": d["CG_vs_CA_mh"]["or_mh"], "raw_cg_over_ca": d["raw_cg_over_ca"]}
                for d in dinucs_sorted_ca[:3]
            ],
            "bottom_CG_vs_CA_dinucs": [
                {"dinucleotide": d["dinucleotide"], "or_mh": d["CG_vs_CA_mh"]["or_mh"], "raw_cg_over_ca": d["raw_cg_over_ca"]}
                for d in dinucs_sorted_ca[-3:]
            ],
            "raw_cg_over_ca_min_max_fold": [
                round(min(r_ca_vals), 3), round(max(r_ca_vals), 3),
                round(max(r_ca_vals) / min(r_ca_vals), 2) if min(r_ca_vals) > 0 else None,
            ] if r_ca_vals else None,
            "raw_cg_over_ct_min_max_fold": [
                round(min(r_ct_vals), 3), round(max(r_ct_vals), 3),
                round(max(r_ct_vals) / min(r_ct_vals), 2) if min(r_ct_vals) > 0 else None,
            ] if r_ct_vals else None,
            "or_mh_CG_vs_CA_min_max_fold": [
                dinucs_sorted_ca[-1]["CG_vs_CA_mh"]["or_mh"],
                dinucs_sorted_ca[0]["CG_vs_CA_mh"]["or_mh"],
                round(dinucs_sorted_ca[0]["CG_vs_CA_mh"]["or_mh"] / dinucs_sorted_ca[-1]["CG_vs_CA_mh"]["or_mh"], 2)
                if dinucs_sorted_ca[-1]["CG_vs_CA_mh"]["or_mh"] > 0 else None,
            ] if valid_ca else None,
            "or_mh_CG_vs_CT_min_max_fold": [
                min(d["CG_vs_CT_mh"]["or_mh"] for d in valid_ct),
                max(d["CG_vs_CT_mh"]["or_mh"] for d in valid_ct),
                round(max(d["CG_vs_CT_mh"]["or_mh"] for d in valid_ct) / min(d["CG_vs_CT_mh"]["or_mh"] for d in valid_ct), 2)
                if min(d["CG_vs_CT_mh"]["or_mh"] for d in valid_ct) > 0 else None,
            ] if valid_ct else None,
            "corr_logOR_vs_frozen_template_CG_vs_CA": {
                "spearman_r": round(float(sp_ca_r), 4),
                "spearman_p": float(f"{sp_ca_p:.3e}"),
                "pearson_r": round(float(pe_ca_r), 4),
                "pearson_p": float(f"{pe_ca_p:.3e}"),
            },
            "corr_logOR_vs_frozen_template_CG_vs_CT": {
                "spearman_r": round(float(sp_ct_r), 4),
                "spearman_p": float(f"{sp_ct_p:.3e}"),
                "pearson_r": round(float(pe_ct_r), 4),
                "pearson_p": float(f"{pe_ct_p:.3e}"),
            },
        },
    }


# ---------------------------------------------------------------------------
# Cohort loaders matching v03, v04, and p3b bit-for-bit (+ post_val, cancer_type)
# ---------------------------------------------------------------------------

def load_pcawg_split(pcawg_split: str) -> dict:
    """Load PCAWG discovery or validation matching v03_val_dev_confirmatory.py."""
    t0 = time.time()
    split_df = pd.read_csv(v03.SPLIT_TSV, sep="\t")
    sub_df = split_df[split_df["split"] == pcawg_split]

    aliquot_to_spec: Dict[str, str] = {}
    spec_to_donor: Dict[str, str] = {}
    donor_cancer: Dict[str, str] = {}
    valid_specs = set()
    for row in sub_df.itertuples(index=False):
        sp = str(row.icgc_specimen_id)
        dn = str(row.icgc_donor_id)
        valid_specs.add(sp)
        spec_to_donor[sp] = dn
        for aid in str(row.aliquot_ids).split(","):
            aid = aid.strip()
            if aid:
                aliquot_to_spec[aid] = sp
    for dn, ct in zip(sub_df["icgc_donor_id"].astype(str), sub_df["Cancer Types"].astype(str)):
        donor_cancer.setdefault(dn, ct)

    prob_df = pd.read_csv(v03.PROB_CSV)
    prob_df = prob_df[prob_df["Sample"].isin(valid_specs)].reset_index(drop=True)
    prob_lookup: Dict[Tuple[str, str, str], Tuple[int, float]] = {}
    for row in prob_df.itertuples(index=False):
        p2, p13 = float(row.SBS2), float(row.SBS13)
        if p2 >= 0.70:
            prob_lookup[(row.Sample, row._2, row._3)] = (0, p2)
        elif p13 >= 0.70:
            prob_lookup[(row.Sample, row._2, row._3)] = (1, p13)

    proc = subprocess.Popen(["gzip", "-dc", str(v03.MAF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    hdr = proc.stdout.readline().rstrip("\n").split("\t")
    col = {n: i for i, n in enumerate(hdr)}
    i_chr, i_pos, i_vtype = col["Chromosome"], col["Start_position"], col["Variant_Type"]
    i_ref, i_alt, i_tsb, i_ctx = col["Reference_Allele"], col["Tumor_Seq_Allele2"], col["Tumor_Sample_Barcode"], col["ref_context"]
    i_oxog, i_remap, i_near, i_rmsk = col["i_OXOGFAIL"], col["i_REMAPFAIL"], col["i_snv_near_indel"], col["i_repeat_masker"]

    seqs_l, chr_l, pos_l, refc_l, sig_l, post_l, mut_l, don_l, dn_raw_l = [], [], [], [], [], [], [], [], []
    donor_map: Dict[str, int] = {}
    seen = set()
    for line in proc.stdout:
        ps = line.split("\t")
        spec = aliquot_to_spec.get(ps[i_tsb])
        if spec is None or ps[i_vtype] != "SNP":
            continue
        if ps[i_oxog] == "True" or ps[i_remap] == "True" or ps[i_near] == "True":
            continue
        if ps[i_rmsk] not in ("", "NA", "False", "None"):
            continue
        ref, alt = ps[i_ref], ps[i_alt]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        ctx = ps[i_ctx]
        if len(ctx) != 21:
            continue
        ctx_up = ctx.upper()
        if "N" in ctx_up:
            continue
        if ref == "C":
            mtype = f"C>{alt}"
            seq21 = ctx_up
            is_c_plus = True
        elif ref == "G":
            mtype = f"C>{alt.translate(v03.COMP_STR)}"
            seq21 = ctx_up[::-1].translate(v03.COMP_STR)
            is_c_plus = False
        else:
            continue
        found = prob_lookup.get((spec, mtype, seq21[9:12]))
        if found is None:
            continue
        sig_id, pval = found
        mc = v03.MUT_CODE[mtype]
        if (sig_id == 0 and mc != 0) or (sig_id == 1 and mc not in (1, 2)):
            continue
        ch_raw = ps[i_chr]
        ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
        pos0 = int(ps[i_pos]) - 1
        skey = (ch, pos0, alt)
        if skey in seen:
            continue
        seen.add(skey)
        dn = spec_to_donor[spec]
        seqs_l.append((seq21[:10] + seq21[11:]).encode("ascii"))
        chr_l.append(ch)
        pos_l.append(pos0)
        refc_l.append(is_c_plus)
        sig_l.append(sig_id)
        post_l.append(pval)
        mut_l.append(mc)
        don_l.append(donor_map.setdefault(dn, len(donor_map)))
        dn_raw_l.append(donor_cancer.get(dn, "Unknown"))
    proc.wait()

    N = len(seqs_l)
    arr20 = v03.LUT_UPPER[np.frombuffer(b"".join(seqs_l), dtype=np.uint8).reshape(N, 20)]
    pos_arr = np.array(pos_l, dtype=np.int64)
    ref_is_C = np.array(refc_l, dtype=bool)
    sig_arr = np.array(sig_l, dtype=np.int8)
    post_arr = np.array(post_l, dtype=np.float64)
    mut_arr = np.array(mut_l, dtype=np.int8)
    donor_arr = np.array(don_l, dtype=np.int32)
    tri_arr = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)
    raw_ct_arr = np.array(dn_raw_l, dtype=object)
    organ_arr = np.array([map_organ_group(x) for x in dn_raw_l], dtype=object)

    rfd_lag = compute_query_bigwig_rfd_mask(chr_l, pos_arr, ref_is_C, v03.HELA_BW)
    print(f"[PCAWG {pcawg_split}] Loaded {N:,} SNVs across {len(donor_map)} donors ({time.time()-t0:.1f}s)", flush=True)
    return {
        "cohort": f"PCAWG_{'dev' if pcawg_split == 'discovery' else 'val_dev'}",
        "n_donors_total": len(donor_map),
        "arr20": arr20,
        "tri_arr": tri_arr,
        "donor_arr": donor_arr,
        "post_arr": post_arr,
        "m_ct": (sig_arr == 0) & (mut_arr == 0),
        "m_cg": (sig_arr == 1) & (mut_arr == 1),
        "m_ca": (sig_arr == 1) & (mut_arr == 2),
        "raw_type_arr": raw_ct_arr,
        "organ_arr": organ_arr,
        "rfd_const_or_hela": {"HeLa_S3": (rfd_lag >= 0.25, rfd_lag <= -0.25)},
    }


def load_nonpcawg_split(chroms19: Dict[str, np.ndarray], v21_19: Dict[str, np.ndarray]) -> dict:
    """Load nonPCAWG WGS matching v04_vault_final_confirmatory.py."""
    t0 = time.time()
    excl_exact, excl_pref = v04._load_pcawg_exclusions()
    exp_df = pd.read_csv(v04.NONPCAWG_WGS_EXP)
    ref_df = pd.read_csv(v04.NONPCAWG_REF_SIG)
    sig_cols = [c for c in exp_df.columns if c.startswith("SBS") and c in ref_df.columns]
    W_mat = ref_df[sig_cols].to_numpy(dtype=np.float64)
    ch_keys = list(zip(ref_df["Type"].astype(str), ref_df["SubType"].astype(str)))
    idx_s2 = sig_cols.index("SBS2")
    idx_s13 = sig_cols.index("SBS13")
    art_idxs = [i for i, c in enumerate(sig_cols) if c in v04.ARTIFACT_SIGS]

    bayes_lookup: Dict[Tuple[str, str, str], Tuple[int, float]] = {}
    clean_samples = set()
    sample_cancer: Dict[str, str] = {}
    exp_mat = exp_df[sig_cols].to_numpy(dtype=np.float64)
    samps = exp_df["Sample Names"].astype(str).to_numpy()
    ctypes = exp_df["Cancer Types"].astype(str).to_numpy()
    accs = exp_df["Accuracy"].to_numpy(dtype=np.float64)
    for i in range(len(exp_df)):
        s = samps[i]
        if v04._is_pcawg_overlap(s, excl_exact, excl_pref) or accs[i] < 0.70:
            continue
        e = exp_mat[i]
        tot = float(e.sum())
        if tot <= 0:
            continue
        if art_idxs and (float(e[art_idxs].sum()) / tot) > 0.05:
            continue
        num = W_mat * e[None, :]
        den = num.sum(axis=1)
        ok = den > 0
        if not np.any(ok):
            continue
        post = np.zeros_like(num)
        post[ok] = num[ok] / den[ok, None]
        has_apob = False
        for ci, (mt, tri) in enumerate(ch_keys):
            p2 = float(post[ci, idx_s2])
            p13 = float(post[ci, idx_s13])
            if p2 >= 0.70:
                bayes_lookup[(s, mt, tri)] = (0, p2)
                has_apob = True
            elif p13 >= 0.70:
                bayes_lookup[(s, mt, tri)] = (1, p13)
                has_apob = True
        if has_apob:
            clean_samples.add(s)
            sample_cancer[s] = ctypes[i]

    offs_rel = np.array(v03.OFFSETS_20, dtype=np.int64)
    proc = subprocess.Popen(["gzip", "-dc", str(v04.NONPCAWG_WGS_SIMPLE)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    recs = []
    seen = set()
    for line in proc.stdout:
        ps = line.split("\t")
        if len(ps) < 10 or ps[3] not in v04.ALLOWED_HG19_BUILDS or ps[4] not in ("SNP", "SNV"):
            continue
        samp = ps[1]
        if samp not in clean_samples:
            continue
        ref, alt = ps[8], ps[9]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        rc_code = v04.BASE_TO_CODE.get(ref)
        if rc_code is None or alt not in v04.BASE_TO_CODE:
            continue
        ch = ps[5] if ps[5].startswith("chr") else f"chr{ps[5]}"
        arr = chroms19.get(ch)
        if arr is None:
            continue
        pos0 = int(ps[6]) - 1
        if pos0 < 10 or pos0 >= len(arr) - 10 or not v21_19[ch][pos0] or int(arr[pos0]) != rc_code:
            continue
        b_l, b_r = int(arr[pos0 - 1]), int(arr[pos0 + 1])
        if ref == "C":
            mtype = f"C>{alt}"
            tri = v04.BASE_CHAR[b_l] + "C" + v04.BASE_CHAR[b_r]
            is_c_plus = True
            w20 = arr[pos0 + offs_rel]
        elif ref == "G":
            mtype = f"C>{v04.COMP_CHAR[alt]}"
            tri = v04.BASE_CHAR[3 - b_r] + "C" + v04.BASE_CHAR[3 - b_l]
            is_c_plus = False
            w20 = v03.COMP_LUT[arr[pos0 + offs_rel][::-1]]
        else:
            continue
        found = bayes_lookup.get((samp, mtype, tri))
        if found is None:
            continue
        sig_id, pval = found
        mc = v03.MUT_CODE[mtype]
        if (sig_id == 0 and mc != 0) or (sig_id == 1 and mc not in (1, 2)):
            continue
        skey = (ch, pos0, alt)
        if skey in seen:
            continue
        seen.add(skey)
        recs.append((samp, ch, pos0, is_c_plus, sig_id, pval, mc, w20))
    proc.wait()

    by_dc: Dict[Tuple[str, str], List[int]] = defaultdict(list)
    for i, r in enumerate(recs):
        by_dc[(r[0], r[1])].append(i)
    keep = np.ones(len(recs), dtype=bool)
    for idxs in by_dc.values():
        if len(idxs) < 2:
            continue
        idxs.sort(key=lambda i: recs[i][2])
        for j in range(len(idxs) - 1):
            if recs[idxs[j + 1]][2] - recs[idxs[j]][2] < 10:
                keep[idxs[j]] = False
                keep[idxs[j + 1]] = False
    recs = [r for r, k in zip(recs, keep) if k]

    N = len(recs)
    donor_map: Dict[str, int] = {}
    arr20 = np.vstack([r[7] for r in recs]) if N > 0 else np.zeros((0, 20), dtype=np.uint8)
    chr_l = [r[1] for r in recs]
    pos_arr = np.array([r[2] for r in recs], dtype=np.int64)
    ref_is_C = np.array([r[3] for r in recs], dtype=bool)
    sig_arr = np.array([r[4] for r in recs], dtype=np.int8)
    post_arr = np.array([r[5] for r in recs], dtype=np.float64)
    mut_arr = np.array([r[6] for r in recs], dtype=np.int8)
    donor_arr = np.array([donor_map.setdefault(r[0], len(donor_map)) for r in recs], dtype=np.int32)
    tri_arr = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)
    raw_ct_l = [sample_cancer.get(r[0], "Unknown") for r in recs]
    raw_ct_arr = np.array(raw_ct_l, dtype=object)
    organ_arr = np.array([map_organ_group(x) for x in raw_ct_l], dtype=object)

    rfd_lag = compute_query_bigwig_rfd_mask(chr_l, pos_arr, ref_is_C, v03.HELA_BW)
    print(f"[nonPCAWG_WGS] Loaded {N:,} SNVs across {len(donor_map)} samples ({time.time()-t0:.1f}s)", flush=True)
    return {
        "cohort": "nonPCAWG_WGS",
        "n_donors_total": len(donor_map),
        "arr20": arr20,
        "tri_arr": tri_arr,
        "donor_arr": donor_arr,
        "post_arr": post_arr,
        "m_ct": (sig_arr == 0) & (mut_arr == 0),
        "m_cg": (sig_arr == 1) & (mut_arr == 1),
        "m_ca": (sig_arr == 1) & (mut_arr == 2),
        "raw_type_arr": raw_ct_arr,
        "organ_arr": organ_arr,
        "rfd_const_or_hela": {"HeLa_S3": (rfd_lag >= 0.25, rfd_lag <= -0.25)},
    }


def load_pog570_split() -> dict:
    """Load POG570 APOBEC arrays matching p3b_pog570_somatic_confirmatory.py + posteriors + RFD."""
    t0 = time.time()
    demo = p3b.load_demographics_xlsx(p3b.POG_DEMO_XLSX)
    pog = post1.load_pog570_apobec_arrays()

    # Recompute exact NNLS posteriors to extract P_val per SNV (reusing exact p3b 96-channel pass)
    # Wait: compute donor posteriors cleanly via fast donor x ch96 counts on full POG_MUTS_GZ or
    # directly reuse p3b.load_cosmic_v3 + reconstruct NNLS on retained donors in one fast pass.
    # Let's do a fast single pass matching p3b to extract exact post_val for each retained SNV!
    sig_names, ch_to_idx, W_mat = p3b.load_cosmic_v3(p3b.COSMIC_V3_TXT)
    idx_s2 = sig_names.index("SBS2")
    idx_s13 = sig_names.index("SBS13")

    ch96_lut = np.zeros((4, 4, 4, 4), dtype=np.uint8)
    mc_lut = np.full((4, 4, 4, 4), -1, dtype=np.int8)
    for r_i, rb in enumerate(p3b.BASE_CHARS):
        for a_i, ab in enumerate(p3b.BASE_CHARS):
            if r_i == a_i:
                continue
            for bl in range(4):
                for br in range(4):
                    if rb in ("C", "T"):
                        pyr_m = f"{rb}>{ab}"
                        key96 = f"{p3b.BASE_CHARS[bl]}[{pyr_m}]{p3b.BASE_CHARS[br]}"
                    else:
                        pyr_m = f"{p3b.COMP_BASE[rb]}>{p3b.COMP_BASE[ab]}"
                        key96 = f"{p3b.BASE_CHARS[3 - br]}[{pyr_m}]{p3b.BASE_CHARS[3 - bl]}"
                    ch96_lut[r_i, a_i, bl, br] = ch_to_idx[key96]
                    mc_lut[r_i, a_i, bl, br] = p3b.MUT_CODE.get(pyr_m, -1)

    # Recompute per-donor NNLS posterior lookup directly from POG570 clean donors:
    pos_buf: Dict[str, p3b.array] = {ch: p3b.array("i") for ch in p3b.VALID_CHROMS}
    pid_buf: Dict[str, p3b.array] = {ch: p3b.array("i") for ch in p3b.VALID_CHROMS}
    ref_buf: Dict[str, p3b.array] = {ch: p3b.array("B") for ch in p3b.VALID_CHROMS}
    alt_buf: Dict[str, p3b.array] = {ch: p3b.array("B") for ch in p3b.VALID_CHROMS}
    pid_to_idx: Dict[str, int] = {}
    idx_to_pid: List[str] = []
    base_map = {"A": 0, "C": 1, "G": 2, "T": 3}

    p_gz = subprocess.Popen(["gzip", "-dc", str(p3b.POG_MUTS_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert p_gz.stdout is not None
    hdr_map = {col: idx for idx, col in enumerate(p_gz.stdout.readline().rstrip("\r\n").split("\t"))}
    i_pid, i_ch, i_pos, i_ref, i_alt = (
        hdr_map["patient_id"], hdr_map["chrom"], hdr_map["pos"], hdr_map["ref"], hdr_map["alt"]
    )
    min_cols = max(i_pid, i_ch, i_pos, i_ref, i_alt) + 1
    for line in p_gz.stdout:
        ps = line.rstrip("\r\n").split("\t")
        if len(ps) < min_cols:
            continue
        ref, alt = ps[i_ref], ps[i_alt]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        ri, ai = base_map.get(ref), base_map.get(alt)
        if ri is None or ai is None:
            continue
        ch = ps[i_ch] if ps[i_ch].startswith("chr") else f"chr{ps[i_ch]}"
        if ch not in p3b.VALID_CHROMS:
            continue
        pid = ps[i_pid].strip()
        pidx = pid_to_idx.get(pid)
        if pidx is None:
            pidx = len(idx_to_pid)
            pid_to_idx[pid] = pidx
            idx_to_pid.append(pid)
        pos_buf[ch].append(int(ps[i_pos]) - 1)
        pid_buf[ch].append(pidx)
        ref_buf[ch].append(ri)
        alt_buf[ch].append(ai)
    p_gz.wait()

    n_donors = len(idx_to_pid)
    c96_mat = np.zeros((n_donors, 96), dtype=np.float64)
    tot_cnt = np.zeros(n_donors, dtype=np.int64)
    for ch, arr, valid21 in p3b.iter_hg19_chroms_and_v21():
        if len(pos_buf[ch]) == 0:
            continue
        pos_a = np.frombuffer(pos_buf[ch], dtype=np.int32).copy()
        pid_a = np.frombuffer(pid_buf[ch], dtype=np.int32).copy()
        ref_a = np.frombuffer(ref_buf[ch], dtype=np.uint8).copy()
        alt_a = np.frombuffer(alt_buf[ch], dtype=np.uint8).copy()
        pos_buf[ch] = p3b.array("i"); pid_buf[ch] = p3b.array("i")
        ref_buf[ch] = p3b.array("B"); alt_buf[ch] = p3b.array("B")
        L = len(arr)
        in_bnd = (pos_a >= 10) & (pos_a < L - 10)
        pos_a, pid_a, ref_a, alt_a = pos_a[in_bnd], pid_a[in_bnd], ref_a[in_bnd], alt_a[in_bnd]
        if len(pos_a) == 0:
            continue
        b0 = arr[pos_a]
        ok_m = (b0 < 4) & valid21[pos_a] & (b0 == ref_a)
        pos_a, pid_a, ref_a, alt_a = pos_a[ok_m], pid_a[ok_m], ref_a[ok_m], alt_a[ok_m]
        if len(pos_a) == 0:
            continue
        order = np.lexsort((alt_a, pos_a, pid_a))
        pos_a, pid_a, ref_a, alt_a = pos_a[order], pid_a[order], ref_a[order], alt_a[order]
        if len(pos_a) >= 2:
            dup = np.zeros(len(pos_a), dtype=bool)
            dup[1:] = (pid_a[1:] == pid_a[:-1]) & (pos_a[1:] == pos_a[:-1]) & (alt_a[1:] == alt_a[:-1])
            keep_u = ~dup
            pos_a, pid_a, ref_a, alt_a = pos_a[keep_u], pid_a[keep_u], ref_a[keep_u], alt_a[keep_u]
        if len(pos_a) >= 2:
            close = (pid_a[1:] == pid_a[:-1]) & ((pos_a[1:] - pos_a[:-1]) < 10)
            bad = np.zeros(len(pos_a), dtype=bool)
            bad[:-1] |= close
            bad[1:] |= close
            pos_a, pid_a, ref_a, alt_a = pos_a[~bad], pid_a[~bad], ref_a[~bad], alt_a[~bad]
        if len(pos_a) == 0:
            continue
        ch96 = ch96_lut[ref_a, alt_a, arr[pos_a - 1], arr[pos_a + 1]]
        np.add.at(c96_mat, (pid_a, ch96), 1.0)
        np.add.at(tot_cnt, pid_a, 1)

    donor_c96 = {idx_to_pid[i]: c96_mat[i] for i in range(n_donors) if tot_cnt[i] > 0}
    from scipy.optimize import nnls
    art_idxs = [i for i, s in enumerate(sig_names) if s in p3b.TRUE_ARTIFACT_SIGS]
    donor_post_s2: Dict[str, np.ndarray] = {}
    donor_post_s13: Dict[str, np.ndarray] = {}
    for d_id, c in donor_c96.items():
        if float(c.sum()) < 50:
            continue
        e, _ = nnls(W_mat, c)
        recon = W_mat @ e
        denom_norm = float(np.linalg.norm(recon) * np.linalg.norm(c))
        cos_acc = float((recon @ c) / denom_norm) if denom_norm > 0 else 0.0
        e_sum = float(e.sum())
        art_frac = float(e[art_idxs].sum()) / e_sum if (e_sum > 0 and art_idxs) else 1.0
        if cos_acc < 0.70 or art_frac > 0.05:
            continue
        num = W_mat * e[None, :]
        den = num.sum(axis=1)
        p_s2 = np.zeros(96, dtype=np.float64)
        p_s13 = np.zeros(96, dtype=np.float64)
        ok = den > 0
        p_s2[ok] = num[ok, idx_s2] / den[ok]
        p_s13[ok] = num[ok, idx_s13] / den[ok]
        donor_post_s2[d_id] = p_s2
        donor_post_s13[d_id] = p_s13

    # Map each SNV in `pog` arrays using arr20[:,9] (b_l), arr20[:,10] (b_r), mut_code, donor
    arr20 = pog["arr20"]
    tri_arr = pog["tri_arr"]
    donor_arr = pog["donor_arr"]
    m_ct, m_cg, m_ca = pog["m_ct"], pog["m_cg"], pog["m_ca"]
    N_ap = len(arr20)

    # Pyrimidine ch96 index for C>T (0), C>G (1), C>A (2)
    tri_s_to_ch96 = np.zeros((3, 16), dtype=np.int32)
    pyr_muts = ["C>T", "C>G", "C>A"]
    for mi, pm in enumerate(pyr_muts):
        for s_i in range(16):
            bl, br = s_i // 4, s_i % 4
            tri_s_to_ch96[mi, s_i] = ch_to_idx[f"{p3b.BASE_CHARS[bl]}[{pm}]{p3b.BASE_CHARS[br]}"]

    post_arr = np.zeros(N_ap, dtype=np.float64)
    for idx_i in range(N_ap):
        dn = str(donor_arr[idx_i])
        tri_i = int(tri_arr[idx_i])
        if m_ct[idx_i]:
            post_arr[idx_i] = float(donor_post_s2[dn][tri_s_to_ch96[0, tri_i]])
        elif m_cg[idx_i]:
            post_arr[idx_i] = float(donor_post_s13[dn][tri_s_to_ch96[1, tri_i]])
        else:
            post_arr[idx_i] = float(donor_post_s13[dn][tri_s_to_ch96[2, tri_i]])

    raw_ct_arr = np.array([demo.get(str(d), {}).get("analysis_cohort", "MISC") for d in donor_arr], dtype=object)
    organ_arr = np.array([map_organ_group(x) for x in raw_ct_arr], dtype=object)

    bw_paths = {
        "IMR90": p3b.IMR90_BW,
        "GM06990": p3b.GM_BW,
        "K562": p3b.K562_BW,
        "HeLa_S3": p3b.HELA_BW,
    }
    rfd_lags = {
        lname: compute_query_bigwig_rfd_mask(pog["chr_l"], pog["pos_arr"], pog["ref_is_C"], bwp)
        for lname, bwp in bw_paths.items()
    }
    lag_votes = np.zeros(N_ap, dtype=np.int32)
    lead_votes = np.zeros(N_ap, dtype=np.int32)
    for rlag in rfd_lags.values():
        lag_votes += (rlag >= 0.25).astype(np.int32)
        lead_votes += (rlag <= -0.25).astype(np.int32)
    rfd_masks = {"constitutive_3of4": (lag_votes >= 3, lead_votes >= 3)}
    for lname, rlag in rfd_lags.items():
        rfd_masks[lname] = (rlag >= 0.25, rlag <= -0.25)

    n_unique_donors = len(set(str(d) for d in donor_arr))
    print(f"[POG570_WGS] Prepared R3 arrays for {N_ap:,} SNVs across {n_unique_donors} donors ({time.time()-t0:.1f}s)", flush=True)
    return {
        "cohort": "POG570_WGS",
        "n_donors_total": n_unique_donors,
        "arr20": arr20,
        "tri_arr": tri_arr,
        "donor_arr": donor_arr,
        "post_arr": post_arr,
        "m_ct": m_ct,
        "m_cg": m_cg,
        "m_ca": m_ca,
        "raw_type_arr": raw_ct_arr,
        "organ_arr": organ_arr,
        "rfd_const_or_hela": rfd_masks,
    }


# ---------------------------------------------------------------------------
# Per-cohort evaluator + unified confounder dual-contrast summary
# ---------------------------------------------------------------------------

def evaluate_cohort_r3(
    c_data: dict,
    b_23: np.ndarray,
    b_23_cell: np.ndarray,
    *,
    is_discovery: bool = False,
) -> dict:
    """Evaluate Blocks 1-5 on a single somatic cohort."""
    arr20 = c_data["arr20"]
    tri_arr = c_data["tri_arr"]
    donor_arr = c_data["donor_arr"]
    post_arr = c_data["post_arr"]
    m_ct, m_cg, m_ca = c_data["m_ct"], c_data["m_cg"], c_data["m_ca"]
    name = c_data["cohort"]

    # Block 1: co-primary P >= 0.70 and high-purity P >= 0.95
    m_p95 = post_arr >= 0.95
    n_ct70, n_cg70, n_ca70 = int(np.sum(m_ct)), int(np.sum(m_cg)), int(np.sum(m_ca))
    n_ct95, n_cg95, n_ca95 = int(np.sum(m_ct & m_p95)), int(np.sum(m_cg & m_p95)), int(np.sum(m_ca & m_p95))

    b1 = {
        "n_donors_total": int(c_data["n_donors_total"]),
        "P_ge_070": {
            "n_ct": n_ct70,
            "n_cg": n_cg70,
            "n_ca": n_ca70,
            "cg_to_ca_ratio": round(n_cg70 / n_ca70, 3) if n_ca70 > 0 else None,
            "cg_to_ct_ratio": round(n_cg70 / n_ct70, 3) if n_ct70 > 0 else None,
            "SBS13_CG_vs_CA": safe_eval_h1_pair(arr20, tri_arr, donor_arr, m_ca, m_cg, b_23, seed=2026121151),
            "SBS13_CG_vs_SBS2_CT": safe_eval_h1_pair(arr20, tri_arr, donor_arr, m_ct, m_cg, b_23, seed=2026121152),
        },
        "P_ge_095": {
            "n_ct": n_ct95,
            "n_cg": n_cg95,
            "n_ca": n_ca95,
            "cg_to_ca_ratio": round(n_cg95 / n_ca95, 3) if n_ca95 > 0 else None,
            "cg_to_ct_ratio": round(n_cg95 / n_ct95, 3) if n_ct95 > 0 else None,
            "SBS13_CG_vs_CA": safe_eval_h1_pair(
                arr20[m_p95], tri_arr[m_p95], donor_arr[m_p95], m_ca[m_p95], m_cg[m_p95], b_23, seed=2026121153
            ),
            "SBS13_CG_vs_SBS2_CT": safe_eval_h1_pair(
                arr20[m_p95], tri_arr[m_p95], donor_arr[m_p95], m_ct[m_p95], m_cg[m_p95], b_23, seed=2026121154
            ),
        },
    }

    # Block 2: dual-contrast RFD TOST
    b2_rfd = {}
    for rfd_key, (m_lag, m_lead) in c_data["rfd_const_or_hela"].items():
        b2_rfd[rfd_key] = {
            "SBS13_CG_vs_SBS2_CT": eval_rfd_dd(arr20, tri_arr, donor_arr, m_ct, m_cg, m_lag, m_lead, b_23, margin=0.30),
            "SBS13_CG_vs_CA": eval_rfd_dd(arr20, tri_arr, donor_arr, m_ca, m_cg, m_lag, m_lead, b_23, margin=0.30),
        }

    # Block 3: TCN trinucleotide homogeneity
    tcn_cg_ca, tcn_cg_ct = {}, {}
    for t_name, t_idx in TCN_STRATA:
        mt = tri_arr == t_idx
        tcn_cg_ca[t_name] = safe_eval_h1_pair(
            arr20[mt], tri_arr[mt], donor_arr[mt], m_ca[mt], m_cg[mt], b_23, seed=2026121160 + t_idx
        )
        tcn_cg_ct[t_name] = safe_eval_h1_pair(
            arr20[mt], tri_arr[mt], donor_arr[mt], m_ct[mt], m_cg[mt], b_23, seed=2026121180 + t_idx
        )
    b3_tcn = {
        "SBS13_CG_vs_CA": {
            "strata": tcn_cg_ca,
            "cochrans_Q": cochrans_q(list(tcn_cg_ca.values()), min_k_inf=3),
        },
        "SBS13_CG_vs_SBS2_CT": {
            "strata": tcn_cg_ct,
            "cochrans_Q": cochrans_q(list(tcn_cg_ct.values()), min_k_inf=3),
        },
    }

    # Block 4: Tumour-type / organ-group stratification
    organ_arr = c_data["organ_arr"]
    raw_arr = c_data["raw_type_arr"]
    unique_organs = sorted(set(organ_arr.tolist()))
    org_cg_ca_prelim, org_cg_ct_prelim = {}, {}
    for org_i, org in enumerate(unique_organs):
        mo = organ_arr == org
        n_don_org = len(set(donor_arr[mo].tolist()))
        r_ca = safe_eval_h1_pair(arr20[mo], tri_arr[mo], donor_arr[mo], m_ca[mo], m_cg[mo], b_23, seed=2026121200 + 2 * org_i)
        r_ct = safe_eval_h1_pair(arr20[mo], tri_arr[mo], donor_arr[mo], m_ct[mo], m_cg[mo], b_23, seed=2026121201 + 2 * org_i)
        n_ca_o, n_cg_o, n_ct_o = int(np.sum(mo & m_ca)), int(np.sum(mo & m_cg)), int(np.sum(mo & m_ct))
        r_ca["n_donors_total"] = n_don_org
        r_ct["n_donors_total"] = n_don_org
        r_ca["cg_to_ca_ratio"] = round(n_cg_o / n_ca_o, 3) if n_ca_o > 0 else None
        r_ct["cg_to_ct_ratio"] = round(n_cg_o / n_ct_o, 3) if n_ct_o > 0 else None
        org_cg_ca_prelim[org] = r_ca
        org_cg_ct_prelim[org] = r_ct

    # Informative donor count by raw cancer type matching wi.cr1_cluster_1df eligibility
    k_inf_raw_ca: Dict[str, int] = defaultdict(int)
    k_inf_raw_ct: Dict[str, int] = defaultdict(int)
    for raw_t in sorted(set(raw_arr.tolist())):
        mt_r = raw_arr == raw_t
        rc_a = safe_eval_h1_pair(arr20[mt_r], tri_arr[mt_r], donor_arr[mt_r], m_ca[mt_r], m_cg[mt_r], b_23, seed=2026121301)
        rc_t = safe_eval_h1_pair(arr20[mt_r], tri_arr[mt_r], donor_arr[mt_r], m_ct[mt_r], m_cg[mt_r], b_23, seed=2026121302)
        if int(rc_a.get("K_inf", 0)) > 0:
            k_inf_raw_ca[str(raw_t)] = int(rc_a["K_inf"])
        if int(rc_t.get("K_inf", 0)) > 0:
            k_inf_raw_ct[str(raw_t)] = int(rc_t["K_inf"])

    b4_tumour = {
        "organ_groups_SBS13_CG_vs_CA": org_cg_ca_prelim,
        "organ_groups_SBS13_CG_vs_SBS2_CT": org_cg_ct_prelim,
        "cochrans_Q_CG_vs_CA_minK5": cochrans_q(list(org_cg_ca_prelim.values()), min_k_inf=5),
        "cochrans_Q_CG_vs_CA_minK3": cochrans_q(list(org_cg_ca_prelim.values()), min_k_inf=3),
        "cochrans_Q_CG_vs_CT_minK5": cochrans_q(list(org_cg_ct_prelim.values()), min_k_inf=5),
        "cochrans_Q_CG_vs_CT_minK3": cochrans_q(list(org_cg_ct_prelim.values()), min_k_inf=3),
        "K_inf_by_raw_type_CG_vs_CA": dict(sorted(k_inf_raw_ca.items(), key=lambda kv: (-kv[1], kv[0]))),
        "K_inf_by_raw_type_CG_vs_CT": dict(sorted(k_inf_raw_ct.items(), key=lambda kv: (-kv[1], kv[0]))),
    }

    # Block 5: Plain-English 16-dinucleotide effect sizes (report on non-discovery / independent cohorts; optional on dev)
    b5_plain = compute_plain_effect_sizes(arr20, tri_arr, donor_arr, m_ca, m_cg, m_ct, b_23_cell) if not is_discovery else None

    out = {
        "cohort": name,
        "block1_coprimary_and_purity95": b1,
        "block2_replication_strand_dual_contrast": b2_rfd,
        "block3_trinucleotide_strata": b3_tcn,
        "block4_tumour_type_stratification": b4_tumour,
    }
    if b5_plain is not None:
        out["block5_plain_effect_sizes_16dinuc"] = b5_plain
    return out


def verify_frozen_parity(results: Dict[str, dict]) -> None:
    """Assert bit-for-bit H1a and H3 parity against frozen confirmatory JSONs."""
    for c_key, path in FROZEN_FILES.items():
        if not path.exists():
            raise FileNotFoundError(f"Missing frozen confirmatory JSON: {path}")
        frozen = json.loads(path.read_text())
        if c_key in ("PCAWG_dev", "PCAWG_val_dev"):
            fam = frozen["family1_pcawg_somatic"]
            h3_f = fam["H3_RFD_TOST_equivalence"]
            rfd_key = "HeLa_S3"
        elif c_key == "nonPCAWG_WGS":
            fam = frozen["family1_nonpcawg_wgs"]
            h3_f = fam["H3_RFD_TOST_equivalence"]
            rfd_key = "HeLa_S3"
        else:
            fam = frozen["family_p3b_1_confirmatory"]
            h3_f = fam["H3_constitutive_RFD_TOST"]
            rfd_key = "constitutive_3of4"
        h1a_f = fam["H1a_causal_triangle_CG_vs_CA"]

        got_h1a = results[c_key]["block1_coprimary_and_purity95"]["P_ge_070"]["SBS13_CG_vs_CA"]
        assert abs(got_h1a["gamma_hat"] - h1a_f["gamma_hat"]) <= 1e-4, (
            f"Parity mismatch {c_key} H1a gamma_hat: {got_h1a['gamma_hat']} vs {h1a_f['gamma_hat']}"
        )
        assert got_h1a["K_inf"] == h1a_f["K_inf_donors"], (
            f"Parity mismatch {c_key} H1a K_inf: {got_h1a['K_inf']} vs {h1a_f['K_inf_donors']}"
        )
        got_h3 = results[c_key]["block2_replication_strand_dual_contrast"][rfd_key]["SBS13_CG_vs_SBS2_CT"]
        assert abs(got_h3["gamma_lag_minus_lead"] - h3_f["gamma_lag_minus_lead"]) <= 2e-4, (
            f"Parity mismatch {c_key} H3 dg: {got_h3['gamma_lag_minus_lead']} vs {h3_f['gamma_lag_minus_lead']}"
        )
        assert got_h3["K_donors_in_dd"] == h3_f["K_donors_in_dd"], (
            f"Parity mismatch {c_key} H3 K_donors_in_dd: {got_h3['K_donors_in_dd']} vs {h3_f['K_donors_in_dd']}"
        )
    print("[PARITY CHECK] All 4 cohort H1a & H3 estimates match frozen confirmatory JSONs within <= 2e-4!", flush=True)


def build_confounder_dual_matrix(cohort_res: Dict[str, dict]) -> dict:
    """Collate both C>G vs C>A and C>G vs C>T across every confounder from R3 + prior post-hoc JSONs."""
    ytca_j = json.loads((ROOT / "results" / "p3_posthoc_ytca_and_tcr.json").read_text())
    r2_j = json.loads((ROOT / "results" / "p3_posthoc_r2_diagnostics.json").read_text())

    def _pick_tost(d: dict) -> dict:
        if "delta_gamma_1_minus_0" in d:
            ci = d.get("ci95_normal")
            return {
                "delta_gamma": d["delta_gamma_1_minus_0"],
                "se_conservative": d.get("se_conservative"),
                "ci95": ci,
                "p_tost": d.get("p_tost_normal"),
                "K_clusters": d.get("K_clusters_in_dd"),
                "bounded_within_pm_0.30": bool(
                    d.get("p_tost_normal", 1.0) < 0.05 and ci and ci[0] > -0.30 and ci[1] < 0.30
                ),
            }
        ci = d.get("ci95_normal")
        return {
            "delta_gamma": d.get("gamma_lag_minus_lead"),
            "se_conservative": d.get("se_conservative"),
            "ci95": ci,
            "p_tost": d.get("p_tost_normal"),
            "K_clusters": d.get("K_donors_in_dd"),
            "bounded_within_pm_0.30": d.get("bounded_within_pm_0.30"),
        }

    npw_tcr = ytca_j["analysis_B_TCR_conditional_delta_gamma"]["nonPCAWG_WGS"]
    pog_tcr = ytca_j["analysis_B_TCR_conditional_delta_gamma"]["POG570_WGS"]
    pog_ytca = ytca_j["analysis_A_POG570_YTCA_RTCA"]
    npw_cl = r2_j["somatic_nonPCAWG"]["clustering_and_homopolymer"]
    pog_cl = r2_j["somatic_POG570"]["clustering_and_homopolymer"]

    return {
        "replication_strand_RFD": {
            "PCAWG_val_dev": {
                "CG_vs_CT": _pick_tost(cohort_res["PCAWG_val_dev"]["block2_replication_strand_dual_contrast"]["HeLa_S3"]["SBS13_CG_vs_SBS2_CT"]),
                "CG_vs_CA": _pick_tost(cohort_res["PCAWG_val_dev"]["block2_replication_strand_dual_contrast"]["HeLa_S3"]["SBS13_CG_vs_CA"]),
            },
            "nonPCAWG_WGS": {
                "CG_vs_CT": _pick_tost(cohort_res["nonPCAWG_WGS"]["block2_replication_strand_dual_contrast"]["HeLa_S3"]["SBS13_CG_vs_SBS2_CT"]),
                "CG_vs_CA": _pick_tost(cohort_res["nonPCAWG_WGS"]["block2_replication_strand_dual_contrast"]["HeLa_S3"]["SBS13_CG_vs_CA"]),
            },
            "POG570_WGS_constitutive": {
                "CG_vs_CT": _pick_tost(cohort_res["POG570_WGS"]["block2_replication_strand_dual_contrast"]["constitutive_3of4"]["SBS13_CG_vs_SBS2_CT"]),
                "CG_vs_CA": _pick_tost(cohort_res["POG570_WGS"]["block2_replication_strand_dual_contrast"]["constitutive_3of4"]["SBS13_CG_vs_CA"]),
            },
        },
        "transcription_strand_TS_minus_NTS": {
            "nonPCAWG_WGS": {
                "CG_vs_CA": _pick_tost(npw_tcr["SBS13_CG_vs_CA_primary"]["TS_minus_NTS_TOST"]),
                "CG_vs_CT": _pick_tost(npw_tcr["SBS13_CG_vs_SBS2_CT_secondary"]["TS_minus_NTS_TOST"]),
            },
            "POG570_WGS": {
                "CG_vs_CA": _pick_tost(pog_tcr["SBS13_CG_vs_CA_primary"]["TS_minus_NTS_TOST"]),
                "CG_vs_CT": _pick_tost(pog_tcr["SBS13_CG_vs_SBS2_CT_secondary"]["TS_minus_NTS_TOST"]),
            },
        },
        "genic_minus_intergenic": {
            "nonPCAWG_WGS": {
                "CG_vs_CA": _pick_tost(npw_tcr["SBS13_CG_vs_CA_primary"]["Genic_minus_Intergenic_TOST"]),
                "CG_vs_CT": _pick_tost(npw_tcr["SBS13_CG_vs_SBS2_CT_secondary"]["Genic_minus_Intergenic_TOST"]),
            },
            "POG570_WGS": {
                "CG_vs_CA": _pick_tost(pog_tcr["SBS13_CG_vs_CA_primary"]["Genic_minus_Intergenic_TOST"]),
                "CG_vs_CT": _pick_tost(pog_tcr["SBS13_CG_vs_SBS2_CT_secondary"]["Genic_minus_Intergenic_TOST"]),
            },
        },
        "YTCA_minus_RTCA": {
            "POG570_WGS": {
                "CG_vs_CA": _pick_tost(pog_ytca["SBS13_CG_vs_CA"]["YTCA_minus_RTCA_jackknife"]),
                "CG_vs_CT": _pick_tost(pog_ytca["SBS13_CG_vs_SBS2_CT_sensitivity"]["YTCA_minus_RTCA_jackknife"]),
            },
        },
        "clustering_2kb_vs_gt20kb": {
            "nonPCAWG_WGS": {
                "CG_vs_CA": _pick_tost(npw_cl["split_2kb_vs_gt20kb"]["SBS13_CG_vs_CA"]["clustered_minus_dispersed_TOST"]),
                "CG_vs_CT": _pick_tost(npw_cl["split_2kb_vs_gt20kb"]["SBS13_CG_vs_SBS2_CT"]["clustered_minus_dispersed_TOST"]),
            },
            "POG570_WGS": {
                "CG_vs_CA": _pick_tost(pog_cl["split_2kb_vs_gt20kb"]["SBS13_CG_vs_CA"]["clustered_minus_dispersed_TOST"]),
                "CG_vs_CT": _pick_tost(pog_cl["split_2kb_vs_gt20kb"]["SBS13_CG_vs_SBS2_CT"]["clustered_minus_dispersed_TOST"]),
            },
        },
        "clustering_10kb_partition": {
            "nonPCAWG_WGS": {
                "CG_vs_CA": _pick_tost(npw_cl["split_10kb_partition"]["SBS13_CG_vs_CA"]["clustered_minus_dispersed_TOST"]),
                "CG_vs_CT": _pick_tost(npw_cl["split_10kb_partition"]["SBS13_CG_vs_SBS2_CT"]["clustered_minus_dispersed_TOST"]),
            },
            "POG570_WGS": {
                "CG_vs_CA": _pick_tost(pog_cl["split_10kb_partition"]["SBS13_CG_vs_CA"]["clustered_minus_dispersed_TOST"]),
                "CG_vs_CT": _pick_tost(pog_cl["split_10kb_partition"]["SBS13_CG_vs_SBS2_CT"]["clustered_minus_dispersed_TOST"]),
            },
        },
        "clustering_kataegis_ge3_10kb_vs_gt20kb": {
            "nonPCAWG_WGS": {
                "CG_vs_CA": _pick_tost(npw_cl["split_kataegis_ge3_10kb_vs_gt20kb"]["SBS13_CG_vs_CA"]["clustered_minus_dispersed_TOST"]),
                "CG_vs_CT": _pick_tost(npw_cl["split_kataegis_ge3_10kb_vs_gt20kb"]["SBS13_CG_vs_SBS2_CT"]["clustered_minus_dispersed_TOST"]),
            },
            "POG570_WGS": {
                "CG_vs_CA": _pick_tost(pog_cl["split_kataegis_ge3_10kb_vs_gt20kb"]["SBS13_CG_vs_CA"]["clustered_minus_dispersed_TOST"]),
                "CG_vs_CT": _pick_tost(pog_cl["split_kataegis_ge3_10kb_vs_gt20kb"]["SBS13_CG_vs_SBS2_CT"]["clustered_minus_dispersed_TOST"]),
            },
        },
        "homopolymer_ge4bp_exclusion": {
            "nonPCAWG_WGS": {
                "CG_vs_CA_gamma": npw_cl["homopolymer_ge4bp_exclusion"]["SBS13_CG_vs_CA_no_homopolymer"]["gamma_hat"],
                "CG_vs_CA_p1s": npw_cl["homopolymer_ge4bp_exclusion"]["SBS13_CG_vs_CA_no_homopolymer"]["p_1s_pos_t"],
                "CG_vs_CT_gamma": npw_cl["homopolymer_ge4bp_exclusion"]["SBS13_CG_vs_SBS2_CT_no_homopolymer"]["gamma_hat"],
                "CG_vs_CT_p1s": npw_cl["homopolymer_ge4bp_exclusion"]["SBS13_CG_vs_SBS2_CT_no_homopolymer"]["p_1s_pos_t"],
                "pct_excluded": round(float(npw_cl["homopolymer_ge4bp_exclusion"]["frac_excluded"]) * 100.0, 2),
            },
            "POG570_WGS": {
                "CG_vs_CA_gamma": pog_cl["homopolymer_ge4bp_exclusion"]["SBS13_CG_vs_CA_no_homopolymer"]["gamma_hat"],
                "CG_vs_CA_p1s": pog_cl["homopolymer_ge4bp_exclusion"]["SBS13_CG_vs_CA_no_homopolymer"]["p_1s_pos_t"],
                "CG_vs_CT_gamma": pog_cl["homopolymer_ge4bp_exclusion"]["SBS13_CG_vs_SBS2_CT_no_homopolymer"]["gamma_hat"],
                "CG_vs_CT_p1s": pog_cl["homopolymer_ge4bp_exclusion"]["SBS13_CG_vs_SBS2_CT_no_homopolymer"]["p_1s_pos_t"],
                "pct_excluded": round(float(pog_cl["homopolymer_ge4bp_exclusion"]["frac_excluded"]) * 100.0, 2),
            },
        },
    }


def run_synthetic_demo() -> None:
    """Fast self-contained verification of MH OR direction, Cochran's Q, RFD dd, and organ map."""
    rng = np.random.default_rng(20261211)
    assert map_organ_group("Breast-AdenoCA") == "Breast"
    assert map_organ_group("BRCA") == "Breast"
    assert map_organ_group("HNSC") == "Head_and_Neck"

    n = 12000
    arr20 = rng.integers(0, 4, size=(n, 20), dtype=np.uint8)
    arr20[:, v03.OFF_IDX_20[-1]] = 3  # -1 == T
    arr20[:, v03.OFF_IDX_20[1]] = rng.integers(0, 4, size=n, dtype=np.uint8)
    tri_arr = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)
    donor_arr = np.array([f"D{i % 24:02d}" for i in range(n)], dtype=object)

    i2, i3 = v03.OFF_IDX_20[2], v03.OFF_IDX_20[3]
    is_aa = (arr20[:, i2] == 0) & (arr20[:, i3] == 0)
    # Plant higher C>G over C>A/C>T in (+2,+3)==AA across donors
    probs = rng.random(n)
    m_cg = np.where(is_aa, probs < 0.70, probs < 0.40)
    m_ca = (~m_cg) & (rng.random(n) < 0.5)
    m_ct = (~m_cg) & (~m_ca)

    subs = wp.build_named_subspaces()
    b_23 = subs["V4_rc_odd_3df"][:, 0]
    b_23_cell = wp.build_v4_basis() @ b_23

    plain = compute_plain_effect_sizes(arr20, tri_arr, donor_arr, m_ca, m_cg, m_ct, b_23_cell)
    aa_entry = plain["dinucleotides_16"][0]
    assert aa_entry["dinucleotide"] == "AA"
    assert aa_entry["CG_vs_CA_mh"]["or_mh"] > 2.0, aa_entry

    # Synthetic Cochran Q on equal estimates should be ~0 with p > 0.9
    q_res = cochrans_q([
        {"too_few_clusters": False, "K_inf": 15, "gamma_hat": 0.65, "se_conservative": 0.05},
        {"too_few_clusters": False, "K_inf": 15, "gamma_hat": 0.65, "se_conservative": 0.05},
    ])
    assert q_res["Q"] == 0.0 and q_res["df"] == 1
    print(f"[Synthetic Demo] PASS: AA OR_MH={aa_entry['CG_vs_CA_mh']['or_mh']} CI={aa_entry['CG_vs_CA_mh']['ci95_or_mh']}, Q={q_res['Q']}.")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--synthetic-demo", action="store_true", help="Run fast synthetic verification and exit.")
    args = parser.parse_args()
    if args.synthetic_demo:
        run_synthetic_demo()
        return 0

    t_start = time.time()
    tmpl = json.loads(v03.TEMPLATE_JSON.read_text())["templates"]["(+2,+3)"]
    b_23 = np.array(tmpl["unit_theta_fg_v4"], dtype=np.float64)
    b_23 /= np.linalg.norm(b_23)
    b_23_cell = wp.build_v4_basis() @ b_23

    pc_dev = load_pcawg_split("discovery")
    pc_val = load_pcawg_split("validation")
    chroms19, v21_19 = v04._load_hg19_chroms_and_v21()
    npw = load_nonpcawg_split(chroms19, v21_19)
    del chroms19, v21_19
    pog = load_pog570_split()

    cohort_res = {
        "PCAWG_dev": evaluate_cohort_r3(pc_dev, b_23, b_23_cell, is_discovery=True),
        "PCAWG_val_dev": evaluate_cohort_r3(pc_val, b_23, b_23_cell, is_discovery=False),
        "nonPCAWG_WGS": evaluate_cohort_r3(npw, b_23, b_23_cell, is_discovery=False),
        "POG570_WGS": evaluate_cohort_r3(pog, b_23, b_23_cell, is_discovery=False),
    }

    verify_frozen_parity(cohort_res)

    # Combined independent external + metastatic POG570 16-dinucleotide plain effect sizes
    # Prefix donor IDs to guarantee zero donor-ID collision between cohorts
    comb_arr20 = np.vstack([npw["arr20"], pog["arr20"]])
    comb_tri = np.concatenate([npw["tri_arr"], pog["tri_arr"]])
    comb_donor = np.array(
        [f"NPW_{d}" for d in npw["donor_arr"].tolist()] + [f"POG_{d}" for d in pog["donor_arr"].tolist()],
        dtype=object,
    )
    comb_ca = np.concatenate([npw["m_ca"], pog["m_ca"]])
    comb_cg = np.concatenate([npw["m_cg"], pog["m_cg"]])
    comb_ct = np.concatenate([npw["m_ct"], pog["m_ct"]])
    combined_plain = compute_plain_effect_sizes(comb_arr20, comb_tri, comb_donor, comb_ca, comb_cg, comb_ct, b_23_cell)

    conf_matrix = build_confounder_dual_matrix(cohort_res)

    out = {
        "epistemic_classification": "post_hoc_round3_stratification",
        "runtime_sec_total": round(time.time() - t_start, 2),
        "cohorts": cohort_res,
        "combined_nonPCAWG_plus_POG570_plain_effect_sizes": combined_plain,
        "confounder_dual_contrast_matrix": conf_matrix,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"[DONE] Wrote {OUT_JSON} in {out['runtime_sec_total']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
