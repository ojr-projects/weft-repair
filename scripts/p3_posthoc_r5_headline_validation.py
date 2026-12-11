#!/usr/bin/env python3
"""Post-hoc Round-5 validation of the +2=A / single-base headline and (+1,+2) parity:
  Block 1 — (+1,+2) parity decomposition (RC-even vs RC-odd, B-DNA, 15-df G^2 / WLS R^2)
            across PCAWG_val_dev, nonPCAWG_WGS, POG570_WGS, combined, and yeast mph1Δ.
  Block 2 — Sequential (Type-I) (+2,+3) deviance and WLS R^2 shares (+2, +3|+2, pairwise)
            summing strictly to 100%, plus reverse order (+3, +2|+3).
  Block 3 — Yeast (Puzon 2026) +2 and +3 Mantel-Haenszel ORs (mph1Δ, WT, and
            cross-arm mph1Δ C>G vs ung1Δ C>T + excision controls).
  Block 4 — Human cell-line single-enzyme & repair knockouts (Petljak 2022):
            A3B_KO (A3A-only), A3A_KO (A3B-only), WT, REV1_KO (with C>G rates), UNG2_KO.
  Block 5 — Normal human epithelium (Wang 2023 small intestine, Lawson 2020 bladder) +2 ORs.
  Block 6 — High-purity (P >= 0.95) and confounder stability on the +2 A/T log-OR scale:
            replication strand, transcription strand (TS vs NTS), <=2 kb / <=10 kb /
            kataegis clustering vs dispersed, and symmetric >=4 bp homopolymer exclusion.
  Block 7 — Tumour-type homogeneity (Cochran's Q and I^2) on the +2 A/T log-OR scale.

Read-only with respect to all frozen confirmatory scripts and outputs.
Outputs: results/p3_posthoc_r5_headline_validation.json
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.stats import chi2, norm

ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = ROOT / "src"
SCRIPTS_DIR = ROOT / "scripts"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from weft_repair import phys as wp
import v03_val_dev_confirmatory as v03
import v04_vault_final_confirmatory as v04
import v02_petljak_causal_ko as pet
import p3c_normal_tissue_confirmatory as p3c
import p3e_causal_yeast_aid_confirmatory as p3e
import p3_posthoc_ytca_and_tcr as post1
import p3_posthoc_r2_diagnostics as r2
import p3_posthoc_r3_stratification as r3
import p3_posthoc_r4_marginal_and_mirror as r4

OUT_JSON = ROOT / "results" / "p3_posthoc_r5_headline_validation.json"
BASES = "ACGT"
BASE_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}


# ---------------------------------------------------------------------------
# Generic Stratified Mantel-Haenszel + Jackknife Helpers
# ---------------------------------------------------------------------------

def _mh_table_2x2(
    a_s: np.ndarray,  # group B, base/feature hi (K, S) or (S,)
    b_s: np.ndarray,  # group A, hi
    c_s: np.ndarray,  # group B, lo
    d_s: np.ndarray,  # group A, lo
    unit_ids_k: Optional[np.ndarray] = None,
) -> dict:
    """Mantel-Haenszel OR comparing group B over group A for hi vs lo, with RBG + delete-1-unit jackknife SE."""
    a_s = np.asarray(a_s, dtype=np.float64)
    b_s = np.asarray(b_s, dtype=np.float64)
    c_s = np.asarray(c_s, dtype=np.float64)
    d_s = np.asarray(d_s, dtype=np.float64)
    if a_s.ndim == 1:
        a_s, b_s, c_s, d_s = a_s[:, None], b_s[:, None], c_s[:, None], d_s[:, None]

    T_s = a_s + b_s + c_s + d_s
    n_b_hi, n_a_hi = int(a_s.sum()), int(b_s.sum())
    n_b_lo, n_a_lo = int(c_s.sum()), int(d_s.sum())

    valid = (T_s > 0) & ((a_s + b_s) > 0) & ((c_s + d_s) > 0) & ((a_s + c_s) > 0) & ((b_s + d_s) > 0)
    if not np.any(valid):
        return {
            "or_mh": None,
            "log_or": None,
            "ci95_or": None,
            "se_cons": None,
            "n_b_hi": n_b_hi,
            "n_a_hi": n_a_hi,
            "n_b_lo": n_b_lo,
            "n_a_lo": n_a_lo,
            "k_inf": 0,
        }

    a_v, b_v, c_v, d_v, T_v = a_s[valid], b_s[valid], c_s[valid], d_s[valid], T_s[valid]
    R_v = (a_v * d_v) / T_v
    S_v = (b_v * c_v) / T_v
    R_tot = float(R_v.sum())
    S_tot = float(S_v.sum())
    if R_tot <= 0.0 or S_tot <= 0.0:
        return {
            "or_mh": None,
            "log_or": None,
            "ci95_or": None,
            "se_cons": None,
            "n_b_hi": n_b_hi,
            "n_a_hi": n_a_hi,
            "n_b_lo": n_b_lo,
            "n_a_lo": n_a_lo,
            "k_inf": 0,
        }

    or_mh = R_tot / S_tot
    log_or = math.log(or_mh)
    P_v = (a_v + d_v) / T_v
    Q_v = (b_v + c_v) / T_v
    var_rbg = (
        float(np.sum(P_v * R_v)) / (2.0 * R_tot * R_tot)
        + float(np.sum(P_v * S_v + Q_v * R_v)) / (2.0 * R_tot * S_tot)
        + float(np.sum(Q_v * S_v)) / (2.0 * S_tot * S_tot)
    )
    se_rbg = math.sqrt(max(var_rbg, 1e-18))

    R_by_k = np.where(valid, (a_s * d_s) / np.maximum(T_s, 1.0), 0.0).sum(axis=1)
    S_by_k = np.where(valid, (b_s * c_s) / np.maximum(T_s, 1.0), 0.0).sum(axis=1)
    contrib = (R_by_k > 0) | (S_by_k > 0)
    K_inf = int(np.sum(contrib))

    se_jack = 0.0
    jack_valid = False
    if K_inf >= 3:
        r_loo = R_tot - R_by_k[contrib]
        s_loo = S_tot - S_by_k[contrib]
        if np.all((r_loo > 0) & (s_loo > 0)):
            log_loo = np.log(r_loo / s_loo)
            se_jack = math.sqrt(((K_inf - 1.0) / K_inf) * float(np.sum((log_loo - float(np.mean(log_loo))) ** 2)))
            jack_valid = True

    se_cons = max(se_rbg, se_jack)
    z_stat = log_or / max(se_cons, 1e-18)
    p_2s = float(2.0 * norm.sf(abs(z_stat)))
    return {
        "ratio_hi": round(n_b_hi / max(n_a_hi, 1), 4) if n_a_hi > 0 else None,
        "ratio_lo": round(n_b_lo / max(n_a_lo, 1), 4) if n_a_lo > 0 else None,
        "or_mh": round(or_mh, 4),
        "log_or": round(log_or, 6),
        "ci95_or": [round(math.exp(log_or - 1.96 * se_cons), 4), round(math.exp(log_or + 1.96 * se_cons), 4)],
        "ci95_log_or": [round(log_or - 1.96 * se_cons, 4), round(log_or + 1.96 * se_cons, 4)],
        "se_rbg": round(se_rbg, 4),
        "se_jack": round(se_jack, 4) if jack_valid else None,
        "se_cons": round(se_cons, 4),
        "jackknife_valid": jack_valid,
        "k_inf": K_inf,
        "n_b_hi": n_b_hi,
        "n_a_hi": n_a_hi,
        "n_b_lo": n_b_lo,
        "n_a_lo": n_a_lo,
        "z_mh": round(z_stat, 2),
        "p_2s_mh": float(f"{p_2s:.3e}"),
    }


def _build_donor_tri_pos_tensor(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    off_idx: int,
) -> Tuple[np.ndarray, np.ndarray]:
    """Build (K_d, 16_tri, 2_grp[0=A, 1=B], 4_base) tensor and unique donor keys."""
    m = m_a | m_b
    if not np.any(m):
        return np.zeros((0, 16, 2, 4), dtype=np.int64), np.zeros(0, dtype=object)
    y = m_b[m].astype(np.int64)
    u_d, inv_d = np.unique(donor_arr[m], return_inverse=True)
    K_d = len(u_d)
    tr = tri_arr[m].astype(np.int64)
    b = arr20[m, off_idx].astype(np.int64)
    valid_b = (b >= 0) & (b < 4) & (tr >= 0) & (tr < 16)
    inv_d, tr, y, b = inv_d[valid_b], tr[valid_b], y[valid_b], b[valid_b]
    flat = ((inv_d * 16 + tr) * 2 + y) * 4 + b
    tens4 = np.bincount(flat, minlength=K_d * 128).reshape(K_d, 16, 2, 4)
    return tens4, u_d


def eval_pos_ors_within_clusters(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    off: int = 2,
) -> dict:
    """Compute within-cluster x tri MH A/T, G/C, and single-base ORs plus 3-df position score test."""
    idx_o = v03.OFF_IDX_20[off]
    tens4, _ = _build_donor_tri_pos_tensor(arr20, tri_arr, donor_arr, m_a, m_b, idx_o)
    if tens4.shape[0] == 0:
        return {"n_a": 0, "n_b": 0, "A_vs_T": {"or_mh": None}, "G_vs_C": {"or_mh": None}, "base_vs_other": {}}
    tot_a = int(tens4[:, :, 0, :].sum())
    tot_b = int(tens4[:, :, 1, :].sum())

    a_vs_t = _mh_table_2x2(tens4[:, :, 1, 0], tens4[:, :, 0, 0], tens4[:, :, 1, 3], tens4[:, :, 0, 3])
    g_vs_c = _mh_table_2x2(tens4[:, :, 1, 2], tens4[:, :, 0, 2], tens4[:, :, 1, 1], tens4[:, :, 0, 1])

    base_vs_other = {}
    all_b = tens4.sum(axis=3)
    for bi, ch in enumerate(BASES):
        hi_1 = tens4[:, :, 1, bi]
        hi_0 = tens4[:, :, 0, bi]
        lo_1 = all_b[:, :, 1] - hi_1
        lo_0 = all_b[:, :, 0] - hi_0
        base_vs_other[ch] = _mh_table_2x2(hi_1, hi_0, lo_1, lo_0)

    t3 = r4._score_3df_single_pos(tens4)
    return {
        "offset": off,
        "n_a": tot_a,
        "n_b": tot_b,
        "ratio_b_to_a": round(tot_b / max(tot_a, 1), 3) if tot_a > 0 else None,
        "A_vs_T": a_vs_t,
        "G_vs_C": g_vs_c,
        "base_vs_other": base_vs_other,
        "score_3df": t3,
    }


def eval_pos_ors_diff_two_conditions(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    mask_cond0: np.ndarray,
    mask_cond1: np.ndarray,
    off: int = 2,
) -> dict:
    """Evaluate +2 A/T OR in cond0 and cond1 plus paired delete-1-donor jackknife difference Δlog(OR)."""
    idx_o = v03.OFF_IDX_20[off]
    res0 = eval_pos_ors_within_clusters(arr20, tri_arr, donor_arr, m_a & mask_cond0, m_b & mask_cond0, off=off)
    res1 = eval_pos_ors_within_clusters(arr20, tri_arr, donor_arr, m_a & mask_cond1, m_b & mask_cond1, off=off)

    # Align on shared donor universe for paired delete-1-donor jackknife of log_or1 - log_or0
    m_any = (m_a | m_b) & (mask_cond0 | mask_cond1)
    u_donors, inv_d = np.unique(donor_arr[m_any], return_inverse=True)
    # Build mapped donor ids matching m_any
    m_idx = np.flatnonzero(m_any)
    d_full = np.full(len(arr20), -1, dtype=np.int64)
    d_full[m_idx] = inv_d
    K_u = len(u_donors)

    def _r_s_per_donor(cond_mask: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float, float, float]:
        mc = (m_a | m_b) & cond_mask
        if not np.any(mc) or K_u == 0:
            z = np.zeros(K_u, dtype=np.float64)
            return z, z, 0.0, 0.0, 0.0
        dk = d_full[mc]
        tr = tri_arr[mc].astype(np.int64)
        y = m_b[mc].astype(np.int64)
        b = arr20[mc, idx_o].astype(np.int64)
        at = ((b == 0) | (b == 3)) & (tr >= 0) & (tr < 16)
        dk, tr, y, b = dk[at], tr[at], y[at], b[at]
        is_a = (b == 0).astype(np.int64)
        # layout: (K_u, 16, 2_grp, 2_base[0=T, 1=A])
        flat = ((dk * 16 + tr) * 2 + y) * 2 + is_a
        t4 = np.bincount(flat, minlength=K_u * 64).reshape(K_u, 16, 2, 2).astype(np.float64)
        a_s, b_s = t4[:, :, 1, 1], t4[:, :, 0, 1]
        c_s, d_s = t4[:, :, 1, 0], t4[:, :, 0, 0]
        T_s = a_s + b_s + c_s + d_s
        v = (T_s > 0) & ((a_s + b_s) > 0) & ((c_s + d_s) > 0) & ((a_s + c_s) > 0) & ((b_s + d_s) > 0)
        R_s = np.where(v, (a_s * d_s) / np.maximum(T_s, 1.0), 0.0)
        S_s = np.where(v, (b_s * c_s) / np.maximum(T_s, 1.0), 0.0)
        R_tot, S_tot = float(R_s.sum()), float(S_s.sum())
        if R_tot <= 0.0 or S_tot <= 0.0:
            z = np.zeros(K_u, dtype=np.float64)
            return z, z, 0.0, 0.0, 0.0
        P_s = np.where(v, (a_s + d_s) / np.maximum(T_s, 1.0), 0.0)
        Q_s = np.where(v, (b_s + c_s) / np.maximum(T_s, 1.0), 0.0)
        var_rbg = (
            float(np.sum(P_s * R_s)) / (2.0 * R_tot * R_tot)
            + float(np.sum(P_s * S_s + Q_s * R_s)) / (2.0 * R_tot * S_tot)
            + float(np.sum(Q_s * S_s)) / (2.0 * S_tot * S_tot)
        )
        return R_s.sum(axis=1), S_s.sum(axis=1), R_tot, S_tot, math.sqrt(max(var_rbg, 1e-18))

    R0_d, S0_d, R0, S0, se0_rbg = _r_s_per_donor(mask_cond0)
    R1_d, S1_d, R1, S1, se1_rbg = _r_s_per_donor(mask_cond1)
    diff_out = {
        "delta_log_or": None,
        "ratio_or_cond1_over_cond0": None,
        "se_cons": None,
        "ci95_delta_log_or": None,
        "p_2s_diff": None,
    }
    if R0 > 0 and S0 > 0 and R1 > 0 and S1 > 0:
        dlog = math.log(R1 / S1) - math.log(R0 / S0)
        contrib = (R0_d > 0) | (S0_d > 0) | (R1_d > 0) | (S1_d > 0)
        K_inf = int(np.sum(contrib))
        se_rbg_d = math.sqrt(se0_rbg ** 2 + se1_rbg ** 2)
        se_jack_d = 0.0
        jack_ok = False
        if K_inf >= 3:
            r0l, s0l = R0 - R0_d[contrib], S0 - S0_d[contrib]
            r1l, s1l = R1 - R1_d[contrib], S1 - S1_d[contrib]
            if np.all((r0l > 0) & (s0l > 0) & (r1l > 0) & (s1l > 0)):
                dl_loo = np.log(r1l / s1l) - np.log(r0l / s0l)
                se_jack_d = math.sqrt(((K_inf - 1.0) / K_inf) * float(np.sum((dl_loo - float(np.mean(dl_loo))) ** 2)))
                jack_ok = True
        se_d = max(se_rbg_d, se_jack_d)
        z_d = dlog / max(se_d, 1e-18)
        diff_out = {
            "delta_log_or": round(dlog, 4),
            "ratio_or_cond1_over_cond0": round(math.exp(dlog), 4),
            "se_rbg": round(se_rbg_d, 4),
            "se_jack": round(se_jack_d, 4) if jack_ok else None,
            "se_cons": round(se_d, 4),
            "k_inf_union": K_inf,
            "ci95_delta_log_or": [round(dlog - 1.96 * se_d, 4), round(dlog + 1.96 * se_d, 4)],
            "ci95_ratio_or": [round(math.exp(dlog - 1.96 * se_d), 4), round(math.exp(dlog + 1.96 * se_d), 4)],
            "p_2s_diff": float(f"{2.0 * norm.sf(abs(z_d)):.3e}"),
        }

    return {"cond0": res0, "cond1": res1, "cond1_minus_cond0": diff_out}


def eval_cross_arm_pos_ors(
    arr20_a: np.ndarray,
    tri_a: np.ndarray,
    clone_a: np.ndarray,
    arr20_b: np.ndarray,
    tri_b: np.ndarray,
    clone_b: np.ndarray,
    off: int = 2,
) -> dict:
    """Cross-arm trinucleotide-stratified MH +2/+3 OR comparing arm B over arm A with two-sample clone jackknife SE."""
    idx_o = v03.OFF_IDX_20[off]

    def _per_clone_tri(arr20: np.ndarray, tri: np.ndarray, clone: np.ndarray, n_strata: int) -> np.ndarray:
        _, inv = np.unique(clone, return_inverse=True)
        K = int(inv.max()) + 1 if len(inv) > 0 else 0
        b = arr20[:, idx_o].astype(np.int64)
        tr = tri.astype(np.int64)
        ok = (b >= 0) & (b < 4) & (tr >= 0) & (tr < n_strata)
        inv, tr, b = inv[ok], tr[ok], b[ok]
        flat = (inv * n_strata + tr) * 4 + b
        return np.bincount(flat, minlength=K * n_strata * 4).reshape(K, n_strata, 4).astype(np.float64)

    max_tr = max(int(np.max(tri_a)) if len(tri_a) else 15, int(np.max(tri_b)) if len(tri_b) else 15)
    n_strata = max(16, max_tr + 1)
    t_a = _per_clone_tri(arr20_a, tri_a, clone_a, n_strata)  # (Ka, n_strata, 4)
    t_b = _per_clone_tri(arr20_b, tri_b, clone_b, n_strata)  # (Kb, n_strata, 4)
    tot_a_tri = t_a.sum(axis=0)  # (16, 4)
    tot_b_tri = t_b.sum(axis=0)  # (16, 4)

    def _pair_mh_two_arm(hi_idx: int, lo_idx_or_none: Optional[int]) -> dict:
        def _slice_pair(m_a_t: np.ndarray, m_b_t: np.ndarray):
            a_s = m_b_t[:, hi_idx]
            b_s = m_a_t[:, hi_idx]
            if lo_idx_or_none is None:
                c_s = m_b_t.sum(axis=1) - a_s
                d_s = m_a_t.sum(axis=1) - b_s
            else:
                c_s = m_b_t[:, lo_idx_or_none]
                d_s = m_a_t[:, lo_idx_or_none]
            T_s = a_s + b_s + c_s + d_s
            v = (T_s > 0) & ((a_s + b_s) > 0) & ((c_s + d_s) > 0) & ((a_s + c_s) > 0) & ((b_s + d_s) > 0)
            if not np.any(v):
                return None
            av, bv, cv, dv, Tv = a_s[v], b_s[v], c_s[v], d_s[v], T_s[v]
            Rv = (av * dv) / Tv
            Sv = (bv * cv) / Tv
            Rt, St = float(Rv.sum()), float(Sv.sum())
            if Rt <= 0.0 or St <= 0.0:
                return None
            Pv = (av + dv) / Tv
            Qv = (bv + cv) / Tv
            var_rbg = (
                float(np.sum(Pv * Rv)) / (2.0 * Rt * Rt)
                + float(np.sum(Pv * Sv + Qv * Rv)) / (2.0 * Rt * St)
                + float(np.sum(Qv * Sv)) / (2.0 * St * St)
            )
            return math.log(Rt / St), math.sqrt(max(var_rbg, 1e-18))

        base_res = _slice_pair(tot_a_tri, tot_b_tri)
        if base_res is None:
            return {"or_mh": None, "n_a": int(tot_a_tri.sum()), "n_b": int(tot_b_tri.sum())}
        log_or, se_rbg = base_res

        # Two-sample clone jackknife: delete one clone from arm A, then arm B
        var_jack = 0.0
        jack_a_ok = True
        Ka = t_a.shape[0]
        if Ka >= 3:
            vals_a = []
            for k in range(Ka):
                r = _slice_pair(tot_a_tri - t_a[k], tot_b_tri)
                if r is None:
                    jack_a_ok = False
                    break
                vals_a.append(r[0])
            if jack_a_ok:
                va = np.array(vals_a, dtype=np.float64)
                var_jack += ((Ka - 1.0) / Ka) * float(np.sum((va - float(np.mean(va))) ** 2))
        else:
            jack_a_ok = False

        jack_b_ok = True
        Kb = t_b.shape[0]
        if Kb >= 3:
            vals_b = []
            for k in range(Kb):
                r = _slice_pair(tot_a_tri, tot_b_tri - t_b[k])
                if r is None:
                    jack_b_ok = False
                    break
                vals_b.append(r[0])
            if jack_b_ok:
                vb = np.array(vals_b, dtype=np.float64)
                var_jack += ((Kb - 1.0) / Kb) * float(np.sum((vb - float(np.mean(vb))) ** 2))
        else:
            jack_b_ok = False

        se_jack = math.sqrt(var_jack) if (jack_a_ok and jack_b_ok) else 0.0
        se_cons = max(se_rbg, se_jack)
        z_stat = log_or / max(se_cons, 1e-18)
        return {
            "or_mh": round(math.exp(log_or), 4),
            "log_or": round(log_or, 6),
            "ci95_or": [round(math.exp(log_or - 1.96 * se_cons), 4), round(math.exp(log_or + 1.96 * se_cons), 4)],
            "se_rbg": round(se_rbg, 4),
            "se_jack": round(se_jack, 4) if (jack_a_ok and jack_b_ok) else None,
            "se_cons": round(se_cons, 4),
            "z_mh": round(z_stat, 2),
            "p_2s_mh": float(f"{2.0 * norm.sf(abs(z_stat)):.3e}"),
        }

    bvo = {ch: _pair_mh_two_arm(bi, None) for bi, ch in enumerate(BASES)}
    return {
        "offset": off,
        "n_clones_a": int(t_a.shape[0]),
        "n_clones_b": int(t_b.shape[0]),
        "n_a": int(tot_a_tri.sum()),
        "n_b": int(tot_b_tri.sum()),
        "A_vs_T": _pair_mh_two_arm(0, 3),
        "G_vs_C": _pair_mh_two_arm(2, 1),
        "base_vs_other": bvo,
    }


# ---------------------------------------------------------------------------
# Block 1: (+1, +2) Parity & Sequential Type-I Deviance Decomposition
# ---------------------------------------------------------------------------

def eval_p1_p2_parity_and_deviance(
    arr20: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    bases: Dict[str, np.ndarray],
) -> dict:
    """Test (+1,+2) across TCN mutations stratified by donor ONLY (so +1 and +2 form a 4x4 table)."""
    subs = wp.build_named_subspaces()
    phys = wp.build_biophys_subspaces()
    i1, i2 = v03.OFF_IDX_20[1], v03.OFF_IDX_20[2]  # (+1, +2) in 5'->3' order!

    # Restrict strictly to TCN (C-mut with b(-1) == T == 3); loaders already store C-muts
    m_tcn = (
        (arr20[:, v03.OFF_IDX_20[-1]] == 3)
        & (arr20[:, i1] < 4)
        & (arr20[:, i2] < 4)
    )
    m = (m_a | m_b) & m_tcn
    if not np.any(m):
        return {"n_a": 0, "n_b": 0}

    y = m_b[m].astype(np.int8)
    _, inv_d = np.unique(donor_arr[m], return_inverse=True)
    K_d = int(inv_d.max()) + 1
    a_m = arr20[m]

    # 1. Exact IPF Fisher-score parity split identical to (+2,+3) and (-3,-2)
    t0_t, t1_t = wp.build_stratified_2sample_tables(a_m, y, inv_d.astype(np.int64), i1, i2)
    res = wp.score_and_fisher_2sample(t0_t, t1_t)
    parity_stats = r2.summarize_pair_stats(res["U"], res["I"], None, subs, phys, None)

    # 2. Sequential 15-df binomial deviance & WLS R^2 (donor-only strata so +1 is free)
    cell = a_m[:, i1].astype(np.int64) * 4 + a_m[:, i2].astype(np.int64)
    flat = (inv_d * 2 + y.astype(np.int64)) * 16 + cell
    tens = np.bincount(flat, minlength=K_d * 32).reshape(K_d, 2, 16)
    n0 = tens[:, 0, :].astype(np.float64)
    n1 = tens[:, 1, :].astype(np.float64)
    act = (n0.sum(axis=1) > 0) & (n1.sum(axis=1) > 0)
    n0_a, n1_a = n0[act], n1[act]

    ll_null, _, _ = r4._fit_stratified_logit_deviance(n0_a, n1_a, None)
    ll_p1, _, _ = r4._fit_stratified_logit_deviance(n0_a, n1_a, bases["p2"])  # first index i1 = +1
    ll_p2, _, _ = r4._fit_stratified_logit_deviance(n0_a, n1_a, bases["p3"])  # second index i2 = +2
    ll_add, beta_add, _ = r4._fit_stratified_logit_deviance(n0_a, n1_a, bases["add"])
    ll_add_rce, beta_add_rce, _ = r4._fit_stratified_logit_deviance(
        n0_a, n1_a, bases["add_rce"], init_beta=np.concatenate([beta_add, np.zeros(6)])
    )
    ll_add_rco, _, _ = r4._fit_stratified_logit_deviance(
        n0_a, n1_a, np.hstack([bases["add"], bases["rco"]]), init_beta=np.concatenate([beta_add, np.zeros(3)])
    )
    ll_full, _, eta_full16 = r4._fit_stratified_logit_deviance(
        n0_a, n1_a, bases["full"], init_beta=np.concatenate([beta_add_rce, np.zeros(3)])
    )

    g2_tot = max(0.0, 2.0 * (ll_full - ll_null))
    g2_p1 = max(0.0, 2.0 * (ll_p1 - ll_null))
    g2_p2 = max(0.0, 2.0 * (ll_p2 - ll_null))
    g2_add = max(0.0, 2.0 * (ll_add - ll_null))
    g2_p2_given_p1 = max(0.0, 2.0 * (ll_add - ll_p1))
    g2_p1_given_p2 = max(0.0, 2.0 * (ll_add - ll_p2))
    g2_pw = max(0.0, 2.0 * (ll_full - ll_add))
    g2_rco_given_add_rce = max(0.0, 2.0 * (ll_full - ll_add_rce))
    g2_rce_given_add_rco = max(0.0, 2.0 * (ll_full - ll_add_rco))
    g2_rce_given_add = max(0.0, 2.0 * (ll_add_rce - ll_add))
    g2_rco_given_add = max(0.0, 2.0 * (ll_add_rco - ll_add))

    # Weighted sequential R^2 (including intercept column for W-orthogonal centering, matching r4._wls_ss)
    n0_t = np.maximum(n0_a.sum(axis=0), 0.5)
    n1_t = np.maximum(n1_a.sum(axis=0), 0.5)
    w16 = 1.0 / (1.0 / n0_t + 1.0 / n1_t)
    w_mean = float(np.sum(w16 * eta_full16) / np.sum(w16))
    eta_c = eta_full16 - w_mean
    tss = max(float(np.sum(w16 * eta_c ** 2)), 1e-18)
    sw = np.sqrt(w16)

    def _wls_ssr(X_m: np.ndarray) -> float:
        D = np.hstack([np.ones((16, 1), dtype=np.float64), X_m])
        Dw = D * sw[:, None]
        yw = eta_c * sw
        b_hat, _, _, _ = np.linalg.lstsq(Dw, yw, rcond=None)
        return float(np.sum((Dw @ b_hat) ** 2))

    ssr_add = _wls_ssr(bases["add"])
    ssr_p1 = _wls_ssr(bases["p2"])
    ssr_p2 = _wls_ssr(bases["p3"])
    ssr_add_rce = _wls_ssr(bases["add_rce"])

    # Also compute (+1, +2) observed C>G / ref_other log-odds ratios per 16-cell (descriptive check)
    denom_g2 = max(g2_tot, 1e-12)
    denom_pw = max(g2_pw, 1e-12)
    return {
        "n_a": int(n0.sum()),
        "n_b": int(n1.sum()),
        "k_donors_active": int(np.sum(act)),
        "parity_ipf": parity_stats,
        "deviance_15df": {
            "G2_total": round(g2_tot, 2),
            "G2_pos1_marginal": round(g2_p1, 2),
            "G2_pos2_marginal": round(g2_p2, 2),
            "G2_add_6df": round(g2_add, 2),
            "G2_pos2_given_pos1": round(g2_p2_given_p1, 2),
            "G2_pos1_given_pos2": round(g2_p1_given_p2, 2),
            "G2_pairwise_9df": round(g2_pw, 2),
            "G2_rce_given_add": round(g2_rce_given_add, 2),
            "G2_rco_given_add": round(g2_rco_given_add, 2),
            "G2_rco_given_add_rce": round(g2_rco_given_add_rce, 2),
            "G2_rce_given_add_rco": round(g2_rce_given_add_rco, 2),
            "pct_add": round(100.0 * g2_add / denom_g2, 2),
            "pct_pw": round(100.0 * g2_pw / denom_g2, 2),
            "seq_pos1_pct": round(100.0 * g2_p1 / denom_g2, 2),
            "seq_pos2_given_pos1_pct": round(100.0 * g2_p2_given_p1 / denom_g2, 2),
            "seq_pos2_pct": round(100.0 * g2_p2 / denom_g2, 2),
            "seq_pos1_given_pos2_pct": round(100.0 * g2_p1_given_p2 / denom_g2, 2),
            "pct_rce_of_pw_cond": round(100.0 * g2_rce_given_add_rco / denom_pw, 2),
            "pct_rco_of_pw_cond": round(100.0 * g2_rco_given_add_rce / denom_pw, 2),
            "pct_rce_of_pw_seq": round(100.0 * g2_rce_given_add / denom_pw, 2),
            "pct_rco_of_pw_seq": round(100.0 * g2_rco_given_add_rce / denom_pw, 2),
        },
        "wls_r2": {
            "pct_add": round(100.0 * ssr_add / tss, 2),
            "pct_pw": round(100.0 * max(0.0, tss - ssr_add) / tss, 2),
            "seq_pos1_pct": round(100.0 * ssr_p1 / tss, 2),
            "seq_pos2_given_pos1_pct": round(100.0 * max(0.0, ssr_add - ssr_p1) / tss, 2),
            "seq_pos2_pct": round(100.0 * ssr_p2 / tss, 2),
            "seq_pos1_given_pos2_pct": round(100.0 * max(0.0, ssr_add - ssr_p2) / tss, 2),
            "pct_rco_cond_of_tot": round(100.0 * max(0.0, tss - ssr_add_rce) / tss, 2),
        },
    }


# ---------------------------------------------------------------------------
# Block 2: Exact Sequential (Type-I) (+2,+3) Deviance & WLS R^2 Shares
# ---------------------------------------------------------------------------

def extract_sequential_p2_p3(r4_cohort: dict) -> dict:
    """Compute exact sequential Type-I shares (+2 first -> +3|+2 -> pw; and +3 -> +2|+3 -> pw)."""
    b2 = r4_cohort["block2_marginal_vs_pairwise_decomposition"]["p2_p3"]
    out = {}
    for cname in ("SBS13_CG_vs_CA", "SBS13_CG_vs_SBS2_CT"):
        d = b2[cname]
        dev = d["deviance_G2_decomposition"]
        r2d = d["weighted_logOR_R2_decomposition"]
        g_tot = max(float(dev["G2_total_15df"]), 1e-12)
        g_p2 = float(dev["G2_p2_marginal_3df"])
        g_p3 = float(dev["G2_p3_marginal_3df"])
        g_add = float(dev["G2_additive_p2_plus_p3_6df"])
        g_pw = float(dev["G2_pairwise_residual_9df"])
        r2_add = float(r2d["R2_additive_p2_plus_p3_pct"])
        r2_p2 = float(r2d["R2_p2_marginal_pct"])
        r2_p3 = float(r2d["R2_p3_marginal_pct"])
        r2_pw = float(r2d["R2_pairwise_residual_pct"])
        out[cname] = {
            "G2_total_15df": round(g_tot, 2),
            "G2_seq_order_p2_then_p3": {
                "p2_pct": round(100.0 * g_p2 / g_tot, 2),
                "p3_given_p2_pct": round(100.0 * max(0.0, g_add - g_p2) / g_tot, 2),
                "add_total_pct": round(100.0 * g_add / g_tot, 2),
                "pairwise_pct": round(100.0 * g_pw / g_tot, 2),
            },
            "G2_seq_order_p3_then_p2": {
                "p3_pct": round(100.0 * g_p3 / g_tot, 2),
                "p2_given_p3_pct": round(100.0 * max(0.0, g_add - g_p3) / g_tot, 2),
                "add_total_pct": round(100.0 * g_add / g_tot, 2),
                "pairwise_pct": round(100.0 * g_pw / g_tot, 2),
            },
            "R2_seq_order_p2_then_p3": {
                "p2_pct": round(r2_p2, 2),
                "p3_given_p2_pct": round(max(0.0, r2_add - r2_p2), 2),
                "add_total_pct": round(r2_add, 2),
                "pairwise_pct": round(r2_pw, 2),
            },
            "R2_seq_order_p3_then_p2": {
                "p3_pct": round(r2_p3, 2),
                "p2_given_p3_pct": round(max(0.0, r2_add - r2_p3), 2),
                "add_total_pct": round(r2_add, 2),
                "pairwise_pct": round(r2_pw, 2),
            },
        }
    return out


# ---------------------------------------------------------------------------
# Block 3: Yeast (Puzon 2026) +2/+3 Odds Ratios
# ---------------------------------------------------------------------------

def run_yeast_puzon_block(bases: Dict[str, np.ndarray]) -> dict:
    """Evaluate +2/+3 MH ORs and (+1,+2) parity inside Puzon et al. (2026) yeast clones."""
    import zipfile
    t0 = time.time()
    sac = p3e.load_saccer3()
    with zipfile.ZipFile(p3e.PUZON_ZIP) as zo:
        xb = zo.read("pnas.2609794123.sd03.xlsx")
    rows = p3e.read_xlsx_sheet_rows(xb, 1)
    hdr = {col: i for i, col in enumerate(rows[0])}
    i_ch, i_st, i_ctx, i_mut, i_mt, i_samp, i_cid = (
        hdr["CHROM"], hdr["START"], hdr["CONTEXT"], hdr["MUTATION"], hdr["MUT_TYPE"], hdr["SAMPLE"], hdr["COMPLEX_ID"]
    )
    parsed_by_ch: Dict[str, list] = defaultdict(list)
    samp_names: Dict[str, int] = {}
    samp_list: List[dict] = []
    for r in rows[1:]:
        if len(r) <= i_cid or r[i_mt] != "SNV" or ">" not in r[i_mut]:
            continue
        ref, alt = r[i_mut].split(">")
        if ref not in p3e.BASE_MAP or alt not in p3e.BASE_MAP or ref == alt:
            continue
        ch = r[i_ch]
        if ch not in sac:
            continue
        pos0 = int(float(r[i_st]))
        seq = sac[ch]
        if pos0 < 10 or pos0 >= len(seq) - 10:
            continue
        if seq[pos0] != p3e.BASE_MAP[ref]:
            continue
        c21_exp = p3e.LUT_UPPER[np.frombuffer(r[i_ctx].upper()[40:61].encode("ascii"), dtype=np.uint8)]
        if not np.array_equal(seq[pos0 - 10 : pos0 + 11], c21_exp):
            continue
        samp = r[i_samp]
        sidx = samp_names.get(samp)
        if sidx is None:
            sidx = len(samp_list)
            samp_names[samp] = sidx
            samp_list.append({"sample": samp, "geno": samp.split("_")[0]})
        parsed_by_ch[ch].append((pos0, sidx, p3e.BASE_MAP[ref], p3e.BASE_MAP[alt]))

    w20_l, tri_l, cls6_l, cln_l, geno_l, tcn_l = [], [], [], [], [], []
    for ch, lst in parsed_by_ch.items():
        seq = sac[ch]
        a = np.array(lst, dtype=np.int32)
        pos, sid, ri, ai = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
        w20_r, cls6_r, tri_r, _ = p3e.extract_oriented_windows(seq, pos, ri, ai)
        idx_f = p3e.dedup_and_mindist_mask(pos, sid, ai, min_dist=10)
        if len(idx_f) == 0:
            continue
        w20_l.append(w20_r[idx_f])
        tri_l.append(tri_r[idx_f])
        cls6_l.append(cls6_r[idx_f])
        cln_l.extend(samp_list[int(s)]["sample"] for s in sid[idx_f])
        geno_l.extend(samp_list[int(s)]["geno"] for s in sid[idx_f])
        tcn_l.append(w20_r[idx_f, p3e.OFF_IDX_20[-1]] == 3)

    arr20 = np.vstack(w20_l)
    tri = np.concatenate(tri_l)
    cls6 = np.concatenate(cls6_l)
    cln = np.array(cln_l, dtype=object)
    geno = np.array(geno_l, dtype=object)
    is_tcn = np.concatenate(tcn_l)
    assert len(arr20) > 95_000

    is_mph1 = (geno == "mph1") & is_tcn
    is_wt = (geno == "wild-type") & is_tcn
    is_ung1 = (geno == "ung1") & is_tcn

    m_ct = cls6 == 0
    m_cg = cls6 == 1
    m_ca = cls6 == 2

    tcn_sub = {}
    for bi, ch_b in enumerate("ACGT"):
        m_sub = is_mph1 & (arr20[:, v03.OFF_IDX_20[1]] == bi)
        tcn_sub[f"TC{ch_b}"] = {
            "CG_vs_CA": eval_pos_ors_within_clusters(arr20, tri, cln, m_sub & m_ca, m_sub & m_cg, off=2),
            "CG_vs_CT": eval_pos_ors_within_clusters(arr20, tri, cln, m_sub & m_ct, m_sub & m_cg, off=2),
        }

    m_mcg = is_mph1 & m_cg
    m_mct = is_mph1 & m_ct
    m_wct = is_wt & m_ct
    m_uct = is_ung1 & m_ct

    print(f"[Yeast Puzon] Evaluated {len(arr20):,} filtered SNVs ({time.time()-t0:.1f}s)", flush=True)
    return {
        "n_filtered_snvs": int(len(arr20)),
        "mph1_pos2": {
            "CG_vs_CA": eval_pos_ors_within_clusters(arr20, tri, cln, is_mph1 & m_ca, is_mph1 & m_cg, off=2),
            "CG_vs_CT": eval_pos_ors_within_clusters(arr20, tri, cln, is_mph1 & m_ct, is_mph1 & m_cg, off=2),
            "CA_vs_CT": eval_pos_ors_within_clusters(arr20, tri, cln, is_mph1 & m_ct, is_mph1 & m_ca, off=2),
        },
        "mph1_pos3": {
            "CG_vs_CA": eval_pos_ors_within_clusters(arr20, tri, cln, is_mph1 & m_ca, is_mph1 & m_cg, off=3),
            "CG_vs_CT": eval_pos_ors_within_clusters(arr20, tri, cln, is_mph1 & m_ct, is_mph1 & m_cg, off=3),
        },
        "mph1_per_TCN_pos2": tcn_sub,
        "mph1_p1_p2_parity": {
            "CG_vs_CA": eval_p1_p2_parity_and_deviance(arr20, cln, is_mph1 & m_ca, is_mph1 & m_cg, bases),
            "CG_vs_CT": eval_p1_p2_parity_and_deviance(arr20, cln, is_mph1 & m_ct, is_mph1 & m_cg, bases),
        },
        "wt_pos2": {
            "CG_vs_CT": eval_pos_ors_within_clusters(arr20, tri, cln, is_wt & m_ct, is_wt & m_cg, off=2),
            "CG_vs_CA": eval_pos_ors_within_clusters(arr20, tri, cln, is_wt & m_ca, is_wt & m_cg, off=2),
        },
        "cross_arm_mph1_CG_vs_ung1_CT_pos2": eval_cross_arm_pos_ors(
            arr20[m_uct], tri[m_uct], cln[m_uct], arr20[m_mcg], tri[m_mcg], cln[m_mcg], off=2
        ),
        "excision_control_mph1_CT_vs_ung1_CT_pos2": eval_cross_arm_pos_ors(
            arr20[m_uct], tri[m_uct], cln[m_uct], arr20[m_mct], tri[m_mct], cln[m_mct], off=2
        ),
        "excision_control_WT_CT_vs_ung1_CT_pos2": eval_cross_arm_pos_ors(
            arr20[m_uct], tri[m_uct], cln[m_uct], arr20[m_wct], tri[m_wct], cln[m_wct], off=2
        ),
    }


# ---------------------------------------------------------------------------
# Block 4: Petljak et al. (2022) Single-Enzyme & Knockout Clones +2 ORs
# ---------------------------------------------------------------------------

def run_petljak_block() -> dict:
    """Compute clone x tri +2/+3 MH ORs across A3B_KO (A3A-only), A3A_KO (A3B-only), WT, REV1_KO, UNG2_KO."""
    t0 = time.time()
    clone_meta = pet.parse_table_s1(pet.TABLE_S1_XLSX)
    data = pet.load_petljak_snvs_with_hg19(clone_meta)
    # Extract 20-col window [-10..-1, +1..+10] matching v03.OFF_IDX_20 exactly!
    cols20 = list(range(5, 15)) + list(range(15, 25))
    arr20 = data["arr30"][:, cols20]
    tri = data["tri"]
    cln = data["clone"]
    exp = data["exp"]
    mut = data["mut"]
    is_tcn = (mut < 3) & (arr20[:, v03.OFF_IDX_20[-1]] == 3)
    is_ct, is_cg, is_ca = (mut == 0), (mut == 1), (mut == 2)

    out = {"genotypes": {}}
    for geno in ["WT", "A3B_KO", "A3A_KO", "SMUG_KO", "REV1_KO", "UNG2_KO", "UNG-GFP", "A3A_A3B_KO"]:
        mg = (exp == geno) & is_tcn
        n_ct, n_cg, n_ca = int(np.sum(mg & is_ct)), int(np.sum(mg & is_cg)), int(np.sum(mg & is_ca))
        n_tot = n_ct + n_cg + n_ca
        g_res = {
            "cell_lines": sorted(set(data["cline"][mg].tolist())),
            "n_clones": int(len(set(cln[mg].tolist()))),
            "n_tcn_total": n_tot,
            "n_CT": n_ct,
            "n_CG": n_cg,
            "n_CA": n_ca,
            "frac_CG": round(n_cg / max(n_tot, 1), 4),
            "frac_CA": round(n_ca / max(n_tot, 1), 4),
            "frac_CT": round(n_ct / max(n_tot, 1), 4),
            "pos2_CG_vs_CT": eval_pos_ors_within_clusters(arr20, tri, cln, mg & is_ct, mg & is_cg, off=2),
            "pos2_CG_vs_CA": eval_pos_ors_within_clusters(arr20, tri, cln, mg & is_ca, mg & is_cg, off=2),
            "pos3_CG_vs_CT": eval_pos_ors_within_clusters(arr20, tri, cln, mg & is_ct, mg & is_cg, off=3),
            "pos2_CG_vs_CT_repeat_masked": eval_pos_ors_within_clusters(
                arr20, tri, cln, mg & is_ct & data["upper"], mg & is_cg & data["upper"], off=2
            ),
        }
        out["genotypes"][geno] = g_res

    # REV1_KO detailed C>G vs isogenic WT rates in matching cell lines
    rev1_clines = sorted(set(data["cline"][(exp == "REV1_KO") & is_tcn].tolist()))
    m_rev = (exp == "REV1_KO") & is_tcn & np.isin(data["cline"], rev1_clines)
    m_wt_iso = (exp == "WT") & is_tcn & np.isin(data["cline"], rev1_clines)
    per_line_rev1 = {}
    for cl in rev1_clines:
        mr = (exp == "REV1_KO") & is_tcn & (data["cline"] == cl)
        mw = (exp == "WT") & is_tcn & (data["cline"] == cl)
        per_line_rev1[cl] = {
            "WT": {
                "n_clones": int(len(set(cln[mw].tolist()))),
                "CT": int(np.sum(mw & is_ct)),
                "CG": int(np.sum(mw & is_cg)),
                "CA": int(np.sum(mw & is_ca)),
                "frac_CG": round(float(np.mean(is_cg[mw])), 4) if np.any(mw) else None,
            },
            "REV1_KO": {
                "n_clones": int(len(set(cln[mr].tolist()))),
                "CT": int(np.sum(mr & is_ct)),
                "CG": int(np.sum(mr & is_cg)),
                "CA": int(np.sum(mr & is_ca)),
                "frac_CG": round(float(np.mean(is_cg[mr])), 4) if np.any(mr) else None,
            },
        }

    # UNG2_KO +2 distribution vs isogenic WT C>T
    ung2_clines = sorted(set(data["cline"][(exp == "UNG2_KO") & is_tcn].tolist()))
    m_u2 = (exp == "UNG2_KO") & is_tcn & np.isin(data["cline"], ung2_clines)
    m_wt_u2 = (exp == "WT") & is_tcn & np.isin(data["cline"], ung2_clines)
    tri_cl = data["cline_id"].astype(np.int64) * 16 + tri.astype(np.int64)
    # Pooled A3B_KO + WT + SMUG_KO (all REV1-intact APOBEC-active clones)
    m_intact = np.isin(exp, ["WT", "A3B_KO", "SMUG_KO"]) & is_tcn

    out["REV1_KO_isogenic_detail"] = {
        "matching_cell_lines": rev1_clines,
        "pooled_isogenic_WT": {
            "n_tcn": int(np.sum(m_wt_iso)),
            "frac_CG": round(float(np.mean(is_cg[m_wt_iso])), 4),
            "frac_CA": round(float(np.mean(is_ca[m_wt_iso])), 4),
            "frac_CT": round(float(np.mean(is_ct[m_wt_iso])), 4),
            "pos2_CG_vs_CT": eval_pos_ors_within_clusters(arr20, tri, cln, m_wt_iso & is_ct, m_wt_iso & is_cg, off=2),
        },
        "pooled_REV1_KO": {
            "n_tcn": int(np.sum(m_rev)),
            "frac_CG": round(float(np.mean(is_cg[m_rev])), 4),
            "frac_CA": round(float(np.mean(is_ca[m_rev])), 4),
            "frac_CT": round(float(np.mean(is_ct[m_rev])), 4),
            "pos2_CG_vs_CT": eval_pos_ors_within_clusters(arr20, tri, cln, m_rev & is_ct, m_rev & is_cg, off=2),
        },
        "per_cell_line": per_line_rev1,
    }
    out["UNG2_KO_vs_isogenic_WT_CT_pos2"] = eval_cross_arm_pos_ors(
        arr20[m_wt_u2 & is_ct], tri_cl[m_wt_u2 & is_ct], cln[m_wt_u2 & is_ct],
        arr20[m_u2], tri_cl[m_u2], cln[m_u2],
        off=2,
    )
    out["REV1_intact_pooled_pos2"] = {
        "CG_vs_CT": eval_pos_ors_within_clusters(arr20, tri, cln, m_intact & is_ct, m_intact & is_cg, off=2),
        "CG_vs_CA": eval_pos_ors_within_clusters(arr20, tri, cln, m_intact & is_ca, m_intact & is_cg, off=2),
    }
    print(f"[Petljak 2022] Evaluated ({time.time()-t0:.1f}s)", flush=True)
    return out


# ---------------------------------------------------------------------------
# Block 5: Normal Human Epithelium (Wang 2023 & Lawson 2020) +2 ORs
# ---------------------------------------------------------------------------

def run_normal_epithelium_block() -> dict:
    """Stream hg19 matching p3c_normal_tissue_confirmatory to evaluate +2/+3 MH ORs on Wang & Lawson."""
    from scipy.optimize import nnls
    t0 = time.time()
    bio_sigs, ch_to_idx, W_bio = p3c.load_cosmic_v3_bio(p3c.COSMIC_V3_TXT)
    luts = p3c.build_base_luts(ch_to_idx)
    somameta = p3c.parse_somamutdb_meta(p3c.SOMAMUTDB_META)
    idx_s2, idx_s13 = bio_sigs.index("SBS2"), bio_sigs.index("SBS13")

    wang_s, wang_r = p3c.parse_wang2023_normal()
    law_s, law_r = p3c.parse_somamutdb_tar(p3c.SOMAMUTDB_16_TGZ, "16", somameta, allowed_chroms=p3c.VALID_CHROMS_X)
    raw_map = {"Wang_2023_small_intestine": (wang_s, wang_r), "Lawson_2020_bladder": (law_s, law_r)}

    donor_maps: Dict[str, Tuple[List[str], np.ndarray]] = {}
    c96: Dict[str, np.ndarray] = {}
    kept: Dict[str, Dict[str, tuple]] = {k: {} for k in raw_map}
    for cname, (samps, _) in raw_map.items():
        d_names = sorted({s["donor"] for s in samps})
        d_to_i = {d: i for i, d in enumerate(d_names)}
        donor_maps[cname] = (d_names, np.array([d_to_i[s["donor"]] for s in samps], dtype=np.int32))
        c96[cname] = np.zeros((len(samps), 96), dtype=np.float64)

    for ch, arr in p3c.iter_hg19_chroms(p3c.VALID_CHROMS_X):
        v21, _ = p3c.compute_valid_half_and_gc51(arr, need_gc51=False)
        L = len(arr)
        for cname, (_, recs_d) in raw_map.items():
            lst = recs_d.get(ch)
            if not lst:
                continue
            a = np.array(lst, dtype=np.int32)
            pos, sid, ri, ai = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
            in_b = (pos >= 10) & (pos < L - 10)
            pos, sid, ri, ai = pos[in_b], sid[in_b], ri[in_b], ai[in_b]
            if len(pos) == 0:
                continue
            b0 = arr[pos]
            ok_v = (b0 < 4) & v21[pos]
            pos, sid, ri, ai, b0 = pos[ok_v], sid[ok_v], ri[ok_v], ai[ok_v], b0[ok_v]
            rok = b0 == ri
            pos, sid, ri, ai = pos[rok], sid[rok], ri[rok], ai[rok]
            if len(pos) == 0:
                continue
            bl, br = arr[pos - 1], arr[pos + 1]
            ch96 = luts["ch96"][ri, ai, bl, br]
            cls6 = luts["cls6"][ri, ai, bl, br]
            tri16 = luts["tri16"][ri, ai, bl, br]
            ric = luts["ric"][ri, ai, bl, br]
            tcw = luts["tcw"][ri, ai, bl, br]
            s_mask = p3c._sample_dedup_and_mindist(pos, sid, ai, min_dist=10)
            np.add.at(c96[cname], (sid[s_mask], ch96[s_mask]), 1.0)
            kept[cname][ch] = (pos, sid, ai, cls6, tri16, ric, tcw)

    active_masks: Dict[str, np.ndarray] = {}
    for cname, (samps, _) in raw_map.items():
        if cname == "Wang_2023_small_intestine":
            active_masks[cname] = np.array([s["apobec_pos"] for s in samps], dtype=bool)
        else:
            ap = np.zeros(len(samps), dtype=bool)
            for si in range(len(samps)):
                c = c96[cname][si]
                if c.sum() < 50:
                    continue
                e, _ = nnls(W_bio, c)
                recon = W_bio @ e
                den = float(np.linalg.norm(recon) * np.linalg.norm(c))
                if den > 0 and float((recon @ c) / den) >= 0.70 and float(e[idx_s2] + e[idx_s13]) >= 50.0:
                    ap[si] = True
            active_masks[cname] = ap

    bkt = {k: {"donor": [], "mc": [], "tri": [], "w20": []} for k in raw_map}
    for ch, arr in p3c.iter_hg19_chroms(p3c.VALID_CHROMS_X):
        for cname in raw_map:
            if ch not in kept[cname]:
                continue
            pos, sid, ai, cls6, tri16, ric, tcw = kept[cname][ch]
            d_names, s_to_d = donor_maps[cname]
            didx = s_to_d[sid]
            m_act = active_masks[cname][sid] & tcw & (cls6 >= 0) & (cls6 < 3)
            if not np.any(m_act):
                continue
            sub_i = np.flatnonzero(m_act)
            sel = sub_i[p3c._donor_dedup_arrays(pos[sub_i], didx[sub_i], ai[sub_i], score=None, min_dist=10)]
            if len(sel) == 0:
                continue
            w20 = arr[pos[sel][:, None] + p3c.OFFS_REL[None, :]]
            neg = ~ric[sel]
            if np.any(neg):
                w20[neg] = p3c.COMP_LUT[w20[neg, ::-1]]
            bkt[cname]["donor"].extend(d_names[d] for d in didx[sel])
            bkt[cname]["mc"].append(cls6[sel])
            bkt[cname]["tri"].append(w20[:, 9].astype(np.int32) * 4 + w20[:, 10].astype(np.int32))
            bkt[cname]["w20"].append(w20)

    out = {}
    for cname, b in bkt.items():
        w20 = np.vstack(b["w20"])
        tri = np.concatenate(b["tri"])
        mc = np.concatenate(b["mc"])
        don = np.array(b["donor"], dtype=object)
        out[cname] = {
            "n_tcw_snvs": int(len(w20)),
            "n_donors": int(len(set(don.tolist()))),
            "pos2_CG_vs_CA": eval_pos_ors_within_clusters(w20, tri, don, mc == 2, mc == 1, off=2),
            "pos2_CG_vs_CT": eval_pos_ors_within_clusters(w20, tri, don, mc == 0, mc == 1, off=2),
            "pos2_CA_vs_CT": eval_pos_ors_within_clusters(w20, tri, don, mc == 0, mc == 2, off=2),
        }
    print(f"[Normal Epithelium] Evaluated ({time.time()-t0:.1f}s)", flush=True)
    return out


# ---------------------------------------------------------------------------
# Block 6 & 7: High-Purity, Confounders, & Tumour Types on +2 A/T OR Scale
# ---------------------------------------------------------------------------

def eval_tumour_type_pos2_ors(c_data: dict) -> dict:
    """Compute per-organ-group +2 A/T MH OR and Cochran's Q / I^2 across organs with K_inf >= 3."""
    arr20 = c_data["arr20"]
    tri_arr = c_data["tri_arr"]
    donor_arr = c_data["donor_arr"]
    organ_arr = c_data["organ_arr"]
    m_ct, m_cg, m_ca = c_data["m_ct"], c_data["m_cg"], c_data["m_ca"]

    organs = sorted(set(str(x) for x in organ_arr))
    out = {}
    for cname, m_a, m_b in (("SBS13_CG_vs_CA", m_ca, m_cg), ("SBS13_CG_vs_SBS2_CT", m_ct, m_cg)):
        by_org = {}
        q_entries = []
        for org in organs:
            mo = organ_arr == org
            if not np.any(mo & (m_a | m_b)):
                continue
            r = eval_pos_ors_within_clusters(arr20, tri_arr, donor_arr, m_a & mo, m_b & mo, off=2)
            a_t = r["A_vs_T"]
            k_inf = int(a_t.get("k_inf", 0))
            by_org[org] = {
                "k_inf": k_inf,
                "n_a": r["n_a"],
                "n_b": r["n_b"],
                "A_vs_T": a_t,
                "pos2_A_vs_other": r["base_vs_other"].get("A"),
            }
            if k_inf >= 3 and a_t.get("log_or") is not None and a_t.get("se_cons") is not None:
                q_entries.append({
                    "label": org,
                    "K_inf": k_inf,
                    "gamma": float(a_t["log_or"]),
                    "se": float(a_t["se_cons"]),
                })
        # Compute inverse-variance Cochran's Q directly on log-ORs
        if len(q_entries) >= 2:
            ws = np.array([1.0 / max(float(e["se"]) ** 2, 1e-18) for e in q_entries], dtype=np.float64)
            gs = np.array([float(e["gamma"]) for e in q_entries], dtype=np.float64)
            w_sum = float(np.sum(ws))
            pooled_fe = float(np.sum(ws * gs) / w_sum)
            q_val = float(np.sum(ws * (gs - pooled_fe) ** 2))
            df_q = len(q_entries) - 1
            p_het = float(chi2.sf(q_val, df_q))
            i2 = max(0.0, (q_val - df_q) / q_val) * 100.0 if q_val > 0 else 0.0
            q_clean = {
                "n_groups": len(q_entries),
                "groups": [e["label"] for e in q_entries],
                "pooled_log_or": round(pooled_fe, 4),
                "pooled_or": round(math.exp(pooled_fe), 4),
                "Q": round(q_val, 3),
                "df": df_q,
                "p_het": float(f"{p_het:.3e}"),
                "I2_pct": round(i2, 1),
            }
        else:
            q_clean = {"n_groups": len(q_entries), "Q": None, "df": 0, "p_het": None, "I2_pct": None}
        out[cname] = {"by_organ": by_org, "cochrans_q": q_clean}
    return out


# ---------------------------------------------------------------------------
# Synthetic Self-Test
# ---------------------------------------------------------------------------

def run_synthetic_demo() -> None:
    rng = np.random.default_rng(20261211)
    K_d = 24
    N_per = 1500
    N = K_d * N_per
    donor_arr = np.repeat(np.arange(K_d, dtype=np.int32), N_per)
    tri_arr = rng.integers(0, 16, size=N, dtype=np.int32)
    arr20 = rng.integers(0, 4, size=(N, 20), dtype=np.uint8)
    # TCN at -1 (idx 9 = 3)
    arr20[:, 9] = 3
    arr20[:, 10] = tri_arr % 4
    p_cg = np.where(arr20[:, v03.OFF_IDX_20[2]] == 0, 0.72, np.where(arr20[:, v03.OFF_IDX_20[2]] == 3, 0.25, 0.45))
    y_cg = rng.random(N) < p_cg
    m_cg = y_cg
    m_ca = ~y_cg
    m_ct = rng.random(N) < 0.0  # subset check

    res_p12 = eval_p1_p2_parity_and_deviance(arr20, donor_arr, m_ca, m_cg, r4._build_nested_bases())
    res_p2 = eval_pos_ors_within_clusters(arr20, tri_arr, donor_arr, m_ca, m_cg, off=2)
    or_at = res_p2["A_vs_T"]["or_mh"]
    assert or_at is not None and or_at > 5.0
    m_c0 = rng.random(N) < 0.5
    diff_res = eval_pos_ors_diff_two_conditions(arr20, tri_arr, donor_arr, m_ca, m_cg, ~m_c0, m_c0, off=2)
    assert diff_res["cond1_minus_cond0"]["ci95_delta_log_or"] is not None
    # Cross-arm test
    m1, m2 = m_cg & (donor_arr < 12), m_ca & (donor_arr >= 12)
    ca_res = eval_cross_arm_pos_ors(arr20[m2], tri_arr[m2], donor_arr[m2], arr20[m1], tri_arr[m1], donor_arr[m1], off=2)
    assert ca_res["A_vs_T"]["or_mh"] > 5.0
    print(f"[Synthetic Demo] PASS: +2 A/T OR={or_at:.3f}, (+1,+2) G2_tot={res_p12['deviance_15df']['G2_total']}, "
          f"null diff={diff_res['cond1_minus_cond0']['delta_log_or']:+.3f}, cross-arm OR={ca_res['A_vs_T']['or_mh']:.3f}")


# ---------------------------------------------------------------------------
# Main Pipeline
# ---------------------------------------------------------------------------

def main() -> int:
    parser = argparse.ArgumentParser(description="Round-5 headline validation on +2 OR scale & (+1,+2) parity.")
    parser.add_argument("--synthetic-demo", action="store_true", help="Run fast synthetic self-check and exit.")
    args = parser.parse_args()
    if args.synthetic_demo:
        run_synthetic_demo()
        return 0

    t0 = time.time()
    bases = r4._build_nested_bases()
    out: dict = {"generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}

    # 1. Load R4 JSON to extract exact sequential (Type-I) (+2,+3) deviance shares (Block 2)
    r4_json = json.loads((ROOT / "results" / "p3_posthoc_r4_marginal_and_mirror.json").read_text())
    out["block2_sequential_p2_p3_deviance"] = {
        cname: extract_sequential_p2_p3(r4_json["cohorts"][cname])
        for cname in ("PCAWG_val_dev", "nonPCAWG_WGS", "POG570_WGS", "combined_nonPCAWG_plus_POG570")
    }

    # 2. Load somatic cohorts cleanly (PCAWG_val_dev, nonPCAWG_WGS, POG570_WGS)
    c_pcawg_val = r3.load_pcawg_split("validation")
    chroms19, v21_19 = v04._load_hg19_chroms_and_v21()
    c_ext = r3.load_nonpcawg_split(chroms19, v21_19)
    # Also fetch chr_l / pos_arr / ref_is_C for external tumours via post1 loader (verified exact parity)
    c_ext_coords = post1.load_nonpcawg_apobec_arrays(chroms19, v21_19)
    assert len(c_ext_coords["arr20"]) == len(c_ext["arr20"]) and np.array_equal(c_ext_coords["arr20"], c_ext["arr20"])
    c_pog = r3.load_pog570_split()
    c_pog_coords = post1.load_pog570_apobec_arrays()
    assert len(c_pog_coords["arr20"]) == len(c_pog["arr20"]) and np.array_equal(c_pog_coords["arr20"], c_pog["arr20"])

    # Build combined independent external + POG570 arrays (offset donor IDs identically to r3)
    ext_d_str = np.array([f"EXT_{d}" for d in c_ext["donor_arr"]], dtype=object)
    pog_d_str = np.array([f"POG_{d}" for d in c_pog["donor_arr"]], dtype=object)
    c_comb = {
        "cohort": "combined_nonPCAWG_plus_POG570",
        "arr20": np.vstack([c_ext["arr20"], c_pog["arr20"]]),
        "tri_arr": np.concatenate([c_ext["tri_arr"], c_pog["tri_arr"]]),
        "donor_arr": np.concatenate([ext_d_str, pog_d_str]),
        "post_arr": np.concatenate([c_ext["post_arr"], c_pog["post_arr"]]),
        "m_ct": np.concatenate([c_ext["m_ct"], c_pog["m_ct"]]),
        "m_cg": np.concatenate([c_ext["m_cg"], c_pog["m_cg"]]),
        "m_ca": np.concatenate([c_ext["m_ca"], c_pog["m_ca"]]),
        "organ_arr": np.concatenate([c_ext["organ_arr"], c_pog["organ_arr"]]),
    }

    # Block 1: (+1, +2) parity split across somatic cohorts
    p1_p2 = {}
    for cname, c_d in (
        ("PCAWG_val_dev", c_pcawg_val),
        ("nonPCAWG_WGS", c_ext),
        ("POG570_WGS", c_pog),
        ("combined_nonPCAWG_plus_POG570", c_comb),
    ):
        p1_p2[cname] = {
            "SBS13_CG_vs_CA": eval_p1_p2_parity_and_deviance(c_d["arr20"], c_d["donor_arr"], c_d["m_ca"], c_d["m_cg"], bases),
            "SBS13_CG_vs_SBS2_CT": eval_p1_p2_parity_and_deviance(c_d["arr20"], c_d["donor_arr"], c_d["m_ct"], c_d["m_cg"], bases),
        }

    # Block 7: Tumour-type +2 A/T MH OR & Cochran's Q
    out["block7_tumour_type_plus2_ors"] = {
        cname: eval_tumour_type_pos2_ors(c_d)
        for cname, c_d in (
            ("PCAWG_val_dev", c_pcawg_val),
            ("nonPCAWG_WGS", c_ext),
            ("POG570_WGS", c_pog),
            ("combined_nonPCAWG_plus_POG570", c_comb),
        )
    }

    # Block 6: High-purity P >= 0.95 & confounders on +2 A/T OR scale
    hg19_ivs = post1.load_gene_strand_intervals(post1.HG19_GTF_GZ, set(v04.VALID_CHROMS))

    def _confounders_pos2(c_d: dict, c_coords: Optional[dict], rfd_key: str) -> dict:
        arr20 = c_d["arr20"]
        tri = c_d["tri_arr"]
        don = c_d["donor_arr"]
        m_ct, m_cg, m_ca = c_d["m_ct"], c_d["m_cg"], c_d["m_ca"]
        m_p95 = c_d["post_arr"] >= 0.95
        res = {
            "purity_Pge095": {
                "SBS13_CG_vs_CA": eval_pos_ors_within_clusters(arr20, tri, don, m_ca & m_p95, m_cg & m_p95, off=2),
                "SBS13_CG_vs_SBS2_CT": eval_pos_ors_within_clusters(arr20, tri, don, m_ct & m_p95, m_cg & m_p95, off=2),
            }
        }
        if rfd_key in c_d.get("rfd_const_or_hela", {}):
            lag_m, lead_m = c_d["rfd_const_or_hela"][rfd_key]
            res["replication_strand_lag_vs_lead"] = {
                "SBS13_CG_vs_CA": eval_pos_ors_diff_two_conditions(arr20, tri, don, m_ca, m_cg, lead_m, lag_m, off=2),
                "SBS13_CG_vs_SBS2_CT": eval_pos_ors_diff_two_conditions(arr20, tri, don, m_ct, m_cg, lead_m, lag_m, off=2),
            }
        if c_coords is not None:
            tcr = post1.assign_transcription_strands(c_coords["chr_l"], c_coords["pos_arr"], c_coords["ref_is_C"], hg19_ivs)
            res["transcription_strand_TS_vs_NTS"] = {
                "SBS13_CG_vs_CA": eval_pos_ors_diff_two_conditions(arr20, tri, don, m_ca, m_cg, tcr["nts"], tcr["ts"], off=2),
                "SBS13_CG_vs_SBS2_CT": eval_pos_ors_diff_two_conditions(arr20, tri, don, m_ct, m_cg, tcr["nts"], tcr["ts"], off=2),
            }
            d_nn, n_10kb = r2.compute_donor_nearest_distances(don, c_coords["chr_l"], c_coords["pos_arr"])
            res["clustering_le2kb_vs_gt20kb"] = {
                "SBS13_CG_vs_CA": eval_pos_ors_diff_two_conditions(arr20, tri, don, m_ca, m_cg, d_nn > 20_000, d_nn <= 2_000, off=2),
                "SBS13_CG_vs_SBS2_CT": eval_pos_ors_diff_two_conditions(arr20, tri, don, m_ct, m_cg, d_nn > 20_000, d_nn <= 2_000, off=2),
            }
            res["clustering_le10kb_vs_gt10kb"] = {
                "SBS13_CG_vs_CA": eval_pos_ors_diff_two_conditions(arr20, tri, don, m_ca, m_cg, d_nn > 10_000, d_nn <= 10_000, off=2),
                "SBS13_CG_vs_SBS2_CT": eval_pos_ors_diff_two_conditions(arr20, tri, don, m_ct, m_cg, d_nn > 10_000, d_nn <= 10_000, off=2),
            }
            kat = (d_nn <= 1_000) & (n_10kb >= 2)
            res["clustering_kataegis_vs_gt20kb"] = {
                "SBS13_CG_vs_CA": eval_pos_ors_diff_two_conditions(arr20, tri, don, m_ca, m_cg, d_nn > 20_000, kat, off=2),
                "SBS13_CG_vs_SBS2_CT": eval_pos_ors_diff_two_conditions(arr20, tri, don, m_ct, m_cg, d_nn > 20_000, kat, off=2),
            }
        w11_ap = np.concatenate([arr20[:, 5:10], np.ones((len(arr20), 1), dtype=np.uint8), arr20[:, 10:15]], axis=1)
        no_hp = r2._no_homopolymer_mask_w(w11_ap, min_run=4)
        res["homopolymer_ge4bp_excluded"] = {
            "frac_excluded": round(float(np.mean(~no_hp)), 4),
            "SBS13_CG_vs_CA": eval_pos_ors_within_clusters(arr20, tri, don, m_ca & no_hp, m_cg & no_hp, off=2),
            "SBS13_CG_vs_SBS2_CT": eval_pos_ors_within_clusters(arr20, tri, don, m_ct & no_hp, m_cg & no_hp, off=2),
        }
        return res

    # Combined mask across PCAWG+Ext/POG confounders where available
    blk6 = {
        "PCAWG_val_dev": _confounders_pos2(c_pcawg_val, None, "HeLa_S3"),
        "nonPCAWG_WGS": _confounders_pos2(c_ext, c_ext_coords, "HeLa_S3"),
        "POG570_WGS": _confounders_pos2(c_pog, c_pog_coords, "constitutive_3of4"),
    }
    # Combined external + POG570 purity P>=0.95 & homopolymer exclusion & clustering (with disjoint donor prefixes)
    comb_chr = c_ext_coords["chr_l"] + c_pog_coords["chr_l"]
    comb_pos = np.concatenate([c_ext_coords["pos_arr"], c_pog_coords["pos_arr"]])
    comb_ric = np.concatenate([c_ext_coords["ref_is_C"], c_pog_coords["ref_is_C"]])
    blk6["combined_nonPCAWG_plus_POG570"] = _confounders_pos2(
        c_comb, {"chr_l": comb_chr, "pos_arr": comb_pos, "ref_is_C": comb_ric}, "_none_"
    )
    out["block6_high_purity_and_confounders_plus2_ors"] = blk6

    # Free large genomic arrays before yeast / cell-line / normal runs
    del chroms19, v21_19, c_ext_coords, c_pog_coords

    # Block 3: Yeast (Puzon 2026)
    yeast_res = run_yeast_puzon_block(bases)
    p1_p2["yeast_puzon_mph1"] = yeast_res["mph1_p1_p2_parity"]
    out["block1_p1_p2_parity"] = p1_p2
    out["block3_yeast_puzon_plus2_ors"] = yeast_res

    # Block 4: Petljak 2022 clones
    out["block4_petljak_single_enzyme_plus2_ors"] = run_petljak_block()

    # Block 5: Normal human epithelium
    out["block5_normal_epithelium_plus2_ors"] = run_normal_epithelium_block()

    out["runtime_seconds"] = round(time.time() - t0, 2)
    OUT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"[DONE] Wrote {OUT_JSON} in {out['runtime_seconds']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
