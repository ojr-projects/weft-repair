#!/usr/bin/env python3
"""Post-hoc diagnostic suite addressing Round-2 peer review (§1.2, §1.3, §1.6, §4):
  Block 1 — Mirrored 2x2 (Side x Parity) on identical statistics:
      * Rate contrasts (2:1 GC+tri local matched, 50-kb sandwich) at (-5,-4)/(+4,+5),
        (-5,-3)/(+3,+5), and (-3,-2)/(+2,+3) in 1000G chr20, HGDP chr21, and deCODE 2025.
      * Outcome contrasts at (+2,+3) vs mirrored (-3,-2) [and (-5,-4)/(+4,+5)] in
        non-PCAWG APOBEC, POG570 APOBEC, and 1000G chr20 VCN.
  Block 2 — T3 random-subspace null (10,000 Haar 3-df rotations in 6-df RC-even),
      individual B-DNA table tests, and 16-cell residual / Z breakdown at (-5,-4) and (+4,+5).
  Block 3 — Clustered (kataegis/omikli) vs dispersed APOBEC control (d_nn <= 2 kb vs > 20 kb,
      <= 10 kb vs > 10 kb, kataegis >=3 within 10 kb vs > 20 kb) + >=4-bp homopolymer exclusion
      in non-PCAWG, POG570, and 1000G chr20.

Read-only with respect to all frozen confirmatory scripts and results.
Outputs: results/p3_posthoc_r2_diagnostics.json
"""
from __future__ import annotations

import argparse
import gzip
import json
import math
import subprocess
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

from weft_repair import inference as wi, phys as wp
import v03_val_dev_confirmatory as v03
import v04_vault_final_confirmatory as v04
import p3a_germline_dnm_hgdp_confirmatory as p3a
import p3_posthoc_ytca_and_tcr as post1

OUT_JSON = ROOT / "results" / "p3_posthoc_r2_diagnostics.json"
MIRROR_PAIRS: List[Tuple[int, int]] = [(-5, -4), (4, 5), (-5, -3), (3, 5), (-3, -2), (2, 3)]
OUTCOME_PAIRS: List[Tuple[int, int]] = [(2, 3), (-3, -2), (-5, -4), (4, 5)]
DINUCS = [a + b for a in "ACGT" for b in "ACGT"]
PALINDROMES = {"CG", "GC", "TA", "AT"}


# ---------------------------------------------------------------------------
# Subspace & 50-kb sandwich helper math (marginal + conditional per-df + Haar)
# ---------------------------------------------------------------------------

def conditional_sandwich_test(
    U: np.ndarray,
    I: np.ndarray,
    U_blk: Optional[np.ndarray],
    B_target: np.ndarray,
    B_nuisance: np.ndarray,
) -> dict:
    """Test B_target profiling out B_nuisance under both Fisher I and block sandwich V_sand."""
    d_t = B_target.shape[1]
    I_s = 0.5 * (I + I.T)
    I_nn = B_nuisance.T @ I_s @ B_nuisance
    I_nn = 0.5 * (I_nn + I_nn.T)
    I_nt = B_nuisance.T @ I_s @ B_target
    ev_nn = np.linalg.eigvalsh(I_nn) if I_nn.size else np.array([0.0])
    if ev_nn[-1] > 1e-12:
        P_nn = np.linalg.pinv(I_nn, rcond=wp.PINV_RCOND)
        C = B_target - B_nuisance @ (P_nn @ I_nt)
    else:
        C = B_target.copy()

    u_eff = C.T @ U
    I_eff = 0.5 * (C.T @ I_s @ C + (C.T @ I_s @ C).T)
    ev_eff = np.linalg.eigvalsh(I_eff)
    if ev_eff[-1] > 1e-12:
        rk_m = int(np.sum(ev_eff > wp.PINV_RCOND * float(ev_eff[-1])))
        T_cond_model = float(max(0.0, u_eff @ (np.linalg.pinv(I_eff, rcond=wp.PINV_RCOND) @ u_eff)))
    else:
        rk_m, T_cond_model = 0, 0.0

    out = {
        "df_nominal": d_t,
        "rank_model": rk_m,
        "T_cond_model": round(T_cond_model, 2),
        "T_cond_model_per_df": round(T_cond_model / max(rk_m, 1), 3),
        "p_cond_model": float(f"{chi2.sf(T_cond_model, df=max(rk_m, 1)):.3e}") if rk_m > 0 else 1.0,
    }
    if U_blk is not None and len(U_blk) > 0:
        V_sand = U_blk.T @ U_blk
        V_eff = 0.5 * (C.T @ V_sand @ C + (C.T @ V_sand @ C).T)
        ev_vs = np.linalg.eigvalsh(V_eff)
        if ev_vs[-1] > 1e-12:
            rk_s = int(np.sum(ev_vs > wp.PINV_RCOND * float(ev_vs[-1])))
            T_cond_sand = float(max(0.0, u_eff @ (np.linalg.pinv(V_eff, rcond=wp.PINV_RCOND) @ u_eff)))
            p_cond_sand = float(chi2.sf(T_cond_sand, df=max(rk_s, 1)))
        else:
            rk_s, T_cond_sand, p_cond_sand = 0, 0.0, 1.0
        out.update({
            "rank_sand": rk_s,
            "T_cond_sand": round(T_cond_sand, 2),
            "T_cond_sand_per_df": round(T_cond_sand / max(rk_s, 1), 3),
            "p_cond_sand": float(f"{p_cond_sand:.3e}"),
        })
    return out


def summarize_pair_stats(
    U: np.ndarray,
    I: np.ndarray,
    U_blk: Optional[np.ndarray],
    subs: dict,
    phys: dict,
    b_odd: np.ndarray,
) -> dict:
    """Summarize 9-df, RC-even (6 df), RC-odd (3 df), phys3 (3 df), marginal & conditional per df."""
    B_even = subs["V4_rc_even_6df"]
    B_odd = subs["V4_rc_odd_3df"]
    B_phys3 = phys["phys_dG_Roll_Twist_3df"]
    I_s = 0.5 * (I + I.T)

    def _model_sub(B: np.ndarray) -> Tuple[float, int]:
        Ib = 0.5 * (B.T @ I_s @ B + (B.T @ I_s @ B).T)
        ev = np.linalg.eigvalsh(Ib)
        if ev[-1] <= 1e-12:
            return 0.0, 0
        rk = int(np.sum(ev > wp.PINV_RCOND * float(ev[-1])))
        ub = B.T @ U
        return float(max(0.0, ub @ (np.linalg.pinv(Ib, rcond=wp.PINV_RCOND) @ ub))), rk

    t9_m, rk9_m = _model_sub(subs["V4_full_9df"])
    trce_m, rkrce_m = _model_sub(B_even)
    trco_m, rkrco_m = _model_sub(B_odd)
    tp3_m, _ = _model_sub(B_phys3)
    res: Dict[str, object] = {
        "T9_model": round(t9_m, 2),
        "T_rce_model": round(trce_m, 2),
        "T_rce_model_per_df": round(trce_m / max(rkrce_m, 1), 3),
        "T_rco_model": round(trco_m, 2),
        "T_rco_model_per_df": round(trco_m / max(rkrco_m, 1), 3),
        "T_phys3_model": round(tp3_m, 2),
        "cond_rce_given_rco": conditional_sandwich_test(U, I_s, U_blk, B_even, B_odd),
        "cond_rco_given_rce": conditional_sandwich_test(U, I_s, U_blk, B_odd, B_even),
    }

    rce_m_pd = res["cond_rce_given_rco"]["T_cond_model_per_df"]
    rco_m_pd = res["cond_rco_given_rce"]["T_cond_model_per_df"]
    res["cond_per_df_ratio_even_over_odd_model"] = round(rce_m_pd / max(rco_m_pd, 1e-9), 3)

    if U_blk is not None and len(U_blk) > 0:
        t9_s = wi.block_sandwich_subspace_test(U_blk, I_s, subs["V4_full_9df"])
        rce_s = wi.block_sandwich_subspace_test(U_blk, I_s, B_even)
        rco_s = wi.block_sandwich_subspace_test(U_blk, I_s, B_odd)
        p3_s = wi.block_sandwich_subspace_test(U_blk, I_s, B_phys3)
        zb = wi.block_sandwich_conditional_z(U_blk, I_s, b_odd, B_even, U_tot=U)
        rce_pd = float(rce_s["T_sand"]) / max(int(rce_s["df"]), 1)
        rco_pd = float(rco_s["T_sand"]) / max(int(rco_s["df"]), 1)
        p3_pd = float(p3_s["T_sand"]) / max(int(p3_s["df"]), 1)
        res.update({
            "n_blocks_50kb": int(len(U_blk)),
            "T9_sand": round(float(t9_s["T_sand"]), 2),
            "p_T9_sand": float(f"{t9_s['p_sand']:.3e}"),
            "T_rce_sand": round(float(rce_s["T_sand"]), 2),
            "T_rce_sand_per_df": round(rce_pd, 3),
            "T_rco_sand": round(float(rco_s["T_sand"]), 2),
            "T_rco_sand_per_df": round(rco_pd, 3),
            "marginal_per_df_ratio_even_over_odd_sand": round(rce_pd / max(rco_pd, 1e-9), 3),
            "T_phys3_sand": round(float(p3_s["T_sand"]), 2),
            "T_phys3_sand_per_df": round(p3_pd, 3),
            "share_phys3_of_rce_sand": round(float(p3_s["T_sand"]) / max(float(rce_s["T_sand"]), 1e-12), 4),
            "b_odd_cond_rce6_Z_sand": round(float(zb["Z_sand"]), 2),
            "b_odd_cond_rce6_p_2s_sand": float(f"{zb['p_2s_sand']:.3e}"),
        })
        rce_s_pd = res["cond_rce_given_rco"]["T_cond_sand_per_df"]
        rco_s_pd = res["cond_rco_given_rce"]["T_cond_sand_per_df"]
        res["cond_per_df_ratio_even_over_odd_sand"] = round(rce_s_pd / max(rco_s_pd, 1e-9), 3)
    return res


def haar_random_subspace_audit_and_16cell(
    U: np.ndarray,
    I: np.ndarray,
    U_blk: np.ndarray,
    label: str,
    *,
    n_draws: int = 10_000,
    seed: int = 20261211,
) -> dict:
    """Block 2: Haar-uniform random 3-df null inside 6-df RC-even + 1-df tables + 16-cell breakdown."""
    subs = wp.build_named_subspaces()
    phys = wp.build_biophys_subspaces()
    B_even = subs["V4_rc_even_6df"]
    B_phys3 = phys["phys_dG_Roll_Twist_3df"]
    P_phys = B_even.T @ B_phys3  # (6, 3) orthonormal inside RC-even
    # Complement of P_phys in 6-df RC-even
    _, _, vh = np.linalg.svd(P_phys.T, full_matrices=True)
    P_perp = vh[3:].T  # (6, 3)

    I_s = 0.5 * (I + I.T)
    V_sand = U_blk.T @ U_blk
    u_e = B_even.T @ U
    I_e = 0.5 * (B_even.T @ I_s @ B_even + (B_even.T @ I_s @ B_even).T)
    V_e = 0.5 * (B_even.T @ V_sand @ B_even + (B_even.T @ V_sand @ B_even).T)

    def _quad3(Q3: np.ndarray, cov: np.ndarray) -> float:
        uq = Q3.T @ u_e
        Cq = 0.5 * (Q3.T @ cov @ Q3 + (Q3.T @ cov @ Q3).T)
        ev = np.linalg.eigvalsh(Cq)
        if ev[-1] <= 1e-12:
            return 0.0
        return float(max(0.0, uq @ (np.linalg.pinv(Cq, rcond=wp.PINV_RCOND) @ uq)))

    t_rce_sand = float(wi.block_sandwich_subspace_test(U_blk, I_s, B_even)["T_sand"])
    t_phys_sand = _quad3(P_phys, V_e)
    t_perp_sand = _quad3(P_perp, V_e)
    t_rce_model = float(max(0.0, u_e @ (np.linalg.pinv(I_e, rcond=wp.PINV_RCOND) @ u_e)))
    t_phys_model = _quad3(P_phys, I_e)
    t_perp_model = _quad3(P_perp, I_e)

    rng = np.random.default_rng(seed)
    # Vectorized Haar-uniform random 3-df orthonormal frames Q in Gr(3, 6)
    Z = rng.standard_normal((n_draws, 6, 3))
    Qs, _ = np.linalg.qr(Z, mode="reduced")  # (M, 6, 3)
    uq_all = np.einsum("mij,i->mj", Qs, u_e)  # (M, 3)
    Cq_s = np.einsum("mik,ij,mjl->mkl", Qs, V_e, Qs)  # (M, 3, 3)
    Cq_s_inv = np.linalg.pinv(Cq_s, rcond=wp.PINV_RCOND)
    t_rand_s = np.maximum(0.0, np.einsum("mi,mij,mj->m", uq_all, Cq_s_inv, uq_all))
    sh_rand_s = t_rand_s / max(t_rce_sand, 1e-12)

    Cq_m = np.einsum("mik,ij,mjl->mkl", Qs, I_e, Qs)
    Cq_m_inv = np.linalg.pinv(Cq_m, rcond=wp.PINV_RCOND)
    t_rand_m = np.maximum(0.0, np.einsum("mi,mij,mj->m", uq_all, Cq_m_inv, uq_all))
    sh_rand_m = t_rand_m / max(t_rce_model, 1e-12)

    # Individual 1-df tests (B-DNA & symmetric structural features)
    indiv_1df = {}
    for nm, B1 in (
        ("SantaLucia_dG", phys["phys_SantaLucia_dG_1df"]),
        ("Olson_Roll", phys["phys_Olson_Roll_1df"]),
        ("Olson_Twist", phys["phys_Olson_Twist_1df"]),
        ("Olson_Slide", phys["phys_Olson_Slide_1df"]),
        ("Olson_Flex", phys["phys_Olson_Flex_1df"]),
        ("WC_complement", subs["V4_wc_1df"]),
        ("ID_identity", subs["V4_id_1df"]),
        ("RR_purine_pyr", subs["V4_rr_1df"]),
        ("SS_strong_weak", subs["V4_ss_1df"]),
        ("KK_keto_amino", subs["V4_kk_1df"]),
    ):
        ts = wi.block_sandwich_subspace_test(U_blk, I_s, B1)
        b1 = B1.reshape(9)
        u1 = float(b1 @ U)
        se1 = math.sqrt(max(float(b1 @ V_sand @ b1), 1e-18))
        indiv_1df[nm] = {
            "Z_sand": round(u1 / se1, 2),
            "T1_sand": round(float(ts["T_sand"]), 2),
            "p_sand": float(f"{ts['p_sand']:.3e}"),
        }

    # 16-cell residual log-odds & per-cell Z_sand
    ev_i = np.linalg.eigvalsh(I_s)
    theta_9 = np.linalg.pinv(I_s, rcond=wp.PINV_RCOND) @ U if ev_i[-1] > 1e-12 else np.zeros(9)
    theta_16 = wp.v4_to_table(theta_9).reshape(16)
    theta_rce_16 = wp.v4_to_table(B_even @ (B_even.T @ theta_9)).reshape(16)

    cells = []
    for idx_c, dinuc in enumerate(DINUCS):
        e_cell = np.zeros(16, dtype=np.float64)
        e_cell[idx_c] = 1.0
        v_c = wp.Q_V4.T @ e_cell
        se_c = math.sqrt(max(float(v_c @ V_sand @ v_c), 1e-18))
        z_c = float(v_c @ U) / se_c
        cells.append({
            "dinuc": dinuc,
            "palindromic": dinuc in PALINDROMES,
            "theta_log_odds": round(float(theta_16[idx_c]), 4),
            "theta_rce_log_odds": round(float(theta_rce_16[idx_c]), 4),
            "Z_cell_sand": round(z_c, 2),
        })
    cells.sort(key=lambda r: abs(r["Z_cell_sand"]), reverse=True)

    return {
        "label": label,
        "T_rce_6df_sand": round(t_rce_sand, 2),
        "T3_phys_sand": round(t_phys_sand, 2),
        "T3_perp_rce_sand": round(t_perp_sand, 2),
        "share_phys3_sand": round(t_phys_sand / max(t_rce_sand, 1e-12), 4),
        "haar_null_sand": {
            "n_draws": n_draws,
            "null_share_mean": round(float(np.mean(sh_rand_s)), 4),
            "null_share_sd": round(float(np.std(sh_rand_s)), 4),
            "null_share_q90": round(float(np.quantile(sh_rand_s, 0.90)), 4),
            "null_share_q95": round(float(np.quantile(sh_rand_s, 0.95)), 4),
            "p_haar_ge_obs_sand": float(f"{float(np.mean(t_rand_s >= t_phys_sand)):.4f}"),
        },
        "T_rce_6df_model": round(t_rce_model, 2),
        "T3_phys_model": round(t_phys_model, 2),
        "T3_perp_rce_model": round(t_perp_model, 2),
        "share_phys3_model": round(t_phys_model / max(t_rce_model, 1e-12), 4),
        "haar_null_model_p": float(f"{float(np.mean(t_rand_m >= t_phys_model)):.4f}"),
        "indiv_1df_tables_sand": indiv_1df,
        "cells_16_sorted_by_abs_Z": cells,
    }


# ---------------------------------------------------------------------------
# Multi-pair Germline Matcher & Runner (1000G chr20, HGDP chr21, deCODE 2025)
# ---------------------------------------------------------------------------

def _nohp11_mask_1d(arr_ch: np.ndarray, min_run: int = 4) -> np.ndarray:
    """Boolean mask of length L: True where [-5..+5] around pos contains NO >=min_run homopolymer."""
    L = len(arr_ch)
    out = np.ones(L, dtype=bool)
    if L < 11:
        return out
    is_r4 = np.zeros(L, dtype=np.int32)
    r4 = (
        (arr_ch[:-3] < 4)
        & (arr_ch[:-3] == arr_ch[1:-2])
        & (arr_ch[1:-2] == arr_ch[2:-1])
        & (arr_ch[2:-1] == arr_ch[3:])
    )
    is_r4[: L - 3] = r4.astype(np.int32)
    cs = np.zeros(L + 1, dtype=np.int32)
    np.cumsum(is_r4, out=cs[1:])
    # Run [j..j+3] lies inside [p-5..p+5] iff p-5 <= j <= p+2 -> cs[p+3] - cs[p-5] > 0
    out[5 : L - 5] = (cs[8 : L - 2] - cs[0 : L - 10]) == 0
    return out


class MirroredGermlineAccumulator:
    """Single-pass 2:1 local GC+tri matcher storing ALL 6 mirrored rate pairs identically."""

    def __init__(
        self,
        name: str,
        b_odd: np.ndarray,
        *,
        rng_seed: int,
        max_per_class_per_chrom: Optional[int] = None,
    ) -> None:
        self.name = name
        self.b_odd = b_odd
        self.rng = np.random.default_rng(rng_seed)
        self.max_per_class_per_chrom = max_per_class_per_chrom
        self.subs = wp.build_named_subspaces()
        self.phys = wp.build_biophys_subspaces()
        self.n_pass = 0
        self.n_h4_fg = 0
        self.U_rate: Dict[Tuple[int, int], np.ndarray] = {pr: np.zeros(9, dtype=np.float64) for pr in MIRROR_PAIRS}
        self.I_rate: Dict[Tuple[int, int], np.ndarray] = {pr: np.zeros((9, 9), dtype=np.float64) for pr in MIRROR_PAIRS}
        self.Ublk_rate: Dict[Tuple[int, int], Dict[Tuple[str, int], np.ndarray]] = {pr: {} for pr in MIRROR_PAIRS}

        self.U_out: Dict[Tuple[Tuple[int, int], str], np.ndarray] = {}
        self.I_out: Dict[Tuple[Tuple[int, int], str], np.ndarray] = {}
        self.Ublk_out: Dict[Tuple[Tuple[int, int], str], Dict[Tuple[str, int], np.ndarray]] = {}
        for pr in OUTCOME_PAIRS:
            for k in ("CG_vs_CT", "CA_vs_CT", "CG_vs_CA"):
                self.U_out[(pr, k)] = np.zeros(9, dtype=np.float64)
                self.I_out[(pr, k)] = np.zeros((9, 9), dtype=np.float64)
                self.Ublk_out[(pr, k)] = {}

    def process_chrom(
        self,
        chrom: str,
        arr_ch: np.ndarray,
        valid51: np.ndarray,
        gc51: np.ndarray,
        pos_a: np.ndarray,
        cls_a: np.ndarray,
        rc_a: np.ndarray,
        *,
        compute_vcn_outcomes: bool = False,
        exclude_homopolymer_m5p5: bool = False,
    ) -> None:
        if len(pos_a) == 0:
            return
        L = len(arr_ch)
        self.n_pass += int(len(pos_a))
        fg_arr = arr_ch[pos_a[:, None] + p3a.OFFS_REL[None, :]]
        fg_arr[rc_a] = p3a.COMP_LUT[fg_arr[rc_a, ::-1]]
        tri_fg = fg_arr[:, 9].astype(np.int32) * 4 + fg_arr[:, 10].astype(np.int32)

        valid_site = valid51
        if exclude_homopolymer_m5p5:
            # Exclude >=4-bp homopolymers in [-5..+5] SYMMETRICALLY from foreground AND candidate controls
            nohp11 = _nohp11_mask_1d(arr_ch, min_run=4)
            keep_fg = nohp11[pos_a]
            pos_a, cls_a, rc_a, fg_arr, tri_fg = pos_a[keep_fg], cls_a[keep_fg], rc_a[keep_fg], fg_arr[keep_fg], tri_fg[keep_fg]
            if len(pos_a) == 0:
                return
            valid_site = valid51 & nohp11

        if compute_vcn_outcomes:
            is_vcn = fg_arr[:, 9] != 3
            for pr in OUTCOME_PAIRS:
                i1, i2 = p3a.OFF_IDX_20[pr[0]], p3a.OFF_IDX_20[pr[1]]
                for label, m_a, m_b in (
                    ("CG_vs_CT", is_vcn & (cls_a == 0), is_vcn & (cls_a == 1)),
                    ("CA_vs_CT", is_vcn & (cls_a == 0), is_vcn & (cls_a == 2)),
                    ("CG_vs_CA", is_vcn & (cls_a == 2), is_vcn & (cls_a == 1)),
                ):
                    m = m_a | m_b
                    if not np.any(m):
                        continue
                    y = m_b[m].astype(np.int8)
                    a_m, tr_m, p_m = fg_arr[m], tri_fg[m], pos_a[m]
                    t0_t, t1_t = wp.build_stratified_2sample_tables(a_m, y, tr_m, i1, i2)
                    res = wp.score_and_fisher_2sample(t0_t, t1_t)
                    self.U_out[(pr, label)] += res["U"]
                    self.I_out[(pr, label)] += res["I"]

                    cell = a_m[:, i1].astype(np.int64) * 4 + a_m[:, i2].astype(np.int64)
                    uniq_s, inv_s = np.unique(tr_m, return_inverse=True)
                    p1_h = np.zeros((len(uniq_s), 16), dtype=np.float64)
                    for si in range(len(uniq_s)):
                        n0s, n1s = t0_t[si].astype(np.float64), t1_t[si].astype(np.float64)
                        if n0s.sum() <= 0 or n1s.sum() <= 0:
                            if n0s.sum() == 0 and n1s.sum() > 0:
                                p1_h[si] = 1.0
                            continue
                        mu0, mu1 = wp.ipf_2x4x4_null(n0s, n1s)
                        den = mu0 + mu1
                        p1_h[si] = np.divide(mu1, den, out=np.zeros_like(den), where=den > 0).reshape(16)
                    resid = y.astype(np.float64) - p1_h[inv_s, cell]
                    blk = p_m // 50_000
                    uniq_b, inv_b = np.unique(blk, return_inverse=True)
                    Qv = wp.Q_V4[cell]
                    bdict = self.Ublk_out[(pr, label)]
                    for q in range(9):
                        sq = np.bincount(inv_b, weights=resid * Qv[:, q], minlength=len(uniq_b))
                        for bi, bid in enumerate(uniq_b):
                            kb = (chrom, int(bid))
                            if kb not in bdict:
                                bdict[kb] = np.zeros(9, dtype=np.float64)
                            bdict[kb][q] += sq[bi]

        N_CTRL = 2
        for cid in range(6):
            idxs = np.flatnonzero(cls_a == cid)
            if len(idxs) == 0:
                continue
            if self.max_per_class_per_chrom is not None and len(idxs) > self.max_per_class_per_chrom:
                idxs = np.sort(self.rng.choice(idxs, size=self.max_per_class_per_chrom, replace=False))
            pyr_b = 1 if cid < 3 else 3
            rc_b = 3 - pyr_b
            ch_fg, ch_bg, ch_pf, ch_pb = [], [], [], []
            for idx_i in idxs:
                pos0 = int(pos_a[idx_i])
                if pos0 < p3a.HALF_WIN + p3a.GC_HALF or pos0 >= L - p3a.HALF_WIN - p3a.GC_HALF:
                    continue
                l_b, r_b = int(fg_arr[idx_i, 9]), int(fg_arr[idx_i, 10])
                gc_t = int(gc51[pos0])
                cpos = pos0 + p3a.CAND_OFFSETS
                cpos = cpos[valid_site[cpos] & (np.abs(gc51[cpos] - gc_t) <= 1)]
                if len(cpos) < N_CTRL:
                    continue
                cb0 = arr_ch[cpos]
                gf = cpos[(cb0 == pyr_b) & (arr_ch[cpos - 1] == l_b) & (arr_ch[cpos + 1] == r_b)]
                gr = cpos[(cb0 == rc_b) & (arr_ch[cpos + 1] == (3 - l_b)) & (arr_ch[cpos - 1] == (3 - r_b))]
                ng = len(gf) + len(gr)
                if ng < N_CTRL:
                    continue
                pick = self.rng.choice(ng, size=N_CTRL, replace=False)
                ch_fg.append(fg_arr[idx_i])
                ch_pf.append(pos0)
                for pi in pick:
                    if pi < len(gf):
                        cp = gf[pi]
                        ch_bg.append(arr_ch[cp + p3a.OFFS_REL])
                    else:
                        cp = gr[pi - len(gf)]
                        ch_bg.append(p3a.COMP_LUT[arr_ch[cp + p3a.OFFS_REL][::-1]])
                    ch_pb.append(int(cp))
            if not ch_fg:
                continue
            f_a, b_a = np.vstack(ch_fg), np.vstack(ch_bg)
            self.n_h4_fg += len(f_a)
            arr_c = np.vstack([f_a, b_a])
            grp_c = np.concatenate([np.ones(len(f_a), dtype=np.int8), np.zeros(len(b_a), dtype=np.int8)])
            pos_c = np.concatenate([np.array(ch_pf, dtype=np.int64), np.array(ch_pb, dtype=np.int64)])
            tri_c = arr_c[:, 9].astype(np.int32) * 4 + arr_c[:, 10].astype(np.int32)
            blk_c = pos_c // 50_000
            uniq_bc, inv_bc = np.unique(blk_c, return_inverse=True)

            for pr in MIRROR_PAIRS:
                i1, i2 = p3a.OFF_IDX_20[pr[0]], p3a.OFF_IDX_20[pr[1]]
                t0_c, t1_c = wp.build_stratified_2sample_tables(arr_c, grp_c, tri_c, i1, i2)
                rc = wp.score_and_fisher_2sample(t0_c, t1_c)
                self.U_rate[pr] += rc["U"]
                self.I_rate[pr] += rc["I"]
                cell_c = arr_c[:, i1].astype(np.int64) * 4 + arr_c[:, i2].astype(np.int64)
                uniq_s, inv_s = np.unique(tri_c, return_inverse=True)
                p1_h = np.zeros((len(uniq_s), 16), dtype=np.float64)
                for si in range(len(uniq_s)):
                    n0s, n1s = t0_c[si].astype(np.float64), t1_c[si].astype(np.float64)
                    if n0s.sum() <= 0 or n1s.sum() <= 0:
                        continue
                    mu0, mu1 = wp.ipf_2x4x4_null(n0s, n1s)
                    den = mu0 + mu1
                    p1_h[si] = np.divide(mu1, den, out=np.zeros_like(den), where=den > 0).reshape(16)
                res_c = grp_c.astype(np.float64) - p1_h[inv_s, cell_c]
                Qv = wp.Q_V4[cell_c]
                bdict = self.Ublk_rate[pr]
                for q in range(9):
                    sq = np.bincount(inv_bc, weights=res_c * Qv[:, q], minlength=len(uniq_bc))
                    for bi, bid in enumerate(uniq_bc):
                        kb = (chrom, int(bid))
                        if kb not in bdict:
                            bdict[kb] = np.zeros(9, dtype=np.float64)
                        bdict[kb][q] += sq[bi]

    def finalize_rate_mirrors(self) -> dict:
        out = {"cohort": self.name, "n_pass": self.n_pass, "n_fg_matched": self.n_h4_fg, "pairs": {}}
        for pr in MIRROR_PAIRS:
            ub = np.vstack(list(self.Ublk_rate[pr].values())) if self.Ublk_rate[pr] else np.zeros((0, 9))
            out["pairs"][f"({pr[0]},{pr[1]})"] = summarize_pair_stats(
                self.U_rate[pr], self.I_rate[pr], ub, self.subs, self.phys, self.b_odd
            )
        return out

    def finalize_vcn_outcomes(self) -> dict:
        out = {}
        for k in ("CG_vs_CT", "CA_vs_CT", "CG_vs_CA"):
            out[k] = {}
            for pr in OUTCOME_PAIRS:
                ub = np.vstack(list(self.Ublk_out[(pr, k)].values())) if self.Ublk_out[(pr, k)] else np.zeros((0, 9))
                out[k][f"({pr[0]},{pr[1]})"] = summarize_pair_stats(
                    self.U_out[(pr, k)], self.I_out[(pr, k)], ub, self.subs, self.phys, self.b_odd
                )
        return out


# ---------------------------------------------------------------------------
# Helpers for somatic mirrored outcomes, clustering (d_nn), and homopolymers
# ---------------------------------------------------------------------------

def _no_homopolymer_mask_w(w: np.ndarray, min_run: int = 4) -> np.ndarray:
    """Return True where NO homopolymer run of length >= min_run exists anywhere across rows of w (N, L)."""
    N, L = w.shape
    keep = np.ones(N, dtype=bool)
    if L < min_run:
        return keep
    for start in range(L - min_run + 1):
        sub = w[:, start : start + min_run]
        same = np.all(sub == sub[:, :1], axis=1)
        keep &= ~same
    return keep


def eval_somatic_outcome_mirrors(cohort_data: dict, name: str, b_23: np.ndarray) -> dict:
    """Compare (+2,+3) vs mirrored (-3,-2), (-5,-4), and (+4,+5) on identical somatic contrasts."""
    subs = wp.build_named_subspaces()
    phys = wp.build_biophys_subspaces()
    arr20 = cohort_data["arr20"]
    tri_arr = cohort_data["tri_arr"]
    donor_arr = cohort_data["donor_arr"]
    _, inv_d = np.unique(donor_arr, return_inverse=True)
    st_dt = inv_d.astype(np.int64) * 16 + tri_arr.astype(np.int64)
    m_ct, m_cg, m_ca = cohort_data["m_ct"], cohort_data["m_cg"], cohort_data["m_ca"]

    out = {"cohort": name, "contrasts": {}}
    for cname, m_a, m_b in (("SBS13_CG_vs_CA", m_ca, m_cg), ("SBS13_CG_vs_SBS2_CT", m_ct, m_cg)):
        m = m_a | m_b
        y = m_b[m].astype(np.int8)
        a_m, s_m = arr20[m], st_dt[m]
        c_res = {}
        for pr in OUTCOME_PAIRS:
            i1, i2 = v03.OFF_IDX_20[pr[0]], v03.OFF_IDX_20[pr[1]]
            t0_t, t1_t = wp.build_stratified_2sample_tables(a_m, y, s_m, i1, i2)
            res = wp.score_and_fisher_2sample(t0_t, t1_t)
            c_res[f"({pr[0]},{pr[1]})"] = summarize_pair_stats(res["U"], res["I"], None, subs, phys, b_23)
        out["contrasts"][cname] = c_res
    return out


def compute_donor_nearest_distances(
    donor_arr: np.ndarray, chr_l: List[str], pos_arr: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute per-SNV same-donor same-chrom nearest-neighbour distance and neighbour count within 10 kb."""
    N = len(pos_arr)
    d_nn = np.full(N, np.iinfo(np.int64).max, dtype=np.int64)
    n_10kb = np.zeros(N, dtype=np.int32)
    by_dc: Dict[Tuple[object, str], List[int]] = defaultdict(list)
    for idx in range(N):
        by_dc[(donor_arr[idx], chr_l[idx])].append(idx)

    for idxs in by_dc.values():
        if len(idxs) < 2:
            continue
        ia = np.array(idxs, dtype=np.int64)
        pa = pos_arr[ia]
        ord_i = np.argsort(pa)
        ia = ia[ord_i]
        pa = pa[ord_i]
        diffs = np.diff(pa)
        nn = np.empty(len(pa), dtype=np.int64)
        nn[0] = diffs[0]
        nn[-1] = diffs[-1]
        if len(pa) > 2:
            nn[1:-1] = np.minimum(diffs[:-1], diffs[1:])
        d_nn[ia] = nn
        left = np.searchsorted(pa, pa - 10_000, side="left")
        right = np.searchsorted(pa, pa + 10_000, side="right")
        n_10kb[ia] = (right - left - 1).astype(np.int32)
    return d_nn, n_10kb


def run_clustering_and_homopolymer_controls(cohort_data: dict, name: str, b_23: np.ndarray) -> dict:
    """Block 3 (§1.6, §4): Clustered (kataegis/omikli) vs dispersed APOBEC + >=4bp homopolymer check."""
    arr20 = cohort_data["arr20"]
    tri_arr = cohort_data["tri_arr"]
    donor_arr = cohort_data["donor_arr"]
    m_ct, m_cg, m_ca = cohort_data["m_ct"], cohort_data["m_cg"], cohort_data["m_ca"]
    d_nn, n_10kb = compute_donor_nearest_distances(donor_arr, cohort_data["chr_l"], cohort_data["pos_arr"])

    def _raw_ratios(mask: np.ndarray) -> dict:
        n_ct, n_cg, n_ca = int(np.sum(mask & m_ct)), int(np.sum(mask & m_cg)), int(np.sum(mask & m_ca))
        return {
            "n_total": int(np.sum(mask)),
            "n_ct": n_ct,
            "n_cg": n_cg,
            "n_ca": n_ca,
            "cg_over_cg_plus_ct": round(n_cg / max(n_cg + n_ct, 1), 4),
            "cg_over_cg_plus_ca": round(n_cg / max(n_cg + n_ca, 1), 4),
        }

    def _eval_split(m_clust: np.ndarray, m_disp: np.ndarray, split_label: str) -> dict:
        return {
            "split": split_label,
            "clustered_raw": _raw_ratios(m_clust),
            "dispersed_raw": _raw_ratios(m_disp),
            "SBS13_CG_vs_CA": {
                "clustered_arm": post1.eval_h1_pair(arr20[m_clust], tri_arr[m_clust], donor_arr[m_clust], m_ca[m_clust], m_cg[m_clust], b_23, seed=2026121121),
                "dispersed_arm": post1.eval_h1_pair(arr20[m_disp], tri_arr[m_disp], donor_arr[m_disp], m_ca[m_disp], m_cg[m_disp], b_23, seed=2026121122),
                "clustered_minus_dispersed_TOST": post1.eval_condition_diff_tost(
                    arr20, tri_arr, donor_arr, m_ca, m_cg, m_disp, m_clust, b_23, f"{name}_{split_label}_CG_vs_CA"
                ),
            },
            "SBS13_CG_vs_SBS2_CT": {
                "clustered_arm": post1.eval_h1_pair(arr20[m_clust], tri_arr[m_clust], donor_arr[m_clust], m_ct[m_clust], m_cg[m_clust], b_23, seed=2026121123),
                "dispersed_arm": post1.eval_h1_pair(arr20[m_disp], tri_arr[m_disp], donor_arr[m_disp], m_ct[m_disp], m_cg[m_disp], b_23, seed=2026121124),
                "clustered_minus_dispersed_TOST": post1.eval_condition_diff_tost(
                    arr20, tri_arr, donor_arr, m_ct, m_cg, m_disp, m_clust, b_23, f"{name}_{split_label}_CG_vs_CT"
                ),
            },
        }

    # Construct 11-bp centered sequence [-5..+5] (ref C = 1 at index 5) for homopolymer filtering
    w11_ap = np.concatenate([arr20[:, 5:10], np.ones((len(arr20), 1), dtype=np.uint8), arr20[:, 10:15]], axis=1)
    no_hp = _no_homopolymer_mask_w(w11_ap, min_run=4)

    return {
        "cohort": name,
        "split_2kb_vs_gt20kb": _eval_split(d_nn <= 2_000, d_nn > 20_000, "d_nn_le2kb_vs_gt20kb"),
        "split_10kb_partition": _eval_split(d_nn <= 10_000, d_nn > 10_000, "d_nn_le10kb_vs_gt10kb"),
        "split_kataegis_ge3_10kb_vs_gt20kb": _eval_split((d_nn <= 1_000) & (n_10kb >= 2), d_nn > 20_000, "kataegis_ge3_in_10kb_vs_gt20kb"),
        "homopolymer_ge4bp_exclusion": {
            "n_total": int(len(arr20)),
            "n_excluded_homopolymer": int(np.sum(~no_hp)),
            "frac_excluded": round(float(np.mean(~no_hp)), 4),
            "SBS13_CG_vs_CA_no_homopolymer": post1.eval_h1_pair(
                arr20[no_hp], tri_arr[no_hp], donor_arr[no_hp], m_ca[no_hp], m_cg[no_hp], b_23, seed=2026121125
            ),
            "SBS13_CG_vs_SBS2_CT_no_homopolymer": post1.eval_h1_pair(
                arr20[no_hp], tri_arr[no_hp], donor_arr[no_hp], m_ct[no_hp], m_cg[no_hp], b_23, seed=2026121126
            ),
        },
    }


# ---------------------------------------------------------------------------
# Germline data runners
# ---------------------------------------------------------------------------

def run_1000g_chr20_diagnostics(b_odd: np.ndarray) -> dict:
    t0 = time.time()
    chrom = "chr20"
    vcf_gz = v03.GERMLINE_DIR / f"1000g_30x_{chrom}.annotated.vcf.gz"
    proc_fa = subprocess.Popen(["gzip", "-dc", str(v03.HG38_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc_fa.stdout is not None
    in_t, chunks = False, []
    for line in proc_fa.stdout:
        if line.startswith(b">"):
            if in_t:
                break
            in_t = line[1:].split()[0].decode("ascii") == chrom
            continue
        if in_t:
            chunks.append(line.rstrip(b"\r\n"))
    proc_fa.terminate(); proc_fa.wait()
    arr_ch = v03.LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    valid51, gc51 = p3a.compute_valid51_and_gc51(arr_ch)

    proc_v = subprocess.Popen(["gzip", "-dc", str(vcf_gz)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc_v.stdout is not None
    snv_pos, snv_cls, snv_rc = [], [], []
    seen = set()
    L = len(arr_ch)
    for line in proc_v.stdout:
        if line.startswith("#"):
            continue
        ps = line.split("\t", 8)
        if ps[6] != "PASS":
            continue
        ref, alt = ps[3], ps[4]
        if len(ref) != 1 or len(alt) != 1:
            continue
        rec = p3a.RAW_TO_PYR.get((ref, alt))
        if rec is None:
            continue
        pos0 = int(ps[1]) - 1
        if pos0 < p3a.HALF_WIN + p3a.GC_HALF or pos0 >= L - p3a.HALF_WIN - p3a.GC_HALF or not valid51[pos0]:
            continue
        cid, rcf = rec
        if "ACGT"[int(arr_ch[pos0])] != ref:
            continue
        if cid < 3:
            p1_b = int(3 - arr_ch[pos0 - 1]) if rcf else int(arr_ch[pos0 + 1])
            if p1_b == 2:
                continue
        skey = (pos0, cid)
        if skey in seen:
            continue
        seen.add(skey)
        snv_pos.append(pos0); snv_cls.append(cid); snv_rc.append(rcf)
    proc_v.wait()

    pos_a = np.array(snv_pos, dtype=np.int64)
    cls_a = np.array(snv_cls, dtype=np.int8)
    rc_a = np.array(snv_rc, dtype=bool)

    acc = MirroredGermlineAccumulator("1000G_chr20", b_odd, rng_seed=2026120491, max_per_class_per_chrom=40_000)
    acc.process_chrom(chrom, arr_ch, valid51, gc51, pos_a, cls_a, rc_a, compute_vcn_outcomes=True)

    # Also test (-5,-4) after excluding >=4-bp homopolymers symmetrically from fg and ctrl
    acc_nohp = MirroredGermlineAccumulator("1000G_chr20_no_homopolymer", b_odd, rng_seed=2026120491, max_per_class_per_chrom=40_000)
    acc_nohp.process_chrom(chrom, arr_ch, valid51, gc51, pos_a, cls_a, rc_a, compute_vcn_outcomes=False, exclude_homopolymer_m5p5=True)

    rate_summary = acc.finalize_rate_mirrors()
    outcome_summary = acc.finalize_vcn_outcomes()
    haar_m5m4 = haar_random_subspace_audit_and_16cell(
        acc.U_rate[(-5, -4)], acc.I_rate[(-5, -4)], np.vstack(list(acc.Ublk_rate[(-5, -4)].values())), "1000G_chr20_(-5,-4)"
    )
    haar_p4p5 = haar_random_subspace_audit_and_16cell(
        acc.U_rate[(4, 5)], acc.I_rate[(4, 5)], np.vstack(list(acc.Ublk_rate[(4, 5)].values())), "1000G_chr20_(+4,+5)"
    )
    nohp_summary = acc_nohp.finalize_rate_mirrors()["pairs"]
    print(f"[1000G chr20 R2 Diagnostics] Done ({time.time()-t0:.1f}s)", flush=True)
    return {
        "runtime_sec": round(time.time() - t0, 2),
        "rate_mirrored_2x2": rate_summary,
        "outcome_mirrored_2x2_VCN": outcome_summary,
        "block2_haar_and_16cell_m5m4": haar_m5m4,
        "block2_haar_and_16cell_p4p5": haar_p4p5,
        "homopolymer_excluded_rate_m5m4": nohp_summary["(-5,-4)"],
        "homopolymer_excluded_rate_p4p5": nohp_summary["(4,5)"],
    }


def run_decode_and_hgdp_diagnostics(b_odd: np.ndarray) -> dict:
    """Single-pass hg38.fa.gz stream for HGDP chr21 and deCODE 2025 mirrored 2x2 + Haar null."""
    t0 = time.time()
    decode_raw_by_ch: Dict[str, list] = defaultdict(list)
    with p3a.DECODE_DNMS.open("r", encoding="utf-8") as f:
        hdr = None
        for line in f:
            if line.startswith("#"):
                continue
            ps = line.rstrip("\r\n").split("\t")
            if hdr is None:
                hdr = {col: idx for idx, col in enumerate(ps)}
                continue
            ch = ps[hdr["Chr"]]
            if ch not in p3a.VALID_CHROMS:
                continue
            ref, alt = ps[hdr["Ref"]].upper(), ps[hdr["Alt"]].upper()
            if (ref, alt) not in p3a.RAW_TO_PYR:
                continue
            decode_raw_by_ch[ch].append((int(ps[hdr["pos"]]) - 1, ref, alt, ps[hdr["pid"]], ps[hdr["mut_orig"]].strip().lower(), False))
    decode_kept, _ = p3a._apply_proband_min_dist_filter(decode_raw_by_ch, min_dist=10)

    hgdp_by_ch: Dict[str, list] = defaultdict(list)
    p_gz = subprocess.Popen(["gzip", "-dc", str(p3a.HGDP_CHR21_VCF)], stdout=subprocess.PIPE)
    assert p_gz.stdout is not None
    p_cut = subprocess.Popen(["cut", "-f1-8"], stdin=p_gz.stdout, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    p_gz.stdout.close()
    assert p_cut.stdout is not None
    for line in p_cut.stdout:
        if line.startswith("#"):
            continue
        ps = line.rstrip("\r\n").split("\t")
        if len(ps) < 8 or ps[6] != "PASS":
            continue
        ch = ps[0] if ps[0].startswith("chr") else f"chr{ps[0]}"
        if ch != "chr21":
            continue
        ref, alt = ps[3], ps[4]
        if (ref, alt) not in p3a.RAW_TO_PYR:
            continue
        ac_val, an_val = -1, -1
        for part in ps[7].split(";"):
            if part.startswith("AC=") and "," not in part[3:]:
                ac_val = int(part[3:])
            elif part.startswith("AN="):
                an_val = int(part[3:])
        if ac_val < 1 or an_val <= 0:
            continue
        hgdp_by_ch[ch].append((int(ps[1]) - 1, ref, alt, str(an_val), str(ac_val), ac_val == 1))
    p_cut.wait(); p_gz.wait()

    acc_dec = MirroredGermlineAccumulator("deCODE_2025_DNM", b_odd, rng_seed=2026120601, max_per_class_per_chrom=None)
    acc_hgdp = MirroredGermlineAccumulator("HGDP_929_chr21", b_odd, rng_seed=2026120603, max_per_class_per_chrom=40_000)
    qc_dec, qc_hgdp = defaultdict(int), defaultdict(int)

    for ch, arr_ch in p3a.iter_fasta_autosomes(p3a.HG38_FA_GZ, p3a.VALID_CHROMS):
        has_d = ch in decode_kept and len(decode_kept[ch]) > 0
        has_h = ch in hgdp_by_ch and len(hgdp_by_ch[ch]) > 0
        if not has_d and not has_h:
            continue
        valid51, gc51 = p3a.compute_valid51_and_gc51(arr_ch)
        if has_d:
            pos_a, cls_a, rc_a, _, _, _ = p3a._filter_chrom_snvs(arr_ch, valid51, decode_kept[ch], qc_dec, dedup=True)
            acc_dec.process_chrom(ch, arr_ch, valid51, gc51, pos_a, cls_a, rc_a)
            decode_kept[ch] = []
        if has_h:
            pos_h, cls_h, rc_h, _, _, _ = p3a._filter_chrom_snvs(arr_ch, valid51, hgdp_by_ch[ch], qc_hgdp, dedup=True)
            acc_hgdp.process_chrom(ch, arr_ch, valid51, gc51, pos_h, cls_h, rc_h)
            hgdp_by_ch[ch] = []

    print(f"[deCODE + HGDP R2 Diagnostics] Done ({time.time()-t0:.1f}s)", flush=True)
    return {
        "runtime_sec": round(time.time() - t0, 2),
        "deCODE_2025": {
            "rate_mirrored_2x2": acc_dec.finalize_rate_mirrors(),
            "block2_haar_and_16cell_m5m4": haar_random_subspace_audit_and_16cell(
                acc_dec.U_rate[(-5, -4)], acc_dec.I_rate[(-5, -4)], np.vstack(list(acc_dec.Ublk_rate[(-5, -4)].values())), "deCODE_(-5,-4)"
            ),
            "block2_haar_and_16cell_p4p5": haar_random_subspace_audit_and_16cell(
                acc_dec.U_rate[(4, 5)], acc_dec.I_rate[(4, 5)], np.vstack(list(acc_dec.Ublk_rate[(4, 5)].values())), "deCODE_(+4,+5)"
            ),
        },
        "HGDP_chr21": {
            "rate_mirrored_2x2": acc_hgdp.finalize_rate_mirrors(),
            "block2_haar_and_16cell_m5m4": haar_random_subspace_audit_and_16cell(
                acc_hgdp.U_rate[(-5, -4)], acc_hgdp.I_rate[(-5, -4)], np.vstack(list(acc_hgdp.Ublk_rate[(-5, -4)].values())), "HGDP_chr21_(-5,-4)"
            ),
            "block2_haar_and_16cell_p4p5": haar_random_subspace_audit_and_16cell(
                acc_hgdp.U_rate[(4, 5)], acc_hgdp.I_rate[(4, 5)], np.vstack(list(acc_hgdp.Ublk_rate[(4, 5)].values())), "HGDP_chr21_(+4,+5)"
            ),
        },
    }


def run_synthetic_demo() -> None:
    """Fast self-check on Haar 3-df null, mirrored per-df helper, and donor d_nn clustering."""
    rng = np.random.default_rng(7)
    subs = wp.build_named_subspaces()
    B_even, B_odd = subs["V4_rc_even_6df"], subs["V4_rc_odd_3df"]
    U_blk = rng.normal(0.0, 1.0, size=(200, 9))
    U = U_blk.sum(axis=0)
    I = U_blk.T @ U_blk
    h_res = haar_random_subspace_audit_and_16cell(U, I, U_blk, "synth_haar", n_draws=1000)
    assert abs(h_res["haar_null_sand"]["null_share_mean"] - 0.5) < 0.06
    assert len(h_res["cells_16_sorted_by_abs_Z"]) == 16

    dn = np.array(["D1", "D1", "D1", "D1", "D2"], dtype=object)
    ch = ["chr1", "chr1", "chr1", "chr2", "chr1"]
    pos = np.array([1000, 1500, 50_000, 200, 2000], dtype=np.int64)
    d_nn, n10 = compute_donor_nearest_distances(dn, ch, pos)
    assert d_nn[0] == 500 and d_nn[1] == 500 and d_nn[2] == 48_500 and d_nn[3] > 10**12 and d_nn[4] > 10**12
    assert n10[0] == 1 and n10[2] == 0

    w_hp = np.array([[0, 0, 0, 0, 1, 2], [0, 1, 2, 3, 0, 1]], dtype=np.uint8)
    assert np.array_equal(_no_homopolymer_mask_w(w_hp, min_run=4), np.array([False, True]))
    arr_test = rng.integers(0, 4, size=200, dtype=np.uint8)
    arr_test[20:24] = 2  # inject GGGG
    m_1d = _nohp11_mask_1d(arr_test, min_run=4)
    wins = np.vstack([arr_test[p - 5 : p + 6] for p in range(5, 195)])
    assert np.array_equal(m_1d[5:195], _no_homopolymer_mask_w(wins, min_run=4))
    print(f"[Synthetic Demo] PASS: Haar null mean={h_res['haar_null_sand']['null_share_mean']}, 16-cell, d_nn, homopolymer checks passed.")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--synthetic-demo", action="store_true")
    args = parser.parse_args()
    if args.synthetic_demo:
        run_synthetic_demo()
        return 0

    t0 = time.time()
    tmpl = json.loads(v03.TEMPLATE_JSON.read_text())["templates"]["(+2,+3)"]
    b_23 = np.array(tmpl["unit_theta_fg_v4"], dtype=np.float64)
    b_23 /= np.linalg.norm(b_23)
    subs = wp.build_named_subspaces()
    b_odd = (subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T) @ b_23
    b_odd /= np.linalg.norm(b_odd)

    g_chr20 = run_1000g_chr20_diagnostics(b_odd)
    g_dec_hgdp = run_decode_and_hgdp_diagnostics(b_odd)

    chroms19, v21_19 = v04._load_hg19_chroms_and_v21()
    npw_ap = post1.load_nonpcawg_apobec_arrays(chroms19, v21_19)
    del chroms19, v21_19
    npw_mir = eval_somatic_outcome_mirrors(npw_ap, "nonPCAWG_WGS", b_23)
    npw_cl = run_clustering_and_homopolymer_controls(npw_ap, "nonPCAWG_WGS", b_23)
    del npw_ap

    pog_ap = post1.load_pog570_apobec_arrays()
    pog_mir = eval_somatic_outcome_mirrors(pog_ap, "POG570_WGS", b_23)
    pog_cl = run_clustering_and_homopolymer_controls(pog_ap, "POG570_WGS", b_23)
    del pog_ap

    out = {
        "epistemic_classification": "post_hoc_round2_diagnostics",
        "runtime_sec_total": round(time.time() - t0, 2),
        "germline_1000G_chr20": g_chr20,
        "germline_deCODE_and_HGDP": g_dec_hgdp,
        "somatic_nonPCAWG": {"mirrored_outcomes": npw_mir, "clustering_and_homopolymer": npw_cl},
        "somatic_POG570": {"mirrored_outcomes": pog_mir, "clustering_and_homopolymer": pog_cl},
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"[DONE] Wrote {OUT_JSON} in {out['runtime_sec_total']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
