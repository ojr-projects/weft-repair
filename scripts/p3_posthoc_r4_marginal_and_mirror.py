#!/usr/bin/env python3
"""Post-hoc Round-4 analysis: single-base (+2,+3) asymmetry, mirrored (-2,-3) controls,
marginal-vs-pairwise variance & deviance decomposition, and 1536-context checks:
  Block 1 — Single-base marginal MH odds ratios, Watson-Crick base-pair flip ORs (A vs T,
            G vs C), and 3-df position score tests (model Fisher & donor sandwich) at
            -3, -2, +2, and +3 across PCAWG_val_dev, nonPCAWG_WGS, POG570_WGS, & combined.
  Block 2 — Exact donor x trinucleotide-stratified binomial deviance (G^2_15) and weighted
            log-odds R^2 decomposition: single-base additive (+2, +3; 6 df) vs pairwise
            (+2,+3) residual (9 df -> 6 RC-even + 3 RC-odd), at (+2,+3) and (-3,-2).
  Block 3 — Empirical 1,536-channel (-2,-1,0,+1,+2) pentanucleotide check across YTCA,
            RTCA, YTCT, and RTCT (comparing +2=A C>G and +2=G C>T vs DeWeerd et al. 2022).
  Block 4 — Single-base +2 ORs and A-vs-T flip ratios inside each TCN trinucleotide.

Read-only with respect to all frozen confirmatory scripts and outputs.
Outputs: results/p3_posthoc_r4_marginal_and_mirror.json
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
from scipy.optimize import minimize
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
import p3_posthoc_r3_stratification as r3

OUT_JSON = ROOT / "results" / "p3_posthoc_r4_marginal_and_mirror.json"
BASES = "ACGT"
OFFSET_LIST = [-3, -2, 2, 3]
PAIR_OFFSETS = [(2, 3), (-3, -2)]

# Single-base orthonormal contrasts for 4 bases {A=0, C=1, G=2, T=3}:
# R: purine (A,G) vs pyrimidine (C,T); S: strong (C,G) vs weak (A,T); K: keto (G,T) vs amino (A,C)
PHI_1 = 0.5 * np.column_stack([wp.CHI_R, wp.CHI_S, wp.CHI_K])  # (4, 3): unit-norm orthonormal columns


# ---------------------------------------------------------------------------
# Stratified Mantel-Haenszel helpers for 2x2 base-pair flips & 3-df position test
# ---------------------------------------------------------------------------

def _mh_pair_bases(
    tens4: np.ndarray,  # (K_d, S_tri, 2_grp[0=A, 1=B], 4_base)
    idx_hi: int,
    idx_lo: int,
) -> dict:
    """Direct donor x stratum Mantel-Haenszel OR comparing base idx_hi vs idx_lo for B over A."""
    a_s = tens4[:, :, 1, idx_hi].astype(np.float64)
    b_s = tens4[:, :, 0, idx_hi].astype(np.float64)
    c_s = tens4[:, :, 1, idx_lo].astype(np.float64)
    d_s = tens4[:, :, 0, idx_lo].astype(np.float64)
    T_s = a_s + b_s + c_s + d_s

    n_b_hi, n_a_hi = int(a_s.sum()), int(b_s.sum())
    n_b_lo, n_a_lo = int(c_s.sum()), int(d_s.sum())

    valid = (T_s > 0) & ((a_s + b_s) > 0) & ((c_s + d_s) > 0) & ((a_s + c_s) > 0) & ((b_s + d_s) > 0)
    if not np.any(valid):
        return {"or_mh": None, "n_b_hi": n_b_hi, "n_a_hi": n_a_hi, "n_b_lo": n_b_lo, "n_a_lo": n_a_lo}

    a_v, b_v, c_v, d_v, T_v = a_s[valid], b_s[valid], c_s[valid], d_s[valid], T_s[valid]
    R_v = (a_v * d_v) / T_v
    S_v = (b_v * c_v) / T_v
    R_tot = float(R_v.sum())
    S_tot = float(S_v.sum())
    if R_tot <= 0.0 or S_tot <= 0.0:
        return {"or_mh": None, "n_b_hi": n_b_hi, "n_a_hi": n_a_hi, "n_b_lo": n_b_lo, "n_a_lo": n_a_lo}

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

    R_by_d = np.where(valid, (a_s * d_s) / np.maximum(T_s, 1.0), 0.0).sum(axis=1)
    S_by_d = np.where(valid, (b_s * c_s) / np.maximum(T_s, 1.0), 0.0).sum(axis=1)
    contrib = (R_by_d > 0) | (S_by_d > 0)
    R_d, S_d = R_by_d[contrib], S_by_d[contrib]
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
    return {
        "ratio_hi": round(n_b_hi / max(n_a_hi, 1), 4) if n_a_hi > 0 else None,
        "ratio_lo": round(n_b_lo / max(n_a_lo, 1), 4) if n_a_lo > 0 else None,
        "or_mh": round(or_mh, 4),
        "ci95_or_mh": [round(math.exp(log_or - 1.96 * se_cons), 4), round(math.exp(log_or + 1.96 * se_cons), 4)],
        "se_conservative": round(se_cons, 4),
        "jackknife_valid": jack_valid,
        "z_mh": round(z_stat, 2),
        "p_2s_mh": float(f"{p_2s:.3e}"),
    }


def _score_3df_single_pos(tens4: np.ndarray) -> dict:
    """Donor x stratum 3-df score test (model Fisher AND donor-clustered sandwich)."""
    # tens4 shape: (K_d, S_tri, 2_grp[0=A, 1=B], 4_base)
    K_d, S_tri = tens4.shape[0], tens4.shape[1]
    n0 = tens4[:, :, 0, :].astype(np.float64)
    n1 = tens4[:, :, 1, :].astype(np.float64)
    N0 = n0.sum(axis=2, keepdims=True)
    N1 = n1.sum(axis=2, keepdims=True)
    M = n0 + n1
    N = N0 + N1
    act = (N0[..., 0] > 0) & (N1[..., 0] > 0)
    if not np.any(act):
        return {
            "n_a": int(n0.sum()),
            "n_b": int(n1.sum()),
            "T_3df_model": 0.0,
            "p_3df_model": 1.0,
            "T_3df_sand": 0.0,
            "p_3df_sand": 1.0,
        }

    p_hat = np.divide(M, np.maximum(N, 1.0))  # (K_d, S_tri, 4)
    n_eff = np.where(act, (N0[..., 0] * N1[..., 0]) / np.maximum(N[..., 0], 1.0), 0.0)
    exp1 = (N1 / np.maximum(N, 1.0)) * M
    res1 = np.where(act[..., None], n1 - exp1, 0.0)  # (K_d, S_tri, 4)

    # U_ds = PHI_1.T @ res1[d, s] -> (K_d, S_tri, 3)
    U_ds = np.einsum("kb,dsb->dsk", PHI_1.T, res1)
    U_d = U_ds.sum(axis=1)  # (K_d, 3)
    U_tot = U_d.sum(axis=0)  # (3,)

    # Model Fisher per stratum: w * (diag(p) - p p^T) projected onto PHI_1
    cov4 = np.einsum("ds,dsb->dsb", n_eff, p_hat)[..., :, None] * np.eye(4)[None, None, :, :] - (
        n_eff[..., None, None] * p_hat[..., :, None] * p_hat[..., None, :]
    )
    I_ds = np.einsum("ia,dsab,jb->dsij", PHI_1.T, cov4, PHI_1.T)
    I_by_d = I_ds.sum(axis=1)
    I_tot = 0.5 * (I_by_d.sum(axis=0) + I_by_d.sum(axis=0).T)

    ev_m = np.linalg.eigvalsh(I_tot)
    if ev_m[-1] <= 1e-12:
        return {
            "n_a": int(n0.sum()),
            "n_b": int(n1.sum()),
            "T_3df_model": 0.0,
            "p_3df_model": 1.0,
            "T_3df_sand": 0.0,
            "p_3df_sand": 1.0,
        }
    I_pinv = np.linalg.pinv(I_tot, rcond=1e-6)
    T_model = float(max(0.0, U_tot @ I_pinv @ U_tot))

    # Cluster-robust CR1 sandwich over active donors K_act
    act_d = np.any(act, axis=1)
    K_act = int(np.sum(act_d))
    if K_act < 2:
        T_sand = 0.0
    else:
        U_res_d = U_d[act_d] - np.einsum("dij,j->di", I_by_d[act_d], I_pinv @ U_tot)
        scale = K_act / (K_act - 1)
        V_sand = scale * (U_res_d.T @ U_res_d)
        V_sand = 0.5 * (V_sand + V_sand.T)
        ev_s = np.linalg.eigvalsh(V_sand)
        if ev_s[-1] <= 1e-12:
            T_sand = 0.0
        else:
            T_sand = float(max(0.0, U_tot @ np.linalg.pinv(V_sand, rcond=1e-6) @ U_tot))

    return {
        "n_a": int(n0.sum()),
        "n_b": int(n1.sum()),
        "K_active_donors": K_act,
        "T_3df_model": round(T_model, 2),
        "p_3df_model": float(f"{chi2.sf(T_model, df=3):.3e}"),
        "T_3df_sand": round(T_sand, 2),
        "p_3df_sand": float(f"{chi2.sf(T_sand, df=3):.3e}"),
    }


def eval_single_positions_block(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_ca: np.ndarray,
    m_cg: np.ndarray,
    m_ct: np.ndarray,
) -> dict:
    """Evaluate single-base ORs, A/T & G/C WC-pair flips, and 3-df tests at -3, -2, +2, +3."""
    out = {}

    def _build_t4(m0: np.ndarray, m1: np.ndarray, pos_arr: np.ndarray) -> np.ndarray:
        m = m0 | m1
        y = m1[m].astype(np.int64)
        _, inv_d = np.unique(donor_arr[m], return_inverse=True)
        K_d = int(inv_d.max()) + 1 if len(inv_d) > 0 else 0
        tr = tri_arr[m].astype(np.int64)
        b_v = pos_arr[m].astype(np.int64)
        flat = ((inv_d * 16 + tr) * 2 + y) * 4 + b_v
        return np.bincount(flat, minlength=K_d * 16 * 2 * 4).reshape(K_d, 16, 2, 4)

    for off in OFFSET_LIST:
        col = arr20[:, v03.OFF_IDX_20[off]]
        t_ca = _build_t4(m_ca, m_cg, col)
        t_ct = _build_t4(m_ct, m_cg, col)
        key = f"pos_{off:+d}".replace("+", "p").replace("-", "m")
        bases_res = {}
        for bi, bch in enumerate(BASES):
            bases_res[bch] = {
                "CG_vs_CA_mh": r3._mh_single_contrast(t_ca, bi),
                "CG_vs_CT_mh": r3._mh_single_contrast(t_ct, bi),
            }
        out[key] = {
            "offset": off,
            "bases": bases_res,
            "wc_pair_flips": {
                "CG_vs_CA": {
                    "A_vs_T": _mh_pair_bases(t_ca, 0, 3),
                    "G_vs_C": _mh_pair_bases(t_ca, 2, 1),
                },
                "CG_vs_CT": {
                    "A_vs_T": _mh_pair_bases(t_ct, 0, 3),
                    "G_vs_C": _mh_pair_bases(t_ct, 2, 1),
                },
            },
            "score_3df": {
                "CG_vs_CA": _score_3df_single_pos(t_ca),
                "CG_vs_CT": _score_3df_single_pos(t_ct),
            },
        }
    return out


# ---------------------------------------------------------------------------
# Block 2: Exact Stratified Deviance (G^2_15) & Weighted R^2 Decomposition
# ---------------------------------------------------------------------------

def _build_nested_bases() -> Dict[str, np.ndarray]:
    """Construct exact orthonormal design bases in R^16 (orthogonal to constant 1):
      - B_p2: 3 df marginal at first position (b1 in {0,1,2,3})
      - B_p3: 3 df marginal at second position (b2 in {0,1,2,3})
      - B_add: 6 df additive (B_p2 + B_p3, strictly orthonormal)
      - B_pw: 9 df pairwise interaction V4 (= V4_rc_even [6 df] + V4_rc_odd [3 df])
      - B_full: 15 df all zero-sum cell contrasts
    """
    b_p2 = np.kron(PHI_1, np.full((4, 1), 0.5))       # (16, 3), columns unit-norm, orthogonal to 1
    b_p3 = np.kron(np.full((4, 1), 0.5), PHI_1)       # (16, 3), unit-norm, orthogonal to b_p2 and 1
    b_add = np.hstack([b_p2, b_p3])                   # (16, 6)
    v4 = wp.build_v4_basis()                          # (16, 9)
    subs = wp.build_named_subspaces()
    b_rce = v4 @ subs["V4_rc_even_6df"]               # (16, 6)
    b_rco = v4 @ subs["V4_rc_odd_3df"]                # (16, 3)
    b_full = np.hstack([b_add, b_rce, b_rco])         # (16, 15) orthonormal!
    # Algebraic orthonormal verification
    assert np.allclose(b_full.T @ b_full, np.eye(15), atol=1e-12)
    assert np.allclose(b_full.sum(axis=0), 0.0, atol=1e-12)
    return {
        "p2": b_p2,
        "p3": b_p3,
        "add": b_add,
        "rce": b_rce,
        "rco": b_rco,
        "pw": np.hstack([b_rce, b_rco]),
        "add_rce": np.hstack([b_add, b_rce]),
        "full": b_full,
    }


def _fit_stratified_logit_deviance(
    n0_s16: np.ndarray,  # (S_active, 16)
    n1_s16: np.ndarray,  # (S_active, 16)
    X: Optional[np.ndarray],  # (16, d) or None for null
    init_beta: Optional[np.ndarray] = None,
) -> Tuple[float, np.ndarray, np.ndarray]:
    """Fit exact stratified conditional-stratum binomial log-likelihood maximizing over beta and profiling alpha_s.

    Returns (log_lik, beta_hat, eta16_hat) with eta16 = X @ beta_hat (zero if X is None).
    """
    if len(n0_s16) == 0:
        return 0.0, np.zeros(0 if X is None else X.shape[1], dtype=np.float64), np.zeros(16, dtype=np.float64)
    m_s16 = n0_s16 + n1_s16  # (S, 16)
    N1_s = n1_s16.sum(axis=1)  # (S,)
    N_s = m_s16.sum(axis=1)
    # Null exact alpha_s: alpha_s = log(N1_s / N0_s)
    p0_s = N1_s / N_s
    ll_null = float(
        np.sum(N1_s * np.log(np.maximum(p0_s, 1e-30)) + (N_s - N1_s) * np.log(np.maximum(1.0 - p0_s, 1e-30)))
    )
    if X is None or X.shape[1] == 0:
        return ll_null, np.zeros(0, dtype=np.float64), np.zeros(16, dtype=np.float64)

    n1_sum16 = n1_s16.sum(axis=0)  # (16,)
    alpha_init = np.log(N1_s / (N_s - N1_s))  # finite because both N1_s > 0 and N0_s > 0 in active strata

    def _solve_alphas_and_p(eta16: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        a = alpha_init.copy()
        for _ in range(12):
            z = np.clip(a[:, None] + eta16[None, :], -30.0, 30.0)
            p = 1.0 / (1.0 + np.exp(-z))
            f = (m_s16 * p).sum(axis=1) - N1_s
            fp = (m_s16 * p * (1.0 - p)).sum(axis=1)
            step = f / np.maximum(fp, 1e-18)
            a -= np.clip(step, -5.0, 5.0)
            if np.max(np.abs(step)) < 1e-11:
                break
        z = np.clip(a[:, None] + eta16[None, :], -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-z))
        return a, p

    def _neg_ll_and_grad(beta: np.ndarray) -> Tuple[float, np.ndarray]:
        eta = X @ beta
        a, p = _solve_alphas_and_p(eta)
        # Binomial log-likelihood: sum(n1 * log(p) + n0 * log(1-p))
        ll = float(np.sum(n1_s16 * np.log(np.maximum(p, 1e-30)) + n0_s16 * np.log(np.maximum(1.0 - p, 1e-30))))
        diff_16 = n1_sum16 - (m_s16 * p).sum(axis=0)
        # Tiny ridge 1e-10 strictly avoids singular infinite log-odds only if empty cell exists
        reg = 1e-8
        nll = -ll + 0.5 * reg * float(beta @ beta)
        grad = -(X.T @ diff_16) + reg * beta
        return nll, grad

    d = X.shape[1]
    x0 = np.zeros(d, dtype=np.float64) if init_beta is None else init_beta.copy()
    res = minimize(
        _neg_ll_and_grad,
        x0,
        method="L-BFGS-B",
        jac=True,
        bounds=[(-10.0, 10.0)] * d,
        options={"ftol": 1e-13, "gtol": 1e-8, "maxiter": 200},
    )
    beta_hat = res.x.astype(np.float64)
    eta_hat = X @ beta_hat
    _, p_hat = _solve_alphas_and_p(eta_hat)
    ll_hat = float(np.sum(n1_s16 * np.log(np.maximum(p_hat, 1e-30)) + n0_s16 * np.log(np.maximum(1.0 - p_hat, 1e-30))))
    return ll_hat, beta_hat, eta_hat


def eval_variance_and_deviance_block(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    i1: int,
    i2: int,
    bases: Dict[str, np.ndarray],
) -> dict:
    """Decompose stratified 15-df binomial deviance (G^2) and weighted 16-cell R^2 into
    single-base additive marginals (+2, +3; 6 df) and pairwise interaction residual (9 df -> RCE 6 + RCO 3)."""
    m = m_a | m_b
    y = m_b[m].astype(np.int64)
    _, inv_d = np.unique(donor_arr[m], return_inverse=True)
    K_d = int(inv_d.max()) + 1 if len(inv_d) > 0 else 0
    tr = tri_arr[m].astype(np.int64)
    cell = arr20[m, i1].astype(np.int64) * 4 + arr20[m, i2].astype(np.int64)
    flat = ((inv_d * 16 + tr) * 2 + y) * 16 + cell
    tens = np.bincount(flat, minlength=K_d * 512).reshape(K_d * 16, 2, 16)
    n0 = tens[:, 0, :].astype(np.float64)
    n1 = tens[:, 1, :].astype(np.float64)
    act = (n0.sum(axis=1) > 0) & (n1.sum(axis=1) > 0)
    n0_a, n1_a = n0[act], n1[act]

    # Exact stratified binomial deviance hierarchy: 0 -> p2(3) / p3(3) -> add(6) -> add+RCE(12) -> full(15)
    ll_null, _, _ = _fit_stratified_logit_deviance(n0_a, n1_a, None)
    ll_p2, _, _ = _fit_stratified_logit_deviance(n0_a, n1_a, bases["p2"])
    ll_p3, _, _ = _fit_stratified_logit_deviance(n0_a, n1_a, bases["p3"])
    ll_add, beta_add, _ = _fit_stratified_logit_deviance(n0_a, n1_a, bases["add"])
    ll_add_rce, beta_add_rce, _ = _fit_stratified_logit_deviance(
        n0_a, n1_a, bases["add_rce"], init_beta=np.concatenate([beta_add, np.zeros(6, dtype=np.float64)])
    )
    ll_full, _, eta_full16 = _fit_stratified_logit_deviance(
        n0_a, n1_a, bases["full"], init_beta=np.concatenate([beta_add_rce, np.zeros(3, dtype=np.float64)])
    )

    g2_total = max(0.0, 2.0 * (ll_full - ll_null))
    g2_p2 = max(0.0, 2.0 * (ll_p2 - ll_null))
    g2_p3 = max(0.0, 2.0 * (ll_p3 - ll_null))
    g2_add = max(0.0, 2.0 * (ll_add - ll_null))
    g2_pw = max(0.0, 2.0 * (ll_full - ll_add))
    g2_rce_given_add = max(0.0, 2.0 * (ll_add_rce - ll_add))
    g2_rco_given_add_rce = max(0.0, 2.0 * (ll_full - ll_add_rce))

    # Conditional RC-even given add+RCO (symmetric opposite order for fair comparison)
    ll_add_rco, _, _ = _fit_stratified_logit_deviance(
        n0_a, n1_a, np.hstack([bases["add"], bases["rco"]]),
        init_beta=np.concatenate([beta_add, np.zeros(3, dtype=np.float64)]),
    )
    g2_rco_given_add = max(0.0, 2.0 * (ll_add_rco - ll_add))
    g2_rce_given_add_rco = max(0.0, 2.0 * (ll_full - ll_add_rco))

    # Weighted R^2 decomposition of stratified cell log-odds eta_full16 (weights = pooled informative 1/(1/n0 + 1/n1))
    n0_tot16 = np.maximum(n0_a.sum(axis=0), 0.5)
    n1_tot16 = np.maximum(n1_a.sum(axis=0), 0.5)
    w16 = 1.0 / (1.0 / n0_tot16 + 1.0 / n1_tot16)

    def _wls_ss(B: np.ndarray) -> float:
        #Weighted least squares against weighted-mean-centered eta_full16 with intercept
        D = np.hstack([np.ones((16, 1), dtype=np.float64), B])
        W = np.diag(w16)
        coef = np.linalg.solve(D.T @ W @ D, D.T @ W @ eta_full16)
        pred = D @ coef
        mu_w = float(np.sum(w16 * eta_full16) / np.sum(w16))
        return float(np.sum(w16 * ((pred - mu_w) ** 2)))

    mu_w = float(np.sum(w16 * eta_full16) / np.sum(w16))
    ss_total = float(np.sum(w16 * ((eta_full16 - mu_w) ** 2)))
    ss_p2 = _wls_ss(bases["p2"])
    ss_p3 = _wls_ss(bases["p3"])
    ss_add = _wls_ss(bases["add"])
    ss_pw = max(0.0, ss_total - ss_add)
    ss_add_rce = _wls_ss(bases["add_rce"])
    ss_rce_rem = max(0.0, ss_add_rce - ss_add)
    ss_rco_rem = max(0.0, ss_total - ss_add_rce)
    ss_add_rco = _wls_ss(np.hstack([bases["add"], bases["rco"]]))
    ss_rco_marg = max(0.0, ss_add_rco - ss_add)
    ss_rce_rem2 = max(0.0, ss_total - ss_add_rco)

    def _pct(num: float, den: float) -> float:
        return round(100.0 * num / den, 2) if den > 1e-12 else 0.0

    # Also cross-check stratified IPF T9 from weft_phys!
    r_ipf = wp.score_and_fisher_2sample(
        [n0_a[s].reshape(4, 4) for s in range(len(n0_a))],
        [n1_a[s].reshape(4, 4) for s in range(len(n1_a))],
    )

    return {
        "n_informative_strata": int(len(n0_a)),
        "deviance_G2_decomposition": {
            "G2_total_15df": round(g2_total, 2),
            "G2_p2_marginal_3df": round(g2_p2, 2),
            "G2_p3_marginal_3df": round(g2_p3, 2),
            "G2_additive_p2_plus_p3_6df": round(g2_add, 2),
            "G2_pairwise_residual_9df": round(g2_pw, 2),
            "G2_cond_RC_even_given_add_6df": round(g2_rce_given_add, 2),
            "G2_cond_RC_odd_given_add_RCE_3df": round(g2_rco_given_add_rce, 2),
            "G2_cond_RC_odd_given_add_3df": round(g2_rco_given_add, 2),
            "G2_cond_RC_even_given_add_RCO_6df": round(g2_rce_given_add_rco, 2),
            "pct_p2_of_total": _pct(g2_p2, g2_total),
            "pct_p3_of_total": _pct(g2_p3, g2_total),
            "pct_additive_of_total": _pct(g2_add, g2_total),
            "pct_pairwise_of_total": _pct(g2_pw, g2_total),
            "pct_cond_rco_of_pairwise": _pct(g2_rco_given_add_rce, g2_pw),
            "pct_cond_rce_of_pairwise": _pct(g2_rce_given_add_rco, g2_pw),
            "ipf_T9_score_cross_check": round(float(r_ipf["T9_score"]), 2),
        },
        "weighted_logOR_R2_decomposition": {
            "SS_total_15df": round(ss_total, 4),
            "R2_p2_marginal_pct": _pct(ss_p2, ss_total),
            "R2_p3_marginal_pct": _pct(ss_p3, ss_total),
            "R2_additive_p2_plus_p3_pct": _pct(ss_add, ss_total),
            "R2_pairwise_residual_pct": _pct(ss_pw, ss_total),
            "R2_cond_rco_of_total_pct": _pct(ss_rco_rem, ss_total),
            "R2_cond_rce_of_total_pct": _pct(ss_rce_rem2, ss_total),
            "pct_cond_rco_of_pairwise": _pct(ss_rco_rem, ss_pw),
        },
    }


# ---------------------------------------------------------------------------
# Block 3 & 4: Pentanucleotide 1536 (-2,-1,0,+1,+2) & TCN +2 single-base check
# ---------------------------------------------------------------------------

def eval_pentanucleotide_and_tcn_plus2(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_ca: np.ndarray,
    m_cg: np.ndarray,
    m_ct: np.ndarray,
) -> Tuple[dict, dict]:
    """Evaluate 1536-style (-2,-1,0,+1,+2) and per-TCN +2 single-base ORs."""
    b_m2 = arr20[:, v03.OFF_IDX_20[-2]]

    def _run_subset(mask: np.ndarray) -> dict:
        if int(np.sum(mask)) < 50:
            return {"underpowered": True, "n_total": int(np.sum(mask))}
        a_sub, t_sub, d_sub = arr20[mask], tri_arr[mask], donor_arr[mask]
        ca_s, cg_s, ct_s = m_ca[mask], m_cg[mask], m_ct[mask]
        p2_s = a_sub[:, v03.OFF_IDX_20[2]]

        def _t4(m0: np.ndarray, m1: np.ndarray) -> np.ndarray:
            mm = m0 | m1
            if not np.any(mm):
                return np.zeros((0, 16, 2, 4), dtype=np.int64)
            yy = m1[mm].astype(np.int64)
            _, inv_d = np.unique(d_sub[mm], return_inverse=True)
            K_d = int(inv_d.max()) + 1
            tr = t_sub[mm].astype(np.int64)
            bb = p2_s[mm].astype(np.int64)
            flat = ((inv_d * 16 + tr) * 2 + yy) * 4 + bb
            return np.bincount(flat, minlength=K_d * 16 * 2 * 4).reshape(K_d, 16, 2, 4)

        t_ca = _t4(ca_s, cg_s)
        t_ct = _t4(ct_s, cg_s)
        p2_res = {}
        for bi, bch in enumerate(BASES):
            p2_res[bch] = {
                "n_cg": int(np.sum(cg_s & (p2_s == bi))),
                "n_ca": int(np.sum(ca_s & (p2_s == bi))),
                "n_ct": int(np.sum(ct_s & (p2_s == bi))),
                "CG_vs_CA_mh": r3._mh_single_contrast(t_ca, bi) if len(t_ca) > 0 else {},
                "CG_vs_CT_mh": r3._mh_single_contrast(t_ct, bi) if len(t_ct) > 0 else {},
            }
        # Fractional +2 share inside SBS2 C>T vs SBS13 C>G vs SBS13 C>A
        n_ct_tot = max(int(np.sum(ct_s)), 1)
        n_cg_tot = max(int(np.sum(cg_s)), 1)
        n_ca_tot = max(int(np.sum(ca_s)), 1)
        return {
            "n_cg": int(np.sum(cg_s)),
            "n_ca": int(np.sum(ca_s)),
            "n_ct": int(np.sum(ct_s)),
            "sbs2_ct_p2_frac": {bch: round(p2_res[bch]["n_ct"] / n_ct_tot, 4) for bch in BASES},
            "sbs13_cg_p2_frac": {bch: round(p2_res[bch]["n_cg"] / n_cg_tot, 4) for bch in BASES},
            "sbs13_ca_p2_frac": {bch: round(p2_res[bch]["n_ca"] / n_ca_tot, 4) for bch in BASES},
            "p2_bases": p2_res,
            "A_vs_T": {
                "CG_vs_CA": _mh_pair_bases(t_ca, 0, 3) if len(t_ca) > 0 else {},
                "CG_vs_CT": _mh_pair_bases(t_ct, 0, 3) if len(t_ct) > 0 else {},
            },
        }

    is_Y = (b_m2 == 1) | (b_m2 == 3)
    is_R = (b_m2 == 0) | (b_m2 == 2)
    penta_1536 = {
        "YTCA": _run_subset(is_Y & (tri_arr == 12)),
        "RTCA": _run_subset(is_R & (tri_arr == 12)),
        "YTCT": _run_subset(is_Y & (tri_arr == 15)),
        "RTCT": _run_subset(is_R & (tri_arr == 15)),
    }
    tcn_p2 = {
        t_name: _run_subset(tri_arr == t_idx)
        for t_name, t_idx in r3.TCN_STRATA
    }
    return penta_1536, tcn_p2


def evaluate_cohort_r4(c_data: dict, bases: Dict[str, np.ndarray]) -> dict:
    """Run all 4 Round-4 blocks on a cohort dict."""
    arr20 = c_data["arr20"]
    tri_arr = c_data["tri_arr"]
    donor_arr = c_data["donor_arr"]
    m_ct, m_cg, m_ca = c_data["m_ct"], c_data["m_cg"], c_data["m_ca"]

    b1 = eval_single_positions_block(arr20, tri_arr, donor_arr, m_ca, m_cg, m_ct)
    b2 = {
        "p2_p3": {
            "SBS13_CG_vs_CA": eval_variance_and_deviance_block(
                arr20, tri_arr, donor_arr, m_ca, m_cg, v03.OFF_IDX_20[2], v03.OFF_IDX_20[3], bases
            ),
            "SBS13_CG_vs_SBS2_CT": eval_variance_and_deviance_block(
                arr20, tri_arr, donor_arr, m_ct, m_cg, v03.OFF_IDX_20[2], v03.OFF_IDX_20[3], bases
            ),
        },
        "m3_m2": {
            "SBS13_CG_vs_CA": eval_variance_and_deviance_block(
                arr20, tri_arr, donor_arr, m_ca, m_cg, v03.OFF_IDX_20[-3], v03.OFF_IDX_20[-2], bases
            ),
            "SBS13_CG_vs_SBS2_CT": eval_variance_and_deviance_block(
                arr20, tri_arr, donor_arr, m_ct, m_cg, v03.OFF_IDX_20[-3], v03.OFF_IDX_20[-2], bases
            ),
        },
    }
    b3_penta, b4_tcn = eval_pentanucleotide_and_tcn_plus2(arr20, tri_arr, donor_arr, m_ca, m_cg, m_ct)
    return {
        "cohort": c_data["cohort"],
        "n_cg": int(np.sum(m_cg)),
        "n_ca": int(np.sum(m_ca)),
        "n_ct": int(np.sum(m_ct)),
        "block1_single_base_marginal_and_mirror": b1,
        "block2_marginal_vs_pairwise_decomposition": b2,
        "block3_pentanucleotide_1536_check": b3_penta,
        "block4_tcn_single_base_plus2": b4_tcn,
    }


def run_synthetic_demo() -> None:
    """Fast self-contained verification of base-pair flip, 3-df score, deviance G^2 & weighted R^2."""
    rng = np.random.default_rng(2026121104)
    bases = _build_nested_bases()
    n = 16000
    arr20 = rng.integers(0, 4, size=(n, 20), dtype=np.uint8)
    arr20[:, v03.OFF_IDX_20[-1]] = 3
    arr20[:, v03.OFF_IDX_20[1]] = rng.integers(0, 4, size=n, dtype=np.uint8)
    tri_arr = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)
    donor_arr = np.array([f"D{i % 20:02d}" for i in range(n)], dtype=object)

    # Plant strong +2==A pure marginal effect + modest (+2,+3)==GG pairwise effect
    p2 = arr20[:, v03.OFF_IDX_20[2]]
    p3 = arr20[:, v03.OFF_IDX_20[3]]
    logit = np.where(p2 == 0, 1.2, np.where(p2 == 3, -0.6, 0.0)) + np.where((p2 == 2) & (p3 == 2), 0.8, 0.0)
    prob_cg = 1.0 / (1.0 + np.exp(-logit))
    m_cg = rng.random(n) < prob_cg
    m_ca = (~m_cg) & (rng.random(n) < 0.5)
    m_ct = (~m_cg) & (~m_ca)

    res = evaluate_cohort_r4(
        {"cohort": "SYNTH", "arr20": arr20, "tri_arr": tri_arr, "donor_arr": donor_arr, "m_ca": m_ca, "m_cg": m_cg, "m_ct": m_ct},
        bases,
    )
    b1_p2 = res["block1_single_base_marginal_and_mirror"]["pos_p2"]
    assert b1_p2["bases"]["A"]["CG_vs_CA_mh"]["or_mh"] > 2.0
    assert b1_p2["wc_pair_flips"]["CG_vs_CA"]["A_vs_T"]["or_mh"] > 4.0
    assert b1_p2["score_3df"]["CG_vs_CA"]["T_3df_model"] > 200.0
    # Mirror (-2) should be flat near null
    b1_m2 = res["block1_single_base_marginal_and_mirror"]["pos_m2"]
    assert b1_m2["score_3df"]["CG_vs_CA"]["T_3df_model"] < 15.0

    b2 = res["block2_marginal_vs_pairwise_decomposition"]["p2_p3"]["SBS13_CG_vs_CA"]
    assert b2["deviance_G2_decomposition"]["pct_additive_of_total"] > 70.0
    assert abs(
        b2["deviance_G2_decomposition"]["G2_additive_p2_plus_p3_6df"]
        + b2["deviance_G2_decomposition"]["G2_pairwise_residual_9df"]
        - b2["deviance_G2_decomposition"]["G2_total_15df"]
    ) <= 0.1
    assert abs(
        b2["weighted_logOR_R2_decomposition"]["R2_additive_p2_plus_p3_pct"]
        + b2["weighted_logOR_R2_decomposition"]["R2_pairwise_residual_pct"]
        - 100.0
    ) <= 0.05
    print(
        f"[Synthetic Demo] PASS: +2 A/T OR={b1_p2['wc_pair_flips']['CG_vs_CA']['A_vs_T']['or_mh']}, "
        f"+2 T3={b1_p2['score_3df']['CG_vs_CA']['T_3df_model']} vs -2 T3={b1_m2['score_3df']['CG_vs_CA']['T_3df_model']}, "
        f"add_pct={b2['deviance_G2_decomposition']['pct_additive_of_total']}%."
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--synthetic-demo", action="store_true", help="Run fast synthetic check and exit.")
    args = parser.parse_args()
    if args.synthetic_demo:
        run_synthetic_demo()
        return 0

    t_start = time.time()
    bases = _build_nested_bases()

    pc_val = r3.load_pcawg_split("validation")
    chroms19, v21_19 = v04._load_hg19_chroms_and_v21()
    npw = r3.load_nonpcawg_split(chroms19, v21_19)
    del chroms19, v21_19
    pog = r3.load_pog570_split()

    comb = {
        "cohort": "combined_nonPCAWG_plus_POG570",
        "arr20": np.vstack([npw["arr20"], pog["arr20"]]),
        "tri_arr": np.concatenate([npw["tri_arr"], pog["tri_arr"]]),
        "donor_arr": np.array(
            [f"NPW_{d}" for d in npw["donor_arr"].tolist()] + [f"POG_{d}" for d in pog["donor_arr"].tolist()],
            dtype=object,
        ),
        "m_ca": np.concatenate([npw["m_ca"], pog["m_ca"]]),
        "m_cg": np.concatenate([npw["m_cg"], pog["m_cg"]]),
        "m_ct": np.concatenate([npw["m_ct"], pog["m_ct"]]),
    }

    res_pc_val = evaluate_cohort_r4(pc_val, bases)
    res_npw = evaluate_cohort_r4(npw, bases)
    res_pog = evaluate_cohort_r4(pog, bases)
    res_comb = evaluate_cohort_r4(comb, bases)

    # Strict parity assertions against results/p3_posthoc_r3_stratification.json
    r3_j = json.loads((ROOT / "results" / "p3_posthoc_r3_stratification.json").read_text())
    r3_comb = r3_j["combined_nonPCAWG_plus_POG570_plain_effect_sizes"]
    assert res_comb["n_cg"] == r3_comb["n_cg_total"]
    assert res_comb["n_ca"] == r3_comb["n_ca_total"]
    assert res_comb["n_ct"] == r3_comb["n_ct_total"]
    got_p2A = res_comb["block1_single_base_marginal_and_mirror"]["pos_p2"]["bases"]["A"]["CG_vs_CA_mh"]["or_mh"]
    exp_p2A = r3_comb["pos_plus2_marginal"][0]["CG_vs_CA_mh"]["or_mh"]
    assert abs(got_p2A - exp_p2A) <= 1e-4, f"Parity error +2=A OR: {got_p2A} vs {exp_p2A}"
    print(f"[PARITY CHECK] Combined counts ({res_comb['n_cg']:,}/{res_comb['n_ca']:,}/{res_comb['n_ct']:,}) and +2=A OR ({got_p2A}) match R3 cleanly!", flush=True)

    out = {
        "epistemic_classification": "post_hoc_round4_marginal_and_mirror",
        "cosmic_public_catalog_note": (
            "COSMIC public downloads v3.0-v3.6 distribute SBS-96 matrices rather than SBS-1536; "
            "pentanucleotide (-2,-1,0,+1,+2) checks are computed directly from cohort MAF/SNV sequences."
        ),
        "runtime_sec_total": round(time.time() - t_start, 2),
        "cohorts": {
            "PCAWG_val_dev": res_pc_val,
            "nonPCAWG_WGS": res_npw,
            "POG570_WGS": res_pog,
            "combined_nonPCAWG_plus_POG570": res_comb,
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"[DONE] Wrote {OUT_JSON} in {out['runtime_sec_total']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
