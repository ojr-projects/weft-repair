"""Statistical inference utilities for WEFT-Repair: Holm-Bonferroni FWER control,
few-cluster CR1 + sign-flip inference, TOST equivalence, and block-sandwich tests.
"""
from __future__ import annotations

import math
from typing import Dict, Optional

import numpy as np
from scipy.stats import chi2, norm, t as t_dist

from weft_repair.phys import PINV_RCOND


def holm_bonferroni(pvals: Dict[str, float]) -> Dict[str, float]:
    """Return Holm-Bonferroni step-down adjusted p-values preserving input key order."""
    if not pvals:
        return {}
    keys = list(pvals.keys())
    m = len(keys)
    ps = np.array([float(pvals[k]) for k in keys], dtype=np.float64)
    order = np.argsort(ps)
    out = np.empty(m, dtype=np.float64)
    rmax = 0.0
    for r, idx in enumerate(order):
        val = min(1.0, float(ps[idx]) * (m - r))
        rmax = max(rmax, val)
        out[idx] = rmax
    return {keys[i]: float(out[i]) for i in range(m)}


def cr1_cluster_1df(
    u_k: np.ndarray,
    h_k: np.ndarray,
    *,
    exact_signflip_max_k: int = 20,
    n_mc: int = 2000,
    seed: int = 20261204,
    rel_h_floor: float = 1e-12,
    abs_h_floor: float = 1e-14,
) -> Dict[str, object]:
    """Few-cluster-valid 1-df inference from per-cluster scores u_k and Fisher info h_k.

    Filters to informative clusters passing both a relative floor
    (``h_k > rel_h_floor * max(h_k)``) and an IEEE-754 numerical-dust floor
    (``h_k > abs_h_floor``) and computes:
      - gamma_hat = sum(u_k) / sum(h_k)
      - K_eff = (sum h_k)^2 / sum(h_k^2)
      - Analytic CR1 cluster SE with small-K correction K / (K - 1)
      - se_conservative = max(se_model, se_cr1) with Student-t(df = K_inf - 1)
      - Exact 2^K Rademacher sign-flip p-value when K_inf <= exact_signflip_max_k,
        else Monte Carlo Rademacher sign-flip p-value with +1/(B+1) continuity floor.
    """
    u_arr = np.asarray(u_k, dtype=np.float64).ravel()
    h_arr = np.asarray(h_k, dtype=np.float64).ravel()
    if u_arr.shape != h_arr.shape:
        raise ValueError(f"u_k and h_k must have identical shape; got {u_arr.shape} vs {h_arr.shape}")

    finite_pos = np.isfinite(h_arr) & (h_arr > 0.0)
    max_h = float(np.max(h_arr[finite_pos])) if np.any(finite_pos) else 0.0
    mask = finite_pos & (h_arr > rel_h_floor * max_h) & (h_arr > abs_h_floor)
    u_inf = u_arr[mask]
    h_inf = h_arr[mask]
    k_inf = int(u_inf.size)
    h_tot = float(h_inf.sum())

    if k_inf < 2 or h_tot <= 0.0:
        return {
            "K_inf": k_inf,
            "K_eff": 0.0,
            "n_pos": int(np.sum(u_inf > 0.0)),
            "too_few_clusters": True,
            "gamma_hat": 0.0,
            "se_model": float("inf"),
            "se_cr1": float("inf"),
            "se_conservative": float("inf"),
            "t_stat": 0.0,
            "df": max(k_inf - 1, 0),
            "p_1s_pos": 1.0,
            "p_2s": 1.0,
            "p_signflip_1s_pos": 1.0,
            "signflip_mode": "insufficient_clusters",
        }

    k_eff = float((h_tot ** 2) / max(float(np.sum(h_inf ** 2)), 1e-18))
    gamma_k = np.divide(u_inf, h_inf, out=np.zeros_like(u_inf), where=h_inf > 1e-18)
    n_pos = int(np.sum(gamma_k > 0.0))
    gamma_hat = float(u_inf.sum() / max(h_tot, 1e-18))
    se_model = 1.0 / math.sqrt(max(h_tot, 1e-18))

    resid = u_inf - gamma_hat * h_inf
    se_cr1 = math.sqrt((k_inf / (k_inf - 1)) * float(np.sum(resid ** 2))) / max(h_tot, 1e-18)
    se_cons = max(se_model, se_cr1)

    t_stat = gamma_hat / max(se_cons, 1e-18)
    df_t = k_inf - 1
    p_1s_pos = float(t_dist.sf(t_stat, df=df_t))
    p_2s = float(2.0 * t_dist.sf(abs(t_stat), df=df_t))

    u_sum = float(u_inf.sum())
    if k_inf <= exact_signflip_max_k:
        n_enum = 1 << k_inf
        idx_bits = np.arange(n_enum, dtype=np.uint32)[:, None]
        shifts = np.arange(k_inf, dtype=np.uint32)[None, :]
        signs = np.where(((idx_bits >> shifts) & 1) == 1, 1.0, -1.0)
        u_perm = signs @ u_inf
        p_signflip = float(np.mean(u_perm >= u_sum - 1e-12))
        sf_mode = f"exact_2^{k_inf}"
    else:
        rng = np.random.default_rng(seed)
        signs = rng.choice([-1.0, 1.0], size=(n_mc, k_inf))
        u_perm = signs @ u_inf
        p_signflip = float((1 + np.sum(u_perm >= u_sum)) / (n_mc + 1))
        sf_mode = f"mc_B{n_mc}"

    return {
        "K_inf": k_inf,
        "K_eff": k_eff,
        "n_pos": n_pos,
        "too_few_clusters": False,
        "gamma_hat": gamma_hat,
        "se_model": se_model,
        "se_cr1": se_cr1,
        "se_conservative": se_cons,
        "t_stat": t_stat,
        "df": df_t,
        "p_1s_pos": p_1s_pos,
        "p_2s": p_2s,
        "p_signflip_1s_pos": p_signflip,
        "signflip_mode": sf_mode,
    }


def tost_equivalence(
    estimate: float,
    se: float,
    margin: float,
    *,
    df: Optional[int] = None,
) -> Dict[str, object]:
    """Two one-sided tests (TOST) for equivalence within ``|theta| < margin``."""
    if margin <= 0.0:
        raise ValueError(f"margin must be positive, got {margin}")
    if se <= 0.0 or not math.isfinite(se):
        return {
            "estimate": float(estimate),
            "se": float(se),
            "margin": float(margin),
            "p_lower": 1.0,
            "p_upper": 1.0,
            "p_tost": 1.0,
            "ci95": [float("-inf"), float("inf")],
            "secondary_2s_p_zero": 1.0,
        }

    t_low = (estimate + margin) / se
    t_high = (estimate - margin) / se
    t_zero = abs(estimate) / se

    if df is None:
        p_low = float(norm.sf(t_low))
        p_high = float(norm.cdf(t_high))
        crit = float(norm.ppf(0.975))
        p_zero = float(2.0 * norm.sf(t_zero))
    else:
        p_low = float(t_dist.sf(t_low, df=df))
        p_high = float(t_dist.cdf(t_high, df=df))
        crit = float(t_dist.ppf(0.975, df=df))
        p_zero = float(2.0 * t_dist.sf(t_zero, df=df))

    return {
        "estimate": float(estimate),
        "se": float(se),
        "margin": float(margin),
        "p_lower": p_low,
        "p_upper": p_high,
        "p_tost": max(p_low, p_high),
        "ci95": [float(estimate - crit * se), float(estimate + crit * se)],
        "secondary_2s_p_zero": p_zero,
    }


def block_sandwich_subspace_test(
    U_blocks: np.ndarray,
    I_tot: Optional[np.ndarray],
    B: np.ndarray,
) -> Dict[str, float]:
    """Block-sandwich chi-squared test of subspace ``B`` (9, d) from per-block scores ``U_blocks`` (K_b, 9).

    Matches ``v03_val_dev_confirmatory.py``'s 50-kb block sandwich convention:
      V_sand = U_blocks^T U_blocks
      u_b = B^T sum_k U_k,  V_b = B^T V_sand B
      T_sand = u_b^T V_b^+ u_b ~ chi^2_rank
    """
    Ub = np.asarray(U_blocks, dtype=np.float64)
    B_mat = np.asarray(B, dtype=np.float64)
    if B_mat.ndim == 1:
        B_mat = B_mat[:, None]

    U_tot = Ub.sum(axis=0)
    V_s = Ub.T @ Ub
    V_s = 0.5 * (V_s + V_s.T)

    u_b = B_mat.T @ U_tot
    V_b = B_mat.T @ V_s @ B_mat
    V_b = 0.5 * (V_b + V_b.T)
    ev = np.linalg.eigvalsh(V_b)
    if len(ev) == 0 or ev[-1] <= 1e-12:
        return {"T_sand": 0.0, "df": 0, "p_sand": 1.0}

    rank = int(np.sum(ev > PINV_RCOND * float(ev[-1])))
    T_sand = float(max(0.0, u_b @ (np.linalg.pinv(V_b, rcond=PINV_RCOND) @ u_b)))
    p_sand = float(chi2.sf(T_sand, df=max(rank, 1))) if rank > 0 else 1.0
    return {"T_sand": T_sand, "df": rank, "p_sand": p_sand}


def block_sandwich_conditional_z(
    U_blocks: np.ndarray,
    I_tot: np.ndarray,
    b_target: np.ndarray,
    B_nuisance: np.ndarray,
    *,
    U_tot: Optional[np.ndarray] = None,
) -> Dict[str, float]:
    """Block-sandwich conditional Z along unit 9-vector ``b_target`` profiling out ``B_nuisance``.

    Matches ``v03_val_dev_confirmatory.py``'s ``H5a``/``H5b`` 50-kb block sandwich estimator:
      B_joint = [b_target, B_nuisance],  c = B_joint @ (B_joint^T I_tot B_joint)^+[:, 0]
      alpha = c^T U_tot,  se_sand = sqrt(c^T (U_blocks^T U_blocks) c),  Z_sand = alpha / se_sand
    """
    Ub = np.asarray(U_blocks, dtype=np.float64)
    I_mat = 0.5 * (np.asarray(I_tot, dtype=np.float64) + np.asarray(I_tot, dtype=np.float64).T)
    b_t = np.asarray(b_target, dtype=np.float64).reshape(9)
    B_n = np.asarray(B_nuisance, dtype=np.float64)
    if B_n.ndim == 1:
        B_n = B_n[:, None]

    B_joint = np.column_stack([b_t, B_n])
    I_j = B_joint.T @ I_mat @ B_joint
    I_j = 0.5 * (I_j + I_j.T)
    ev = np.linalg.eigvalsh(I_j)
    if len(ev) == 0 or ev[-1] <= 1e-12:
        return {"alpha": 0.0, "se_sand": float("inf"), "Z_sand": 0.0, "p_2s_sand": 1.0}

    I_j_inv = np.linalg.pinv(I_j, rcond=PINV_RCOND)
    c_vec = B_joint @ I_j_inv[:, 0]

    u_vec = Ub.sum(axis=0) if U_tot is None else np.asarray(U_tot, dtype=np.float64).reshape(9)
    alpha = float(c_vec @ u_vec)
    V_sand = Ub.T @ Ub
    var_sand = float(c_vec @ V_sand @ c_vec)
    se_sand = math.sqrt(max(var_sand, 1e-18))
    z_sand = alpha / se_sand
    p_2s = float(2.0 * norm.sf(abs(z_sand)))
    return {
        "alpha": alpha,
        "se_sand": se_sand,
        "Z_sand": z_sand,
        "p_2s_sand": p_2s,
    }
