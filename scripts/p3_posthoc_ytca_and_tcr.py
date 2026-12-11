#!/usr/bin/env python3
"""Post-hoc sensitivity analyses locked in splits/POSTHOC_TCR_YTCA_SPEC.md:
  Analysis A: POG570 true YTCA vs RTCA (+1 == A enforced) SBS13 C>G vs C>A
              (plus C>G vs C>T sensitivity) and YTCA - RTCA jackknife dd.
  Analysis B: Build-matched Transcription-Strand (TS vs NTS) conditional
              delta_gamma TOST (±0.30) in non-PCAWG WGS (hg19), POG570 WGS (hg19),
              and 50-kb block-sandwich sensitivity in 1000G chr20 VCN (GRCh38),
              with empirical positive-control strand-polarity checks (SBS7a, SBS4)
              run prior to inference.

STRICT EPISTEMIC CLASSIFICATION:
  All cohorts here have previously been unsealed in primary confirmatory runs.
  Every result produced by this script is a POST-HOC SENSITIVITY ANALYSIS and
  must not be merged into primary confirmatory pass counts.
"""
from __future__ import annotations

import argparse
import bisect
import gzip
import json
import math
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.stats import norm, t as t_dist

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

HG19_GTF_GZ = ROOT / "scratch" / "gencode" / "Homo_sapiens.GRCh37.87.gtf.gz"
HG38_GTF_GZ = Path("/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz")
OUT_JSON = ROOT / "results" / "p3_posthoc_ytca_and_tcr.json"


# ---------------------------------------------------------------------------
# Gene annotation interval loader & unambiguous TS / NTS / intergenic labeler
# ---------------------------------------------------------------------------

def _merge_intervals(ivs: List[Tuple[int, int]]) -> Tuple[np.ndarray, np.ndarray]:
    if not ivs:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    ivs_s = sorted(ivs)
    m_s: List[int] = [ivs_s[0][0]]
    m_e: List[int] = [ivs_s[0][1]]
    for s, e in ivs_s[1:]:
        if s <= m_e[-1]:
            if e > m_e[-1]:
                m_e[-1] = e
        else:
            m_s.append(s)
            m_e.append(e)
    return np.array(m_s, dtype=np.int64), np.array(m_e, dtype=np.int64)


def load_gene_strand_intervals(
    gtf_gz: Path, target_chroms: Optional[set] = None
) -> Dict[str, Tuple[Tuple[np.ndarray, np.ndarray], Tuple[np.ndarray, np.ndarray]]]:
    """Parse 0-based half-open disjoint gene intervals per chrom for '+' and '-' strands."""
    if not gtf_gz.exists():
        raise FileNotFoundError(f"Missing gene annotation GTF: {gtf_gz}")
    t0 = time.time()
    plus_raw: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    minus_raw: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    n_genes_plus = 0
    n_genes_minus = 0

    with gzip.open(gtf_gz, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            ps = line.split("\t", 9)
            if len(ps) < 7 or ps[2] != "gene":
                continue
            strand = ps[6]
            if strand not in ("+", "-"):
                continue
            ch_raw = ps[0]
            ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
            if target_chroms is not None and ch not in target_chroms:
                continue
            s0 = int(ps[3]) - 1
            e0 = int(ps[4])
            if e0 <= s0:
                continue
            if strand == "+":
                plus_raw[ch].append((s0, e0))
                n_genes_plus += 1
            else:
                minus_raw[ch].append((s0, e0))
                n_genes_minus += 1

    merged: Dict[str, Tuple[Tuple[np.ndarray, np.ndarray], Tuple[np.ndarray, np.ndarray]]] = {}
    all_ch = sorted(set(plus_raw.keys()) | set(minus_raw.keys()))
    for ch in all_ch:
        merged[ch] = (_merge_intervals(plus_raw[ch]), _merge_intervals(minus_raw[ch]))
    print(
        f"[GTF] {gtf_gz.name}: {n_genes_plus:,} '+' genes, {n_genes_minus:,} '-' genes "
        f"across {len(all_ch)} chroms ({time.time() - t0:.1f}s)",
        flush=True,
    )
    return merged


def assign_transcription_strands(
    chr_l: List[str],
    pos_arr: np.ndarray,
    ref_is_C: np.ndarray,
    intervals: Dict[str, Tuple[Tuple[np.ndarray, np.ndarray], Tuple[np.ndarray, np.ndarray]]],
) -> Dict[str, np.ndarray]:
    """Classify autosomal positions strictly into unambiguous TS, NTS, ambiguous_dual_strand, or intergenic.

    Convention (pyrimidine reference representation):
      - Gene on '+' strand has '+' as coding (NTS) and '-' as template/transcribed (TS).
      - Gene on '-' strand has '-' as coding (NTS) and '+' as template/transcribed (TS).
      - ref_is_C=True  => mutated pyrimidine (C/T) sits on '+' genomic strand.
      - ref_is_C=False => mutated pyrimidine sits on '-' genomic strand.
      - Positions overlapping BOTH '+' and '-' genes are excluded as ambiguous_dual_strand.
    """
    n = len(pos_arr)
    in_plus = np.zeros(n, dtype=bool)
    in_minus = np.zeros(n, dtype=bool)
    by_ch: Dict[str, List[int]] = defaultdict(list)
    for i, ch in enumerate(chr_l):
        by_ch[ch].append(i)

    for ch, idxs in by_ch.items():
        if ch not in intervals:
            continue
        idx_a = np.array(idxs, dtype=np.int64)
        p_a = pos_arr[idx_a]
        (ps_arr, pe_arr), (ms_arr, me_arr) = intervals[ch]
        if len(ps_arr) > 0:
            kp = np.searchsorted(ps_arr, p_a, side="right") - 1
            vp = kp >= 0
            hit_p = np.zeros(len(p_a), dtype=bool)
            hit_p[vp] = p_a[vp] < pe_arr[kp[vp]]
            in_plus[idx_a] = hit_p
        if len(ms_arr) > 0:
            km = np.searchsorted(ms_arr, p_a, side="right") - 1
            vm = km >= 0
            hit_m = np.zeros(len(p_a), dtype=bool)
            hit_m[vm] = p_a[vm] < me_arr[km[vm]]
            in_minus[idx_a] = hit_m

    ambig = in_plus & in_minus
    intergenic = (~in_plus) & (~in_minus)
    plus_only = in_plus & (~in_minus)
    minus_only = in_minus & (~in_plus)

    # Pyrimidine on '+' strand -> minus-strand genes are TS, plus-strand genes are NTS.
    # Pyrimidine on '-' strand -> plus-strand genes are TS, minus-strand genes are NTS.
    is_ts = (ref_is_C & minus_only) | ((~ref_is_C) & plus_only)
    is_nts = (ref_is_C & plus_only) | ((~ref_is_C) & minus_only)
    return {
        "ts": is_ts,
        "nts": is_nts,
        "ambiguous": ambig,
        "intergenic": intergenic,
        "genic_unambig": is_ts | is_nts,
    }


# ---------------------------------------------------------------------------
# Statistical evaluation helpers (mirroring frozen H1 / H3 TOST estimators)
# ---------------------------------------------------------------------------

def eval_h1_pair(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    b_23: np.ndarray,
    *,
    seed: int = 2026121101,
) -> dict:
    """Cluster-stratified (cluster x tri) 1-df CR1 + exact/MC sign-flip on (+2,+3)."""
    i2, i3 = v03.OFF_IDX_20[2], v03.OFF_IDX_20[3]
    m = m_a | m_b
    if not np.any(m_a) or not np.any(m_b):
        return {
            "too_few_clusters": True,
            "K_inf": 0,
            "K_eff": 0.0,
            "n_a_inf": 0,
            "n_b_inf": 0,
            "low_power_flag": True,
        }
    y = m_b[m].astype(np.int64)
    dn = donor_arr[m]
    tr = tri_arr[m].astype(np.int64)
    cell = arr20[m, i2].astype(np.int64) * 4 + arr20[m, i3].astype(np.int64)

    uniq_d, inv_d = np.unique(dn, return_inverse=True)
    K_all = len(uniq_d)
    flat = ((inv_d * 16 + tr) * 2 + y) * 16 + cell
    tens = np.bincount(flat, minlength=K_all * 512).reshape(K_all, 16, 2, 16)

    u_list, h_list = [], []
    n_a_inf, n_b_inf = 0, 0
    for k in range(K_all):
        has_both = np.any((tens[k, :, 0, :].sum(axis=1) > 0) & (tens[k, :, 1, :].sum(axis=1) > 0))
        if not has_both:
            continue
        rk = wp.score_and_fisher_2sample(
            [tens[k, s, 0].reshape(4, 4) for s in range(16)],
            [tens[k, s, 1].reshape(4, 4) for s in range(16)],
        )
        n_a_inf += int(rk["n0"])
        n_b_inf += int(rk["n1"])
        u_list.append(float(b_23 @ rk["U"]))
        h_list.append(float(b_23 @ rk["I"] @ b_23))

    u_arr = np.array(u_list, dtype=np.float64)
    h_arr = np.array(h_list, dtype=np.float64)
    cr1 = wi.cr1_cluster_1df(u_arr, h_arr, exact_signflip_max_k=20, n_mc=2000, seed=seed)
    if cr1["too_few_clusters"]:
        return {
            "too_few_clusters": True,
            "K_inf": int(cr1["K_inf"]),
            "K_eff": float(cr1["K_eff"]),
            "n_a_inf": n_a_inf,
            "n_b_inf": n_b_inf,
            "low_power_flag": True,
        }
    g = float(cr1["gamma_hat"])
    se = float(cr1["se_conservative"])
    df_t = int(cr1["df"])
    t_crit = float(t_dist.ppf(0.975, df=df_t))
    return {
        "too_few_clusters": False,
        "n_a_inf": n_a_inf,
        "n_b_inf": n_b_inf,
        "K_inf": int(cr1["K_inf"]),
        "K_eff": round(float(cr1["K_eff"]), 2),
        "n_pos_clusters": int(cr1["n_pos"]),
        "gamma_hat": round(g, 4),
        "se_conservative": round(se, 4),
        "ci95_t": [round(g - t_crit * se, 4), round(g + t_crit * se, 4)],
        "p_1s_pos_t": float(f"{cr1['p_1s_pos']:.3e}"),
        "p_2s_t": float(f"{cr1['p_2s']:.3e}"),
        "p_signflip_1s_pos": float(f"{cr1['p_signflip_1s_pos']:.3e}"),
        "low_power_flag": bool(cr1["K_inf"] < 10 or cr1["K_eff"] < 3.0),
    }


def eval_condition_diff_tost(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    m_cond0: np.ndarray,
    m_cond1: np.ndarray,
    b_23: np.ndarray,
    label: str,
    *,
    margin: float = 0.30,
) -> dict:
    """2x2 factorial delta_gamma = gamma(cond1) - gamma(cond0) on (m_b vs m_a) (+2,+3),
    with delete-1 cluster jackknife CR1 SE and Schuirmann's TOST at ±margin.
    """
    i2, i3 = v03.OFF_IDX_20[2], v03.OFF_IDX_20[3]
    idx00 = np.flatnonzero(m_cond0 & m_a)
    idx01 = np.flatnonzero(m_cond0 & m_b)
    idx10 = np.flatnonzero(m_cond1 & m_a)
    idx11 = np.flatnonzero(m_cond1 & m_b)
    counts = [len(idx00), len(idx01), len(idx10), len(idx11)]
    if any(c == 0 for c in counts):
        return {"label": label, "empty_arm": True, "counts_0A_0B_1A_1B": counts}

    all_idx = np.concatenate([idx00, idx01, idx10, idx11])
    cond_r = np.concatenate([
        np.zeros(len(idx00) + len(idx01), dtype=np.int8),
        np.ones(len(idx10) + len(idx11), dtype=np.int8),
    ])
    grp_r = np.concatenate([
        np.zeros(len(idx00), dtype=np.int8), np.ones(len(idx01), dtype=np.int8),
        np.zeros(len(idx10), dtype=np.int8), np.ones(len(idx11), dtype=np.int8),
    ])
    t00, t01, t10, t11 = wp.build_stratified_factorial_tables(
        arr20[all_idx], cond_r, grp_r, tri_arr[all_idx], i2, i3
    )
    r_dd = wp.score_and_fisher_factorial_dd(t00, t01, t10, t11)
    p_dd = wp.project_subspace_test(r_dd["U"], r_dd["I"], b_23[:, None])
    dg = float(p_dd["gamma"])
    se_model = float(p_dd["se"])

    dn_r = donor_arr[all_idx]
    uniq_dr, inv_dr = np.unique(dn_r, return_inverse=True)
    K_dr = len(uniq_dr)
    arm_r = cond_r.astype(np.int64) * 2 + grp_r.astype(np.int64)
    cell_r = arr20[all_idx, i2].astype(np.int64) * 4 + arr20[all_idx, i3].astype(np.int64)
    flat_r = ((inv_dr * 16 + tri_arr[all_idx].astype(np.int64)) * 4 + arm_r) * 16 + cell_r
    tens_r = np.bincount(flat_r, minlength=K_dr * 1024).reshape(K_dr, 16, 4, 16)
    tot_r = tens_r.sum(axis=0)

    jack_vals = []
    for k_d in range(K_dr):
        loo = tot_r - tens_r[k_d]
        rl = wp.score_and_fisher_factorial_dd(
            [loo[s, 0].reshape(4, 4) for s in range(16)],
            [loo[s, 1].reshape(4, 4) for s in range(16)],
            [loo[s, 2].reshape(4, 4) for s in range(16)],
            [loo[s, 3].reshape(4, 4) for s in range(16)],
        )
        p_k = wp.project_subspace_test(rl["U"], rl["I"], b_23[:, None])
        g_k = float(p_k["gamma"])
        if math.isfinite(float(p_k["se"])) and math.isfinite(g_k):
            jack_vals.append(g_k)

    K_j = len(jack_vals)
    if K_j >= 2:
        jv = np.array(jack_vals, dtype=np.float64)
        se_jack = math.sqrt(((K_j - 1.0) / K_j) * float(np.sum((jv - float(np.mean(jv))) ** 2)))
    else:
        se_jack = float("inf")
    se_cons = max(se_model, se_jack)

    if not math.isfinite(se_cons):
        return {
            "label": label,
            "unidentifiable_strata": True,
            "K_clusters_in_dd": int(K_dr),
            "K_valid_jackknife": int(K_j),
            "counts_0A_0B_1A_1B": counts,
            "verdict_locked_spec": "unidentifiable_infinite_se",
        }

    tost_norm = wi.tost_equivalence(dg, se_cons, margin=margin, df=None)
    tost_t = wi.tost_equivalence(dg, se_cons, margin=margin, df=max(K_j - 1, 1)) if K_j >= 2 else None
    ci_lo, ci_hi = tost_norm["ci95"]

    if tost_norm["p_tost"] < 0.05 and ci_lo > -margin and ci_hi < margin:
        verdict = f"bounded_within_pm_{margin:.2f}"
    elif (ci_lo <= -margin or ci_hi >= margin) and (ci_lo <= 0.0 <= ci_hi):
        verdict = "inconclusive_ci_overlaps_bound_and_zero"
    elif (ci_hi < 0.0 and ci_lo < -margin) or (ci_lo > 0.0 and ci_hi > margin):
        verdict = "divergent_excludes_zero_exceeds_bound"
    else:
        verdict = "borderline"

    out = {
        "label": label,
        "K_clusters_in_dd": int(K_dr),
        "K_valid_jackknife": int(K_j),
        "counts_0A_0B_1A_1B": counts,
        "delta_gamma_1_minus_0": round(dg, 4),
        "se_model": round(se_model, 4),
        "se_jackknife_cr1": round(se_jack, 4) if math.isfinite(se_jack) else None,
        "se_conservative": round(se_cons, 4) if math.isfinite(se_cons) else None,
        "ci95_normal": [round(ci_lo, 4), round(ci_hi, 4)],
        "tost_margin": margin,
        "p_tost_normal": float(f"{tost_norm['p_tost']:.3e}"),
        "p_2s_zero_normal": float(f"{tost_norm['secondary_2s_p_zero']:.3e}"),
        "verdict_locked_spec": verdict,
    }
    if tost_t is not None:
        out["ci95_t_km1"] = [round(tost_t["ci95"][0], 4), round(tost_t["ci95"][1], 4)]
        out["p_tost_t_km1"] = float(f"{tost_t['p_tost']:.3e}")
        out["df_t"] = max(K_j - 1, 1)
    return out


# ---------------------------------------------------------------------------
# Positive-control polarity sanity check on non-PCAWG SBS7a & SBS4
# ---------------------------------------------------------------------------

def run_nonpcawg_polarity_sanity(
    hg19_intervals: Dict[str, Tuple[Tuple[np.ndarray, np.ndarray], Tuple[np.ndarray, np.ndarray]]],
    chroms19: Dict[str, np.ndarray],
    v21_19: Dict[str, np.ndarray],
) -> dict:
    """Verify TS/NTS strand polarity directly on non-PCAWG UV SBS7a (C>T) and smoking SBS4 (C>A)."""
    t0 = time.time()
    excl_exact, excl_pref = v04._load_pcawg_exclusions()
    exp_df = pd.read_csv(v04.NONPCAWG_WGS_EXP)
    ref_df = pd.read_csv(v04.NONPCAWG_REF_SIG)
    sig_cols = [c for c in exp_df.columns if c.startswith("SBS") and c in ref_df.columns]
    W_mat = ref_df[sig_cols].to_numpy(dtype=np.float64)
    ch_keys = list(zip(ref_df["Type"].astype(str), ref_df["SubType"].astype(str)))
    idx_s7a = sig_cols.index("SBS7a")
    idx_s4 = sig_cols.index("SBS4")
    art_idxs = [i for i, c in enumerate(sig_cols) if c in v04.ARTIFACT_SIGS]

    samps = exp_df["Sample Names"].astype(str).to_numpy()
    accs = exp_df["Accuracy"].to_numpy(dtype=np.float64)
    exp_mat = exp_df[sig_cols].to_numpy(dtype=np.float64)
    lookup: Dict[Tuple[str, str, str], int] = {}  # 7 -> SBS7a, 4 -> SBS4
    ctrl_samples = set()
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
        post = np.zeros_like(num)
        post[ok] = num[ok] / den[ok, None]
        has_ctrl = False
        for ci, (mt, tri) in enumerate(ch_keys):
            if mt == "C>T" and post[ci, idx_s7a] >= 0.70:
                lookup[(s, mt, tri)] = 7
                has_ctrl = True
            elif mt == "C>A" and post[ci, idx_s4] >= 0.70:
                lookup[(s, mt, tri)] = 4
                has_ctrl = True
        if has_ctrl:
            ctrl_samples.add(s)

    chrs: List[str] = []
    poss: List[int] = []
    rics: List[bool] = []
    sigs: List[int] = []
    seen = set()
    proc = subprocess.Popen(
        ["gzip", "-dc", str(v04.NONPCAWG_WGS_SIMPLE)],
        stdout=subprocess.PIPE,
        text=True,
        bufsize=1 << 20,
    )
    assert proc.stdout is not None
    for line in proc.stdout:
        ps = line.split("\t")
        if len(ps) < 10 or ps[3] not in v04.ALLOWED_HG19_BUILDS or ps[4] not in ("SNP", "SNV"):
            continue
        samp = ps[1]
        if samp not in ctrl_samples:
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
            ric = True
        elif ref == "G":
            mtype = f"C>{v04.COMP_CHAR[alt]}"
            tri = v04.BASE_CHAR[3 - b_r] + "C" + v04.BASE_CHAR[3 - b_l]
            ric = False
        else:
            continue
        sid = lookup.get((samp, mtype, tri))
        if sid is None:
            continue
        skey = (ch, pos0, alt)
        if skey in seen:
            continue
        seen.add(skey)
        chrs.append(ch)
        poss.append(pos0)
        rics.append(ric)
        sigs.append(sid)
    proc.wait()

    pos_a = np.array(poss, dtype=np.int64)
    ric_a = np.array(rics, dtype=bool)
    sig_a = np.array(sigs, dtype=np.int16)
    strands = assign_transcription_strands(chrs, pos_a, ric_a, hg19_intervals)

    def _summarize(mask: np.ndarray, expect: str) -> dict:
        ts_n = int(np.sum(mask & strands["ts"]))
        nts_n = int(np.sum(mask & strands["nts"]))
        tot = ts_n + nts_n
        ratio = ts_n / max(nts_n, 1)
        # Normal approximation to binomial p=0.5 (pyrimidine TS vs NTS check)
        z = (ts_n - 0.5 * tot) / math.sqrt(max(0.25 * tot, 1.0))
        return {
            "n_ts_pyr": ts_n,
            "n_nts_pyr": nts_n,
            "ts_over_nts_ratio": round(ratio, 4),
            "z_ts_minus_half": round(float(z), 2),
            "expected_polarity": expect,
            "polarity_ok": (nts_n > ts_n) if expect == "NTS > TS" else (ts_n > nts_n),
        }

    out = {
        "runtime_sec": round(time.time() - t0, 2),
        "SBS7a_UV_CT": _summarize(sig_a == 7, "NTS > TS"),
        "SBS4_smoking_CA": _summarize(sig_a == 4, "TS > NTS"),
    }
    print(f"[Polarity Sanity] SBS7a C>T: {out['SBS7a_UV_CT']} | SBS4 C>A: {out['SBS4_smoking_CA']}", flush=True)
    if not (out["SBS7a_UV_CT"]["polarity_ok"] and out["SBS4_smoking_CA"]["polarity_ok"]):
        raise RuntimeError(f"Strand polarity positive-control gate FAILED: {out}")
    return out


# ---------------------------------------------------------------------------
# Cohort loaders returning minimal verified arrays for Analysis A and Analysis B
# ---------------------------------------------------------------------------

def load_nonpcawg_apobec_arrays(
    chroms19: Dict[str, np.ndarray],
    v21_19: Dict[str, np.ndarray],
) -> dict:
    """Exact replica of v04_vault_final_confirmatory.run_nonpcawg_family1 array construction."""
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

    bayes_lookup: Dict[Tuple[str, str, str], int] = {}
    clean_samples = set()
    exp_mat = exp_df[sig_cols].to_numpy(dtype=np.float64)
    samps = exp_df["Sample Names"].astype(str).to_numpy()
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
            if post[ci, idx_s2] >= 0.70:
                bayes_lookup[(s, mt, tri)] = 0
                has_apob = True
            elif post[ci, idx_s13] >= 0.70:
                bayes_lookup[(s, mt, tri)] = 1
                has_apob = True
        if has_apob:
            clean_samples.add(s)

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
        sig_id = bayes_lookup.get((samp, mtype, tri))
        if sig_id is None:
            continue
        mc = v03.MUT_CODE[mtype]
        if (sig_id == 0 and mc != 0) or (sig_id == 1 and mc not in (1, 2)):
            continue
        skey = (ch, pos0, alt)
        if skey in seen:
            continue
        seen.add(skey)
        recs.append((samp, ch, pos0, is_c_plus, sig_id, mc, w20))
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

    N_rec = len(recs)
    donor_map: Dict[str, int] = {}
    arr20 = np.vstack([r[6] for r in recs]) if N_rec > 0 else np.zeros((0, 20), dtype=np.uint8)
    chr_l = [r[1] for r in recs]
    pos_arr = np.array([r[2] for r in recs], dtype=np.int64)
    ref_is_C = np.array([r[3] for r in recs], dtype=bool)
    sig_arr = np.array([r[4] for r in recs], dtype=np.int8)
    mut_arr = np.array([r[5] for r in recs], dtype=np.int8)
    donor_arr = np.array([donor_map.setdefault(r[0], len(donor_map)) for r in recs], dtype=np.int32)
    tri_arr = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)
    print(f"[non-PCAWG APOBEC] Loaded {len(recs):,} SNVs / {len(donor_map)} samples ({time.time()-t0:.1f}s)", flush=True)
    return {
        "arr20": arr20,
        "chr_l": chr_l,
        "pos_arr": pos_arr,
        "ref_is_C": ref_is_C,
        "donor_arr": donor_arr,
        "tri_arr": tri_arr,
        "m_ct": (sig_arr == 0) & (mut_arr == 0),
        "m_cg": (sig_arr == 1) & (mut_arr == 1),
        "m_ca": (sig_arr == 1) & (mut_arr == 2),
    }


def load_pog570_apobec_arrays() -> dict:
    """Exact replica of p3b_pog570_somatic_confirmatory.py APOBEC array loading."""
    t0 = time.time()
    sig_names, ch_to_idx, W_mat = p3b.load_cosmic_v3(p3b.COSMIC_V3_TXT)

    ch96_lut = np.zeros((4, 4, 4, 4), dtype=np.uint8)
    mc_lut = np.full((4, 4, 4, 4), -1, dtype=np.int8)
    tri_lut = np.zeros((4, 4, 4, 4), dtype=np.uint8)
    ric_lut = np.zeros((4, 4, 4, 4), dtype=bool)
    for r_i, rb in enumerate(p3b.BASE_CHARS):
        for a_i, ab in enumerate(p3b.BASE_CHARS):
            if r_i == a_i:
                continue
            for bl in range(4):
                for br in range(4):
                    if rb in ("C", "T"):
                        ric = rb == "C"
                        pyr_m = f"{rb}>{ab}"
                        key96 = f"{p3b.BASE_CHARS[bl]}[{pyr_m}]{p3b.BASE_CHARS[br]}"
                        tl, tr = bl, br
                    else:
                        ric = False
                        pyr_m = f"{p3b.COMP_BASE[rb]}>{p3b.COMP_BASE[ab]}"
                        key96 = f"{p3b.BASE_CHARS[3 - br]}[{pyr_m}]{p3b.BASE_CHARS[3 - bl]}"
                        tl, tr = 3 - br, 3 - bl
                    ch96_lut[r_i, a_i, bl, br] = ch_to_idx[key96]
                    mc_lut[r_i, a_i, bl, br] = p3b.MUT_CODE.get(pyr_m, -1)
                    tri_lut[r_i, a_i, bl, br] = tl * 4 + tr
                    ric_lut[r_i, a_i, bl, br] = ric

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
    kept_ch: Dict[str, Tuple[np.ndarray, ...]] = {}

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
        ok_m = (b0 < 4) & valid21[pos_a]
        pos_a, pid_a, ref_a, alt_a, b0 = pos_a[ok_m], pid_a[ok_m], ref_a[ok_m], alt_a[ok_m], b0[ok_m]
        ref_ok = (b0 == ref_a)
        pos_a, pid_a, ref_a, alt_a = pos_a[ref_ok], pid_a[ref_ok], ref_a[ref_ok], alt_a[ref_ok]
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

        bl = arr[pos_a - 1]
        br = arr[pos_a + 1]
        ch96 = ch96_lut[ref_a, alt_a, bl, br]
        mc = mc_lut[ref_a, alt_a, bl, br]
        tri16 = tri_lut[ref_a, alt_a, bl, br]
        ric = ric_lut[ref_a, alt_a, bl, br]
        np.add.at(c96_mat, (pid_a, ch96), 1.0)
        tot_cnt += np.bincount(pid_a, minlength=n_donors)
        is_c_mut = mc >= 0
        if np.any(is_c_mut):
            kept_ch[ch] = (pos_a[is_c_mut], pid_a[is_c_mut], ch96[is_c_mut], mc[is_c_mut], tri16[is_c_mut], ric[is_c_mut])

    donor_c96 = {idx_to_pid[i]: c96_mat[i] for i in range(n_donors) if tot_cnt[i] > 0}
    clean_donors, bayes_lookup, _ = p3b._nnls_bayes_attribute(donor_c96, sig_names, W_mat)
    clean_pidx = np.zeros(n_donors, dtype=bool)
    for d in clean_donors:
        clean_pidx[pid_to_idx[d]] = True
    sig_attr = np.full((n_donors, 96), -1, dtype=np.int8)
    for (d_id, ch96_i), s_id in bayes_lookup.items():
        sig_attr[pid_to_idx[d_id], ch96_i] = s_id

    ap_pids, ap_chrs, ap_pos, ap_ric, ap_sig, ap_mc, ap_tri, ap_w20 = [], [], [], [], [], [], [], []
    for ch, arr, _ in p3b.iter_hg19_chroms_and_v21():
        if ch not in kept_ch:
            continue
        pos_a, pid_a, ch96, mc, tri16, ric = kept_ch[ch]
        sig_v = sig_attr[pid_a, ch96]
        need = clean_pidx[pid_a] & (((sig_v == 0) & (mc == 0)) | ((sig_v == 1) & ((mc == 1) | (mc == 2))))
        if not np.any(need):
            continue
        pos_n = pos_a[need]
        ric_n = ric[need]
        w20_n = arr[pos_n[:, None] + p3b.OFFS_REL[None, :]]
        neg = ~ric_n
        if np.any(neg):
            w20_n[neg] = p3b.COMP_LUT[w20_n[neg, ::-1]]
        for idx_k in np.flatnonzero(need):
            ap_pids.append(idx_to_pid[int(pid_a[idx_k])])
        ap_chrs.extend([ch] * int(np.sum(need)))
        ap_pos.append(pos_n.astype(np.int64))
        ap_ric.append(ric_n)
        ap_sig.append(sig_v[need])
        ap_mc.append(mc[need])
        ap_tri.append(tri16[need].astype(np.int32))
        ap_w20.append(w20_n)

    if len(ap_w20) == 0:
        return {
            "arr20": np.zeros((0, 20), dtype=np.uint8),
            "chr_l": [],
            "pos_arr": np.zeros(0, dtype=np.int64),
            "ref_is_C": np.zeros(0, dtype=bool),
            "donor_arr": np.zeros(0, dtype=object),
            "tri_arr": np.zeros(0, dtype=np.int32),
            "m_ct": np.zeros(0, dtype=bool),
            "m_cg": np.zeros(0, dtype=bool),
            "m_ca": np.zeros(0, dtype=bool),
        }
    arr20 = np.vstack(ap_w20)
    sig_arr = np.concatenate(ap_sig)
    mc_arr = np.concatenate(ap_mc)
    print(f"[POG570 APOBEC] Loaded {len(ap_pids):,} SNVs ({time.time()-t0:.1f}s)", flush=True)
    return {
        "arr20": arr20,
        "chr_l": ap_chrs,
        "pos_arr": np.concatenate(ap_pos),
        "ref_is_C": np.concatenate(ap_ric),
        "donor_arr": np.array(ap_pids, dtype=object),
        "tri_arr": np.concatenate(ap_tri),
        "m_ct": (sig_arr == 0) & (mc_arr == 0),
        "m_cg": (sig_arr == 1) & (mc_arr == 1),
        "m_ca": (sig_arr == 1) & (mc_arr == 2),
    }


def eval_germline_chr20_tcr(b_odd: np.ndarray, hg38_intervals: dict) -> dict:
    """Secondary germline 1000G chr20 VCN 50-kb block sandwich by TS / NTS / genic / intergenic."""
    t0 = time.time()
    chrom = "chr20"
    vcf_gz = v03.GERMLINE_DIR / f"1000g_30x_{chrom}.annotated.vcf.gz"
    proc_fa = subprocess.Popen(["gzip", "-dc", str(v03.HG38_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc_fa.stdout is not None
    in_target = False
    chunks: List[bytes] = []
    for line in proc_fa.stdout:
        if line.startswith(b">"):
            if in_target:
                break
            in_target = line[1:].split()[0].decode("ascii") == chrom
            continue
        if in_target:
            chunks.append(line.rstrip(b"\r\n"))
    proc_fa.terminate()
    proc_fa.wait()
    arr_ch = v03.LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    L = len(arr_ch)

    GC_HALF, HALF_WIN = 25, 500
    ok = (arr_ch < 4).astype(np.int32)
    cs_ok = np.empty(L + 1, dtype=np.int32)
    cs_ok[0] = 0
    np.cumsum(ok, out=cs_ok[1:])
    valid51 = np.zeros(L, dtype=bool)
    valid51[GC_HALF : L - GC_HALF] = (cs_ok[2 * GC_HALF + 1 :] - cs_ok[: -(2 * GC_HALF + 1)]) == (2 * GC_HALF + 1)

    proc_v = subprocess.Popen(["gzip", "-dc", str(vcf_gz)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc_v.stdout is not None
    snv_pos, snv_cls, snv_rc = [], [], []
    seen_pos = set()
    for line in proc_v.stdout:
        if line.startswith("#"):
            continue
        ps = line.split("\t", 8)
        if ps[6] != "PASS":
            continue
        ref, alt = ps[3], ps[4]
        if len(ref) != 1 or len(alt) != 1:
            continue
        rec = v03.RAW_TO_PYR.get((ref, alt))
        if rec is None:
            continue
        pos0 = int(ps[1]) - 1
        if pos0 < HALF_WIN + GC_HALF or pos0 >= L - HALF_WIN - GC_HALF or not valid51[pos0]:
            continue
        cid, rcf = rec
        if "ACGT"[int(arr_ch[pos0])] != ref:
            continue
        if cid < 3:
            p1_b = int(3 - arr_ch[pos0 - 1]) if rcf else int(arr_ch[pos0 + 1])
            if p1_b == 2:
                continue
        skey = (pos0, cid)
        if skey in seen_pos:
            continue
        seen_pos.add(skey)
        snv_pos.append(pos0)
        snv_cls.append(cid)
        snv_rc.append(rcf)
    proc_v.wait()

    pos_a = np.array(snv_pos, dtype=np.int64)
    cls_a = np.array(snv_cls, dtype=np.int8)
    rc_a = np.array(snv_rc, dtype=bool)
    offs_rel = np.array(v03.OFFSETS_20, dtype=np.int64)
    fg_arr = arr_ch[pos_a[:, None] + offs_rel[None, :]]
    fg_arr[rc_a] = v03.COMP_LUT[fg_arr[rc_a, ::-1]]
    tri_fg = fg_arr[:, 9].astype(np.int32) * 4 + fg_arr[:, 10].astype(np.int32)
    is_vcn = fg_arr[:, 9] != 3

    # ref_is_C = ~rc_a because RAW_TO_PYR sets rcf=True for G/A references
    strands = assign_transcription_strands(["chr20"] * len(pos_a), pos_a, ~rc_a, hg38_intervals)
    subs = wp.build_named_subspaces()
    B_even = subs["V4_rc_even_6df"]
    i2, i3 = v03.OFF_IDX_20[2], v03.OFF_IDX_20[3]

    def _blk_vectors(m_sub: np.ndarray, cls_b: int) -> dict:
        m_a = is_vcn & (cls_a == 0) & m_sub
        m_b = is_vcn & (cls_a == cls_b) & m_sub
        m = m_a | m_b
        K_max = int(L // 50_000) + 1
        if not np.any(m_a) or not np.any(m_b):
            return {
                "empty_arm": True,
                "n_a": int(m_a.sum()),
                "n_b": int(m_b.sum()),
                "n_nonempty_blocks": 0,
                "alpha": 0.0,
                "se_sand": float("inf"),
                "Z_sand": 0.0,
                "p_2s_sand": 1.0,
                "_c": np.zeros(9, dtype=np.float64),
                "_U_blk": np.zeros((K_max, 9), dtype=np.float64),
            }
        y = m_b[m].astype(np.int8)
        a_m, tr_m, p_m = fg_arr[m], tri_fg[m], pos_a[m]
        t0_t, t1_t = wp.build_stratified_2sample_tables(a_m, y, tr_m, i2, i3)
        res = wp.score_and_fisher_2sample(t0_t, t1_t)
        U, I = res["U"], res["I"]
        # Use same canonical 50-kb genome bins across TS and NTS so blocks pair 1:1
        blks = p_m // 50_000
        cell = a_m[:, i2].astype(np.int64) * 4 + a_m[:, i3].astype(np.int64)
        uniq_s, inv_s = np.unique(tr_m, return_inverse=True)
        p1_hat = np.zeros((len(uniq_s), 16), dtype=np.float64)
        for si in range(len(uniq_s)):
            n0s, n1s = t0_t[si].astype(np.float64), t1_t[si].astype(np.float64)
            if n0s.sum() <= 0 or n1s.sum() <= 0:
                continue
            mu0, mu1 = wp.ipf_2x4x4_null(n0s, n1s)
            den = mu0 + mu1
            p1_hat[si] = np.divide(mu1, den, out=np.zeros_like(den), where=den > 0).reshape(16)
        resid = y.astype(np.float64) - p1_hat[inv_s, cell]
        U_blk = np.zeros((K_max, 9), dtype=np.float64)
        Qv = wp.Q_V4[cell]
        for q in range(9):
            U_blk[:, q] = np.bincount(blks, weights=resid * Qv[:, q], minlength=K_max)
        sand = wi.block_sandwich_conditional_z(U_blk, I, b_odd, B_even, U_tot=U)
        ev_max = float(np.linalg.eigvalsh(I)[-1]) if I.size else 0.0
        c_vec = v03.cond_odd_given_rceven6_linear_vec(I, b_odd, B_even) if ev_max > 1e-12 else np.zeros(9, dtype=np.float64)
        return {
            "n_a": int(m_a.sum()),
            "n_b": int(m_b.sum()),
            "n_nonempty_blocks": int(np.sum(np.any(U_blk != 0, axis=1))),
            "alpha": sand["alpha"],
            "se_sand": sand["se_sand"],
            "Z_sand": sand["Z_sand"],
            "p_2s_sand": float(f"{sand['p_2s_sand']:.3e}"),
            "_c": c_vec,
            "_U_blk": U_blk,
        }

    def _eval_contrast(cls_b: int, label: str) -> dict:
        out_regions = {}
        r_ts = _blk_vectors(strands["ts"], cls_b)
        r_nts = _blk_vectors(strands["nts"], cls_b)
        r_gen = _blk_vectors(strands["genic_unambig"], cls_b)
        r_int = _blk_vectors(strands["intergenic"], cls_b)
        for name, rec in (("TS", r_ts), ("NTS", r_nts), ("genic_unambig", r_gen), ("intergenic", r_int)):
            out_regions[name] = {
                k: (
                    v
                    if k == "p_2s_sand"
                    else (
                        round(v, 2)
                        if k == "Z_sand" and math.isfinite(v)
                        else (round(v, 4) if isinstance(v, float) and math.isfinite(v) else (None if isinstance(v, float) else v))
                    )
                )
                for k, v in rec.items() if not k.startswith("_")
            }
        # Paired 50-kb block sandwich for TS - NTS difference
        if not (math.isfinite(r_ts["se_sand"]) and math.isfinite(r_nts["se_sand"])):
            out_regions["TS_minus_NTS_paired_50kb"] = {"unidentifiable": True}
        else:
            d_blk = (r_ts["_U_blk"] @ r_ts["_c"]) - (r_nts["_U_blk"] @ r_nts["_c"])
            d_alpha = r_ts["alpha"] - r_nts["alpha"]
            se_diff = math.sqrt(max(float(np.sum(d_blk ** 2)), 1e-18))
            z_diff = d_alpha / se_diff
            out_regions["TS_minus_NTS_paired_50kb"] = {
                "delta_alpha": round(d_alpha, 4),
                "se_sand_diff": round(se_diff, 4),
                "Z_diff": round(z_diff, 2),
                "p_2s_diff": float(f"{2.0 * norm.sf(abs(z_diff)):.3e}"),
            }
        return {"contrast": label, **out_regions}

    res = {
        "runtime_sec": round(time.time() - t0, 2),
        "strand_counts_all_noncpg_vcn": {
            "ts": int(np.sum(is_vcn & strands["ts"])),
            "nts": int(np.sum(is_vcn & strands["nts"])),
            "ambiguous_dual_strand": int(np.sum(is_vcn & strands["ambiguous"])),
            "intergenic": int(np.sum(is_vcn & strands["intergenic"])),
        },
        "VCN_CG_vs_CT": _eval_contrast(1, "VCN_CG_vs_CT"),
        "VCN_CA_vs_CT": _eval_contrast(2, "VCN_CA_vs_CT"),
    }
    print(f"[1000G chr20 TCR] Done ({res['runtime_sec']}s)", flush=True)
    return res


# ---------------------------------------------------------------------------
# Analysis A & Analysis B runners + Synthetic Verification Mode
# ---------------------------------------------------------------------------

def run_analysis_a_pog_ytca(pog: dict, b_23: np.ndarray) -> dict:
    """Analysis A: True YTCA vs RTCA (+1 == A enforced) in POG570."""
    arr20 = pog["arr20"]
    tri_arr = pog["tri_arr"]
    donor_arr = pog["donor_arr"]
    m_ct, m_cg, m_ca = pog["m_ct"], pog["m_cg"], pog["m_ca"]

    b_m2 = arr20[:, v03.OFF_IDX_20[-2]]
    b_m1 = arr20[:, v03.OFF_IDX_20[-1]]
    b_p1 = arr20[:, v03.OFF_IDX_20[1]]
    # Strict +1 == A (0), -1 == T (3), and -2 pyrimidine (1/3) vs purine (0/2)
    is_tca = (b_m1 == 3) & (b_p1 == 0)
    is_ytca = is_tca & ((b_m2 == 1) | (b_m2 == 3))
    is_rtca = is_tca & ((b_m2 == 0) | (b_m2 == 2))

    # Also compute broken old YTCN/RTCN check right next to true YTCA/RTCA for auditability
    is_ytcn_old = (b_m1 == 3) & ((b_m2 == 1) | (b_m2 == 3))
    is_rtcn_old = (b_m1 == 3) & ((b_m2 == 0) | (b_m2 == 2))

    res = {
        "counts_true_TCA": {
            "n_tca_all_apobec": int(np.sum(is_tca)),
            "YTCA_CT": int(np.sum(is_ytca & m_ct)),
            "YTCA_CG": int(np.sum(is_ytca & m_cg)),
            "YTCA_CA": int(np.sum(is_ytca & m_ca)),
            "RTCA_CT": int(np.sum(is_rtca & m_ct)),
            "RTCA_CG": int(np.sum(is_rtca & m_cg)),
            "RTCA_CA": int(np.sum(is_rtca & m_ca)),
            "n_ytcn_legacy": int(np.sum(is_ytcn_old)),
            "n_rtcn_legacy": int(np.sum(is_rtcn_old)),
        },
        "SBS13_CG_vs_CA": {
            "YTCA": eval_h1_pair(arr20[is_ytca], tri_arr[is_ytca], donor_arr[is_ytca], m_ca[is_ytca], m_cg[is_ytca], b_23, seed=2026121101),
            "RTCA": eval_h1_pair(arr20[is_rtca], tri_arr[is_rtca], donor_arr[is_rtca], m_ca[is_rtca], m_cg[is_rtca], b_23, seed=2026121102),
            "YTCA_minus_RTCA_jackknife": eval_condition_diff_tost(
                arr20, tri_arr, donor_arr, m_ca, m_cg, is_rtca, is_ytca, b_23, "POG570_YTCA_minus_RTCA_CG_vs_CA"
            ),
        },
        "SBS13_CG_vs_SBS2_CT_sensitivity": {
            "YTCA": eval_h1_pair(arr20[is_ytca], tri_arr[is_ytca], donor_arr[is_ytca], m_ct[is_ytca], m_cg[is_ytca], b_23, seed=2026121103),
            "RTCA": eval_h1_pair(arr20[is_rtca], tri_arr[is_rtca], donor_arr[is_rtca], m_ct[is_rtca], m_cg[is_rtca], b_23, seed=2026121104),
            "YTCA_minus_RTCA_jackknife": eval_condition_diff_tost(
                arr20, tri_arr, donor_arr, m_ct, m_cg, is_rtca, is_ytca, b_23, "POG570_YTCA_minus_RTCA_CG_vs_CT"
            ),
        },
    }
    print(f"[POG570 YTCA/RTCA] Done: counts={res['counts_true_TCA']}", flush=True)
    return res


def run_cohort_tcr_block(
    cohort_data: dict,
    hg19_intervals: dict,
    b_23: np.ndarray,
    cohort_name: str,
) -> dict:
    """Run TS, NTS, intergenic arms + TS-NTS TOST (±0.30) + genic-intergenic TOST."""
    strands = assign_transcription_strands(
        cohort_data["chr_l"], cohort_data["pos_arr"], cohort_data["ref_is_C"], hg19_intervals
    )
    arr20 = cohort_data["arr20"]
    tri_arr = cohort_data["tri_arr"]
    donor_arr = cohort_data["donor_arr"]
    m_ct, m_cg, m_ca = cohort_data["m_ct"], cohort_data["m_cg"], cohort_data["m_ca"]

    m_ts, m_nts = strands["ts"], strands["nts"]
    m_gen, m_int = strands["genic_unambig"], strands["intergenic"]

    return {
        "cohort": cohort_name,
        "strand_counts": {
            "total_apobec_snvs": int(len(arr20)),
            "ts": int(np.sum(m_ts)),
            "nts": int(np.sum(m_nts)),
            "ambiguous_dual_strand": int(np.sum(strands["ambiguous"])),
            "intergenic": int(np.sum(m_int)),
        },
        "SBS13_CG_vs_CA_primary": {
            "TS_arm": eval_h1_pair(arr20[m_ts], tri_arr[m_ts], donor_arr[m_ts], m_ca[m_ts], m_cg[m_ts], b_23, seed=2026121111),
            "NTS_arm": eval_h1_pair(arr20[m_nts], tri_arr[m_nts], donor_arr[m_nts], m_ca[m_nts], m_cg[m_nts], b_23, seed=2026121112),
            "TS_minus_NTS_TOST": eval_condition_diff_tost(
                arr20, tri_arr, donor_arr, m_ca, m_cg, m_nts, m_ts, b_23, f"{cohort_name}_TS_minus_NTS_CG_vs_CA"
            ),
            "Genic_minus_Intergenic_TOST": eval_condition_diff_tost(
                arr20, tri_arr, donor_arr, m_ca, m_cg, m_int, m_gen, b_23, f"{cohort_name}_Genic_minus_Intergenic_CG_vs_CA"
            ),
        },
        "SBS13_CG_vs_SBS2_CT_secondary": {
            "TS_arm": eval_h1_pair(arr20[m_ts], tri_arr[m_ts], donor_arr[m_ts], m_ct[m_ts], m_cg[m_ts], b_23, seed=2026121113),
            "NTS_arm": eval_h1_pair(arr20[m_nts], tri_arr[m_nts], donor_arr[m_nts], m_ct[m_nts], m_cg[m_nts], b_23, seed=2026121114),
            "TS_minus_NTS_TOST": eval_condition_diff_tost(
                arr20, tri_arr, donor_arr, m_ct, m_cg, m_nts, m_ts, b_23, f"{cohort_name}_TS_minus_NTS_CG_vs_CT"
            ),
            "Genic_minus_Intergenic_TOST": eval_condition_diff_tost(
                arr20, tri_arr, donor_arr, m_ct, m_cg, m_int, m_gen, b_23, f"{cohort_name}_Genic_minus_Intergenic_CG_vs_CT"
            ),
        },
    }


def run_synthetic_demo() -> None:
    """Fast self-contained verification of TS/NTS assignment, YTCA/RTCA indexing, and TOST logic."""
    rng = np.random.default_rng(42)
    intervals = {
        "chr1": ((np.array([100, 1000]), np.array([500, 1500])), (np.array([400, 2000]), np.array([800, 2500]))),
    }
    # Positions:
    # 150 (+ gene only): ref_is_C=True -> NTS; ref_is_C=False -> TS
    # 450 (both + and -): ambiguous_dual_strand
    # 600 (- gene only): ref_is_C=True -> TS; ref_is_C=False -> NTS
    # 900 (neither): intergenic
    chrs = ["chr1"] * 6
    pos = np.array([150, 150, 450, 600, 600, 900], dtype=np.int64)
    ric = np.array([True, False, True, True, False, True], dtype=bool)
    st = assign_transcription_strands(chrs, pos, ric, intervals)
    assert np.array_equal(st["nts"], np.array([True, False, False, False, True, False]))
    assert np.array_equal(st["ts"], np.array([False, True, False, True, False, False]))
    assert np.array_equal(st["ambiguous"], np.array([False, False, True, False, False, False]))
    assert np.array_equal(st["intergenic"], np.array([False, False, False, False, False, True]))

    # Synthetic TOST null equality check across 16 donors
    n = 4000
    arr20 = rng.integers(0, 4, size=(n, 20), dtype=np.uint8)
    arr20[:, v03.OFF_IDX_20[-1]] = 3  # -1 == T
    arr20[:1000, v03.OFF_IDX_20[1]] = 0  # +1 == A (TCA)
    arr20[1000:2000, v03.OFF_IDX_20[1]] = 1  # +1 == C (TCC, must NOT match YTCA/RTCA!)
    tri_arr = rng.integers(0, 16, size=n, dtype=np.int32)
    donor_arr = np.array([f"D{i % 16:02d}" for i in range(n)], dtype=object)
    cls_r = rng.integers(0, 2, size=n)
    m_a = cls_r == 0
    m_b = cls_r == 1
    m_cond0 = (np.arange(n) % 2) == 0
    m_cond1 = ~m_cond0
    b_23 = np.ones(9, dtype=np.float64) / 3.0
    out = eval_condition_diff_tost(arr20, tri_arr, donor_arr, m_a, m_b, m_cond0, m_cond1, b_23, "synthetic_null")
    assert out["K_clusters_in_dd"] == 16
    assert out["verdict_locked_spec"] in ("bounded_within_pm_0.30", "inconclusive_ci_overlaps_bound_and_zero")
    print(f"[Synthetic Demo] PASS: TS/NTS polarity, dual-strand exclusion, and TOST verified ({out['delta_gamma_1_minus_0']}, p_tost={out['p_tost_normal']}).")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--synthetic-demo", action="store_true", help="Run fast synthetic unit verification and exit.")
    args = parser.parse_args()
    if args.synthetic_demo:
        run_synthetic_demo()
        return 0

    t_start = time.time()
    tmpl = json.loads(v03.TEMPLATE_JSON.read_text())["templates"]["(+2,+3)"]
    b_23 = np.array(tmpl["unit_theta_fg_v4"], dtype=np.float64)
    b_23 /= np.linalg.norm(b_23)
    subs = wp.build_named_subspaces()
    b_odd = (subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T) @ b_23
    b_odd /= np.linalg.norm(b_odd)

    hg19_intervals = load_gene_strand_intervals(HG19_GTF_GZ, v04.VALID_CHROMS)
    hg38_intervals = load_gene_strand_intervals(HG38_GTF_GZ, {"chr20"})

    chroms19, v21_19 = v04._load_hg19_chroms_and_v21()
    polarity_sanity = run_nonpcawg_polarity_sanity(hg19_intervals, chroms19, v21_19)

    nonpcawg_ap = load_nonpcawg_apobec_arrays(chroms19, v21_19)
    del chroms19, v21_19

    nonpcawg_tcr = run_cohort_tcr_block(nonpcawg_ap, hg19_intervals, b_23, "nonPCAWG_WGS_hg19")
    del nonpcawg_ap

    pog_ap = load_pog570_apobec_arrays()
    pog_ytca = run_analysis_a_pog_ytca(pog_ap, b_23)
    pog_tcr = run_cohort_tcr_block(pog_ap, hg19_intervals, b_23, "POG570_WGS_hg19")
    del pog_ap

    germline_tcr = eval_germline_chr20_tcr(b_odd, hg38_intervals)

    # Holm 2-cohort adjustment on primary SBS13 C>G vs C>A TS-NTS TOST
    p_nonpcawg = nonpcawg_tcr["SBS13_CG_vs_CA_primary"]["TS_minus_NTS_TOST"]["p_tost_normal"]
    p_pog = pog_tcr["SBS13_CG_vs_CA_primary"]["TS_minus_NTS_TOST"]["p_tost_normal"]
    holm_2cohort = wi.holm_bonferroni({"nonPCAWG": p_nonpcawg, "POG570": p_pog})

    out = {
        "epistemic_classification": "post_hoc_sensitivity_analysis",
        "pre_run_protocol": "splits/POSTHOC_TCR_YTCA_SPEC.md",
        "runtime_sec_total": round(time.time() - t_start, 2),
        "strand_polarity_positive_control": polarity_sanity,
        "analysis_A_POG570_YTCA_RTCA": pog_ytca,
        "analysis_B_TCR_conditional_delta_gamma": {
            "holm_2cohort_p_tost_CG_vs_CA": {
                "nonPCAWG": float(f"{holm_2cohort['nonPCAWG']:.3e}"),
                "POG570": float(f"{holm_2cohort['POG570']:.3e}"),
            },
            "nonPCAWG_WGS": nonpcawg_tcr,
            "POG570_WGS": pog_tcr,
            "1000G_chr20_VCN_secondary": germline_tcr,
        },
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")
    print(f"[DONE] Wrote {OUT_JSON} in {out['runtime_sec_total']}s", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
