#!/usr/bin/env python3
"""p3c_normal_tissue_confirmatory.py — Track P3-C Pre-Registered Confirmatory Runner.

Evaluates WEFT-Repair across histologically normal human tissues and single-molecule
duplex sequencing (hg19/GRCh37, strictly unburned):
  - Family P3C-1A: Wang et al. (Nat Genet 2023) Normal small intestine crypt WGS
                   (APOBEC_positive == TRUE Normal crypts, TCW, 21 donors).
  - Family P3C-1B: Lawson et al. (Science 2020) Normal bladder urothelium WGS
                   (strictly WGS subset excluding WES; SBS2+SBS13 >= 50 biopsies, 10 donors).
  - Family P3C-2A: Abascal et al. (Nature 2021) NanoSeq single-molecule duplex WGS (<5e-9 error rate).
  - Family P3C-2B: Moore et al. (Nature 2021) Pan-Body LCM-WGS normal tissues
                   (16 non-small-intestine organs; Small intestine strictly excluded).

STRICT PRE-REGISTRATION & VAULT GUARDS:
  - Uses ONLY frozen DEV templates (`b_23` and `b_odd = normalize(P_odd @ b_23)`)
    from results/v01_frozen_dev_sbs2_sbs13_template.json.
  - Hard-blocks burned/unrelated tokens (nonpcawg, validation, 1000g_30x_chr18/20/22).
  - Verifies locked SHA256s on all 11 input files before confirmatory execution.
  - Enforces one-shot no-overwrite guard on results/p3c_normal_tissue_confirmatory.json.

Modes:
  --dry-run-synth   : Verify strand orientation, RFD sign, Family 1 & Family 2 engines on synthetic data.
  --confirm-prereg  : Execute one-shot pre-registered Track P3-C confirmatory analysis.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import subprocess
import tarfile
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
import pyBigWig
from scipy.optimize import nnls
from scipy.stats import norm, t as t_dist

from weft_repair import inference as wi
from weft_repair import paths as wp_paths
from weft_repair import phys as wp

REPO_ROOT = wp_paths.get_repo_root()
SCRATCH_P3C = wp_paths.get_scratch_dir() / "p3c_normal"
SCRATCH_P3B = wp_paths.get_scratch_dir() / "p3b_pog570"
SCRATCH_RFD = wp_paths.get_scratch_dir() / "okseq_rfd"
RESULTS_DIR = REPO_ROOT / "results"

TEMPLATE_JSON = RESULTS_DIR / "v01_frozen_dev_sbs2_sbs13_template.json"
COSMIC_V3_TXT = SCRATCH_P3B / "COSMIC_v3_SBS_GRCh37.txt"
IMR90_BW = SCRATCH_P3B / "IMR90_RFD.bw"
K562_BW = SCRATCH_P3B / "K562_RFD.bw"
HELA_BW = SCRATCH_RFD / "HeLa_S3_RFD.bw"
GM_BW = SCRATCH_RFD / "GM06990_RFD.bw"

SMALL_BOWEL_TGZ = SCRATCH_P3C / "small_bowel_main.tar.gz"
SOMAMUTDB_META = SCRATCH_P3C / "somamutdb_download.txt"
SOMAMUTDB_16_TGZ = SCRATCH_P3C / "somamutdb_hg19_16.tar.gz"
SOMAMUTDB_33_TGZ = SCRATCH_P3C / "somamutdb_hg19_33.tar.gz"
SOMAMUTDB_35_TGZ = SCRATCH_P3C / "somamutdb_hg19_35.tar.gz"

HG19_FA_GZ = Path(os.environ.get("WEFT_HG19_FA", str(wp_paths.get_weft_root() / "data/pcawg/hg19.fa.gz")))
OUT_JSON = RESULTS_DIR / "p3c_normal_tissue_confirmatory.json"

LOCKED_SHA256 = {
    TEMPLATE_JSON: "9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe",
    COSMIC_V3_TXT: "453b08193d54eb1891670a2a52ade089b9a7f54a9f0b99991b7a1638dfce2580",
    IMR90_BW: "692800fd140d79709062a8b9549b47ef740eda3dc948f4e80492661e45675196",
    K562_BW: "71f53f16d0596ac2803c2206d65bb8942fea9c336c048ef5657bb7e29524da3b",
    HELA_BW: "573ea12e703df874840c606b90a766a7b5e4efa5037a28065be41aa2b6fe653c",
    GM_BW: "0667f01947619063409a61f34157299a639034aa43772ab6e3994c92edde0ec2",
    SMALL_BOWEL_TGZ: "775f136095d9a525d96be76bf2f7aedc4d46bdc42553d467dd21b6383735bfb1",
    SOMAMUTDB_META: "8d4d6780963379900a2c9bae01aeec2771e809cd9fbcd9b550e180c171c7cd71",
    SOMAMUTDB_16_TGZ: "7eca85a77c33935b00a158a075541050462d447066fd1a5031513bb677bf5630",
    SOMAMUTDB_33_TGZ: "0961945fe88eb2b622fd2dcf473e0d8a86f8f9085de82f2bb393f8ae32698dc9",
    SOMAMUTDB_35_TGZ: "e1492e8a1563d5b55fe0e1d05119eaaf373f344aaaa94a5c8e4fcfd648e760ef",
}

FORBIDDEN_TOKENS = ("nonpcawg", "validation", "1000g_30x_chr18", "1000g_30x_chr20", "1000g_30x_chr22")
VALID_AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
VALID_CHROMS_X = VALID_AUTOSOMES | {"chrX"}

TRUE_ARTIFACT_SIGS = {f"SBS{i}" for i in range(43, 61) if i != 44}
LAG_SIGN_APRIORI = +1

OFFSETS_20 = list(range(-10, 0)) + list(range(1, 11))
OFF_IDX_20 = {o: i for i, o in enumerate(OFFSETS_20)}
OFFS_REL = np.array(OFFSETS_20, dtype=np.int64)

LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i
COMP_LUT = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
BASE_CHARS = ("A", "C", "G", "T")
COMP_BASE = {"A": "T", "C": "G", "G": "C", "T": "A"}
BASE_MAP = {"A": 0, "C": 1, "G": 2, "T": 3}

PYR_MUT_CODE = {"C>T": 0, "C>G": 1, "C>A": 2, "T>C": 3, "T>G": 4, "T>A": 5}
RAW_TO_PYR: Dict[Tuple[str, str], Tuple[int, bool]] = {
    ("C", "T"): (0, False), ("G", "A"): (0, True),
    ("C", "G"): (1, False), ("G", "C"): (1, True),
    ("C", "A"): (2, False), ("G", "T"): (2, True),
    ("T", "C"): (3, False), ("A", "G"): (3, True),
    ("T", "G"): (4, False), ("A", "C"): (4, True),
    ("T", "A"): (5, False), ("A", "T"): (5, True),
}

GC_HALF = 25
HALF_WIN = 500
MIN_SEP = 32
CAND_OFFSETS = np.concatenate([np.arange(-HALF_WIN, -MIN_SEP + 1), np.arange(MIN_SEP, HALF_WIN + 1)])


# ---------------------------------------------------------------------------
# Frozen Templates, COSMIC Biological Basis, and hg19 Streaming
# ---------------------------------------------------------------------------
def load_frozen_templates() -> Tuple[np.ndarray, np.ndarray]:
    """Load frozen DEV `b_23` and derived `b_odd = normalize(P_odd @ b_23)`."""
    tmpl = json.loads(TEMPLATE_JSON.read_text())["templates"]["(+2,+3)"]
    b_23 = np.array(tmpl["unit_theta_fg_v4"], dtype=np.float64)
    b_23 /= np.linalg.norm(b_23)
    subs = wp.build_named_subspaces()
    P_odd = subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T
    b_odd = P_odd @ b_23
    b_odd /= np.linalg.norm(b_odd)
    return b_23, b_odd


def load_cosmic_v3_bio(path: Path) -> Tuple[List[str], Dict[str, int], np.ndarray]:
    """Load biological-only COSMIC v3 GRCh37 matrix W_bio (excluding SBS43, 45..60 except SBS44)."""
    lines = path.read_text(encoding="utf-8").splitlines()
    all_sigs = lines[0].rstrip("\r\n").split("\t")[1:]
    bio_idxs = [i for i, s in enumerate(all_sigs) if s not in TRUE_ARTIFACT_SIGS]
    bio_sigs = [all_sigs[i] for i in bio_idxs]
    ch_to_idx: Dict[str, int] = {}
    W_full = np.zeros((96, len(all_sigs)), dtype=np.float64)
    row_i = 0
    for ln in lines[1:]:
        if not ln.strip():
            continue
        ps = ln.rstrip("\r\n").split("\t")
        ch_to_idx[ps[0]] = row_i
        W_full[row_i] = np.array([float(x) for x in ps[1:]], dtype=np.float64)
        row_i += 1
    assert row_i == 96, f"Expected 96 channels, got {row_i}"
    return bio_sigs, ch_to_idx, W_full[:, bio_idxs]


def build_base_luts(ch_to_idx: Dict[str, int]) -> Dict[str, np.ndarray]:
    """Precompute (4,4,4,4) lookup tables keyed by (ref_u8, alt_u8, base_m1, base_p1)."""
    ch96 = np.zeros((4, 4, 4, 4), dtype=np.uint8)
    cls6 = np.full((4, 4, 4, 4), -1, dtype=np.int8)
    tri16 = np.zeros((4, 4, 4, 4), dtype=np.uint8)
    ric = np.zeros((4, 4, 4, 4), dtype=bool)
    tcw = np.zeros((4, 4, 4, 4), dtype=bool)
    cpg = np.zeros((4, 4, 4, 4), dtype=bool)

    for ri, rb in enumerate(BASE_CHARS):
        for ai, ab in enumerate(BASE_CHARS):
            if ri == ai:
                continue
            for bl in range(4):
                for br in range(4):
                    if rb in ("C", "T"):
                        is_ref_c = rb == "C"
                        is_rc = False
                        pm = f"{rb}>{ab}"
                        tl, tr = bl, br
                    else:
                        is_ref_c = False
                        is_rc = True
                        pm = f"{COMP_BASE[rb]}>{COMP_BASE[ab]}"
                        tl, tr = 3 - br, 3 - bl
                    c_code = PYR_MUT_CODE[pm]
                    ch96[ri, ai, bl, br] = ch_to_idx[f"{BASE_CHARS[tl]}[{pm}]{BASE_CHARS[tr]}"]
                    cls6[ri, ai, bl, br] = c_code
                    tri16[ri, ai, bl, br] = tl * 4 + tr
                    ric[ri, ai, bl, br] = is_ref_c  # True iff ref=='C'; False for 'G','T','A'
                    tcw[ri, ai, bl, br] = (c_code < 3) and (tl == 3) and (tr in (0, 3))
                    cpg[ri, ai, bl, br] = (c_code < 3) and (tr == 2)
    return {"ch96": ch96, "cls6": cls6, "tri16": tri16, "ric": ric, "tcw": tcw, "cpg": cpg, "rc_flag": ric}


def iter_hg19_chroms(target_chroms: set):
    """Stream target hg19 chromosomes one at a time as uint8 arrays (0=A,1=C,2=G,3=T,4=N/mask)."""
    wp_paths.guard_forbidden_tokens(HG19_FA_GZ, FORBIDDEN_TOKENS)
    proc = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur: Optional[str] = None
    chunks: List[bytes] = []
    seen = 0
    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur is not None and cur in target_chroms:
                yield cur, LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
                seen += 1
                if seen == len(target_chroms):
                    cur = None
                    chunks = []
                    break
            hdr = raw_line[1:].split()[0].decode("ascii")
            cur = hdr if hdr in target_chroms else None
            chunks = []
            continue
        if cur is not None:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur is not None and cur in target_chroms and chunks:
        yield cur, LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    try:
        proc.terminate()
    except OSError:
        pass
    proc.wait()


def compute_valid_half_and_gc51(arr_ch: np.ndarray, *, need_gc51: bool = False) -> Tuple[np.ndarray, Optional[np.ndarray]]:
    """Compute valid21 mask (and optionally valid51 + gc51 for Family 2) on one chromosome."""
    L = len(arr_ch)
    ok = (arr_ch < 4).astype(np.int32)
    cs_ok = np.empty(L + 1, dtype=np.int32)
    cs_ok[0] = 0
    np.cumsum(ok, out=cs_ok[1:])

    if not need_gc51:
        v21 = np.zeros(L, dtype=bool)
        if L > 21:
            v21[10 : L - 10] = (cs_ok[21:] - cs_ok[:-21]) == 21
        return v21, None

    v51 = np.zeros(L, dtype=bool)
    if L > 2 * GC_HALF + 1:
        v51[GC_HALF : L - GC_HALF] = (cs_ok[2 * GC_HALF + 1 :] - cs_ok[: -(2 * GC_HALF + 1)]) == (2 * GC_HALF + 1)
    is_gc = ((arr_ch == 1) | (arr_ch == 2)).astype(np.int32)
    cs_gc = np.empty(L + 1, dtype=np.int32)
    cs_gc[0] = 0
    np.cumsum(is_gc, out=cs_gc[1:])
    gc51 = np.zeros(L, dtype=np.int16)
    if L > 2 * GC_HALF + 1:
        gc51[GC_HALF : L - GC_HALF] = (cs_gc[2 * GC_HALF + 1 :] - cs_gc[: -(2 * GC_HALF + 1)]).astype(np.int16)
    return v51, gc51


def query_bigwig_at_positions(bw_path: Path, chr_l: Sequence[str], pos_arr: np.ndarray) -> np.ndarray:
    """Query an hg19 RFD bigWig at SNV positions using sorted-interval searchsorted."""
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
    return rfd_vals


# ---------------------------------------------------------------------------
# Family 1 Inference Helpers (Exact P3-B v2_strandfix Math)
# ---------------------------------------------------------------------------
def _eval_h1_pair(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    b_23: np.ndarray,
) -> dict:
    """Within-donor (donor x tri) 1-df CR1 + exact/MC sign-flip inference on (+2,+3)."""
    m = m_a | m_b
    if not np.any(m):
        return {
            "n_a_informative": 0, "n_b_informative": 0,
            "K_inf_donors": 0, "K_eff_donors": 0.0, "n_pos_donors": 0,
            "too_few_donors": True, "gamma_hat": 0.0, "se_conservative": float("inf"),
            "p_1s_pos_t": 1.0, "p_2s_t": 1.0, "p_signflip_1s_pos": 1.0, "p_upper_lt_025_t": 1.0,
        }
    y = m_b[m].astype(np.int64)
    dn = donor_arr[m]
    tr = tri_arr[m].astype(np.int64)
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
    cell = arr20[m, i2].astype(np.int64) * 4 + arr20[m, i3].astype(np.int64)

    uniq_d, inv_d = np.unique(dn, return_inverse=True)
    K_all = len(uniq_d)
    flat = ((inv_d * 16 + tr) * 2 + y) * 16 + cell
    tens = np.bincount(flat, minlength=K_all * 512).reshape(K_all, 16, 2, 16)

    u_list, h_list, inf_donors = [], [], []
    U_tot = np.zeros(9, dtype=np.float64)
    I_tot = np.zeros((9, 9), dtype=np.float64)
    n_a_inf, n_b_inf = 0, 0
    for k in range(K_all):
        has_both = np.any((tens[k, :, 0, :].sum(axis=1) > 0) & (tens[k, :, 1, :].sum(axis=1) > 0))
        if not has_both:
            continue
        rk = wp.score_and_fisher_2sample(
            [tens[k, s, 0].reshape(4, 4) for s in range(16)],
            [tens[k, s, 1].reshape(4, 4) for s in range(16)],
        )
        U_tot += rk["U"]
        I_tot += rk["I"]
        n_a_inf += int(rk["n0"])
        n_b_inf += int(rk["n1"])
        u_list.append(float(b_23 @ rk["U"]))
        h_list.append(float(b_23 @ rk["I"] @ b_23))
        inf_donors.append(str(uniq_d[k]))

    u_arr = np.array(u_list, dtype=np.float64)
    h_arr = np.array(h_list, dtype=np.float64)
    cr1 = wi.cr1_cluster_1df(u_arr, h_arr, exact_signflip_max_k=20, n_mc=2000, seed=2026120601)

    if cr1["too_few_clusters"]:
        return {
            "n_a_informative": n_a_inf, "n_b_informative": n_b_inf,
            "K_inf_donors": int(cr1["K_inf"]), "K_eff_donors": 0.0, "n_pos_donors": 0,
            "too_few_donors": True, "gamma_hat": 0.0, "se_conservative": float("inf"),
            "p_1s_pos_t": 1.0, "p_2s_t": 1.0, "p_signflip_1s_pos": 1.0, "p_upper_lt_025_t": 1.0,
        }

    gamma_hat = float(cr1["gamma_hat"])
    se_cons = float(cr1["se_conservative"])
    df_t = int(cr1["df"])
    t_crit = float(t_dist.ppf(0.975, df=df_t))
    t_lt_025 = (gamma_hat - 0.25) / max(se_cons, 1e-18)
    p_lt_025 = float(t_dist.cdf(t_lt_025, df=df_t))
    rk_all = wp.project_subspace_test(U_tot, I_tot, b_23[:, None])

    return {
        "n_a_informative": n_a_inf,
        "n_b_informative": n_b_inf,
        "K_inf_donors": int(cr1["K_inf"]),
        "K_eff_donors": round(float(cr1["K_eff"]), 2),
        "n_pos_donors": int(cr1["n_pos"]),
        "signflip_mode": cr1["signflip_mode"],
        "gamma_hat": round(gamma_hat, 4),
        "se_model": round(float(cr1["se_model"]), 4),
        "se_cr1": round(float(cr1["se_cr1"]), 4),
        "se_conservative": round(se_cons, 4),
        "ci95_gamma_t": [round(gamma_hat - t_crit * se_cons, 4), round(gamma_hat + t_crit * se_cons, 4)],
        "t_stat": round(float(cr1["t_stat"]), 3),
        "df_t": df_t,
        "p_1s_pos_t": float(f"{cr1['p_1s_pos']:.3e}"),
        "p_2s_t": float(f"{cr1['p_2s']:.3e}"),
        "p_signflip_1s_pos": float(f"{cr1['p_signflip_1s_pos']:.3e}"),
        "p_upper_lt_025_t": float(f"{p_lt_025:.3e}"),
        "T_1df_model": round(float(rk_all["T"]), 2),
    }


def _eval_h2_unclustered(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
) -> dict:
    """Within-donor (donor x tri) unclustered conditional subspace tests on (+2,+3)."""
    m = m_a | m_b
    if not np.any(m):
        return {
            "n_a": int(m_a.sum()), "n_b": int(m_b.sum()),
            "n_informative_donor_tri_strata": 0,
            "T9_score": 0.0, "T_cond_RC_odd_3df_given_even": 0.0, "p_cond_RC_odd": 1.0,
            "T_cond_off_6df_given_diag": 0.0, "p_cond_off": 1.0,
        }
    y = m_b[m].astype(np.int64)
    dn = donor_arr[m]
    tr = tri_arr[m].astype(np.int64)
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
    cell = arr20[m, i2].astype(np.int64) * 4 + arr20[m, i3].astype(np.int64)

    _, inv_d = np.unique(dn, return_inverse=True)
    K_d = int(inv_d.max()) + 1 if len(inv_d) > 0 else 0
    flat = ((inv_d * 16 + tr) * 2 + y) * 16 + cell
    tens = np.bincount(flat, minlength=K_d * 512).reshape(K_d * 16, 2, 16)
    t0s, t1s = [], []
    for si in range(K_d * 16):
        if tens[si, 0].sum() > 0 and tens[si, 1].sum() > 0:
            t0s.append(tens[si, 0].reshape(4, 4))
            t1s.append(tens[si, 1].reshape(4, 4))
    res = wp.score_and_fisher_2sample(t0s, t1s)
    subs = wp.build_named_subspaces()
    c_odd = wp.conditional_subspace_test(res["U"], res["I"], subs["V4_rc_odd_3df"])
    c_off = wp.conditional_subspace_test(res["U"], res["I"], subs["V4_off_6df"])
    return {
        "n_a": int(m_a.sum()),
        "n_b": int(m_b.sum()),
        "n_informative_donor_tri_strata": len(t0s),
        "T9_score": round(float(res["T9_score"]), 2),
        "T_cond_RC_odd_3df_given_even": round(float(c_odd["T"]), 2),
        "p_cond_RC_odd": float(f"{c_odd['p']:.3e}"),
        "T_cond_off_6df_given_diag": round(float(c_off["T"]), 2),
        "p_cond_off": float(f"{c_off['p']:.3e}"),
        "inference_note": "unclustered model chi2 (H2a/H2b)",
    }


def _eval_h3_rfd(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_ct: np.ndarray,
    m_cg: np.ndarray,
    m_lag: np.ndarray,
    m_lead: np.ndarray,
    b_23: np.ndarray,
    *,
    margin: float = 0.30,
) -> dict:
    """RFD lagging-vs-leading dd on C>G vs C>T (+2,+3) with exact donor jackknife CR1 SE."""
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
    idx00 = np.flatnonzero(m_lead & m_ct)
    idx01 = np.flatnonzero(m_lead & m_cg)
    idx10 = np.flatnonzero(m_lag & m_ct)
    idx11 = np.flatnonzero(m_lag & m_cg)
    all_idx = np.concatenate([idx00, idx01, idx10, idx11])
    cond_r = np.concatenate([
        np.zeros(len(idx00) + len(idx01), dtype=np.int8),
        np.ones(len(idx10) + len(idx11), dtype=np.int8),
    ])
    grp_r = np.concatenate([
        np.zeros(len(idx00), dtype=np.int8), np.ones(len(idx01), dtype=np.int8),
        np.zeros(len(idx10), dtype=np.int8), np.ones(len(idx11), dtype=np.int8),
    ])
    if any(len(x) == 0 for x in (idx00, idx01, idx10, idx11)):
        return {
            "lag_sign_apriori": LAG_SIGN_APRIORI,
            "K_donors_in_dd": 0,
            "n_lagging_total": int(m_lag.sum()),
            "n_leading_total": int(m_lead.sum()),
            "lag_to_lead_ratio": round(float(m_lag.sum() / max(m_lead.sum(), 1)), 3),
            "counts_leadCT_leadCG_lagCT_lagCG": [len(idx00), len(idx01), len(idx10), len(idx11)],
            "gamma_lag_minus_lead": 0.0,
            "p_tost": 1.0,
        }
    t00, t01, t10, t11 = wp.build_stratified_factorial_tables(arr20[all_idx], cond_r, grp_r, tri_arr[all_idx], i2, i3)
    r_dd = wp.score_and_fisher_factorial_dd(t00, t01, t10, t11)
    p_dd = wp.project_subspace_test(r_dd["U"], r_dd["I"], b_23[:, None])
    dg = float(p_dd["gamma"])
    se_model_dg = float(p_dd["se"])

    dn_r = donor_arr[all_idx]
    uniq_dr, inv_dr = np.unique(dn_r, return_inverse=True)
    K_dr = len(uniq_dr)
    arm_r = cond_r.astype(np.int64) * 2 + grp_r.astype(np.int64)
    cell_r = arr20[all_idx, i2].astype(np.int64) * 4 + arr20[all_idx, i3].astype(np.int64)
    flat_r = ((inv_dr * 16 + tri_arr[all_idx].astype(np.int64)) * 4 + arm_r) * 16 + cell_r
    tens_r = np.bincount(flat_r, minlength=K_dr * 1024).reshape(K_dr, 16, 4, 16)
    tot_r = tens_r.sum(axis=0)
    if K_dr >= 2:
        jack_g = np.empty(K_dr, dtype=np.float64)
        for k_d in range(K_dr):
            loo = tot_r - tens_r[k_d]
            rl = wp.score_and_fisher_factorial_dd(
                [loo[s, 0].reshape(4, 4) for s in range(16)],
                [loo[s, 1].reshape(4, 4) for s in range(16)],
                [loo[s, 2].reshape(4, 4) for s in range(16)],
                [loo[s, 3].reshape(4, 4) for s in range(16)],
            )
            jack_g[k_d] = wp.project_subspace_test(rl["U"], rl["I"], b_23[:, None])["gamma"]
        se_jack_dg = math.sqrt(((K_dr - 1.0) / K_dr) * float(np.sum((jack_g - float(np.mean(jack_g))) ** 2)))
    else:
        se_jack_dg = float("inf")
    se_cons_dg = max(se_model_dg, se_jack_dg)
    tost = wi.tost_equivalence(dg, se_cons_dg, margin=margin, df=None)

    return {
        "lag_sign_apriori": LAG_SIGN_APRIORI,
        "K_donors_in_dd": int(K_dr),
        "n_lagging_total": int(m_lag.sum()),
        "n_leading_total": int(m_lead.sum()),
        "lag_to_lead_ratio": round(float(m_lag.sum() / max(m_lead.sum(), 1)), 3),
        "counts_leadCT_leadCG_lagCT_lagCG": [len(idx00), len(idx01), len(idx10), len(idx11)],
        "gamma_lag_minus_lead": round(dg, 4),
        "se_model": round(se_model_dg, 4),
        "se_donor_jackknife_cr1": round(se_jack_dg, 4) if math.isfinite(se_jack_dg) else float("inf"),
        "se_conservative": round(se_cons_dg, 4) if math.isfinite(se_cons_dg) else float("inf"),
        "ci95_gamma_dd_cons": [round(tost["ci95"][0], 4), round(tost["ci95"][1], 4)] if math.isfinite(se_cons_dg) else [float("-inf"), float("inf")],
        "tost_margin": margin,
        "p_tost": float(f"{tost['p_tost']:.3e}"),
        "secondary_2s_p_zero": float(f"{tost['secondary_2s_p_zero']:.3e}"),
    }


def _eval_binary_dd(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    cond_flag: np.ndarray,
    m_ct: np.ndarray,
    m_cg: np.ndarray,
    b_23: np.ndarray,
    label: str,
) -> dict:
    """2x2 factorial dd (cond=1 vs cond=0) x (C>G vs C>T) on (+2,+3) projected onto b_23."""
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
    idx00 = np.flatnonzero((~cond_flag) & m_ct)
    idx01 = np.flatnonzero((~cond_flag) & m_cg)
    idx10 = np.flatnonzero(cond_flag & m_ct)
    idx11 = np.flatnonzero(cond_flag & m_cg)
    if any(len(x) == 0 for x in (idx00, idx01, idx10, idx11)):
        return {"label": label, "empty_arm": True}
    all_idx = np.concatenate([idx00, idx01, idx10, idx11])
    cnd = np.concatenate([np.zeros(len(idx00) + len(idx01), dtype=np.int8), np.ones(len(idx10) + len(idx11), dtype=np.int8)])
    grp = np.concatenate([
        np.zeros(len(idx00), dtype=np.int8), np.ones(len(idx01), dtype=np.int8),
        np.zeros(len(idx10), dtype=np.int8), np.ones(len(idx11), dtype=np.int8),
    ])
    t00, t01, t10, t11 = wp.build_stratified_factorial_tables(arr20[all_idx], cnd, grp, tri_arr[all_idx], i2, i3)
    dd = wp.score_and_fisher_factorial_dd(t00, t01, t10, t11)
    p_b = wp.project_subspace_test(dd["U"], dd["I"], b_23[:, None])
    subs = wp.build_named_subspaces()
    c_odd = wp.conditional_subspace_test(dd["U"], dd["I"], subs["V4_rc_odd_3df"])
    return {
        "label": label,
        "counts_0CT_0CG_1CT_1CG": [len(idx00), len(idx01), len(idx10), len(idx11)],
        "gamma_dd": round(float(p_b["gamma"]), 4),
        "se_dd": round(float(p_b["se"]), 4),
        "Z_dd": round(float(p_b["Z"]), 2),
        "p_2s_dd": float(f"{2.0 * norm.sf(abs(float(p_b['Z']))):.3e}") if math.isfinite(p_b["Z"]) else 1.0,
        "T_cond_RC_odd_3df": round(float(c_odd["T"]), 2),
        "p_cond_RC_odd_3df": float(f"{c_odd['p']:.3e}"),
    }


def _compute_constitutive_rfd_h3(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    chr_l: Sequence[str],
    pos_arr: np.ndarray,
    ric_arr: np.ndarray,
    m_ct: np.ndarray,
    m_cg: np.ndarray,
    b_23: np.ndarray,
) -> dict:
    """Evaluate constitutive multi-lineage OK-Seq RFD H3 across IMR90/GM06990/K562/HeLa_S3."""
    if len(pos_arr) == 0:
        return {"n_snvs": 0}
    bw_paths = {"IMR90": IMR90_BW, "GM06990": GM_BW, "K562": K562_BW, "HeLa_S3": HELA_BW}
    rfd_lags = {}
    for lname, bwp in bw_paths.items():
        vals = query_bigwig_at_positions(bwp, chr_l, pos_arr)
        rfd_lags[lname] = LAG_SIGN_APRIORI * np.where(ric_arr, vals, -vals)

    lag_votes = np.zeros(len(pos_arr), dtype=np.int32)
    lead_votes = np.zeros(len(pos_arr), dtype=np.int32)
    for rlag in rfd_lags.values():
        lag_votes += (rlag >= 0.25).astype(np.int32)
        lead_votes += (rlag <= -0.25).astype(np.int32)

    h3_const = _eval_h3_rfd(arr20, tri_arr, donor_arr, m_ct, m_cg, lag_votes >= 3, lead_votes >= 3, b_23, margin=0.30)
    per_lineage = {
        lname: _eval_h3_rfd(arr20, tri_arr, donor_arr, m_ct, m_cg, rlag >= 0.25, rlag <= -0.25, b_23, margin=0.30)
        for lname, rlag in rfd_lags.items()
    }
    return {"constitutive_3of4": h3_const, "per_lineage": per_lineage}


def _summarize_family1_block(
    label: str,
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    mc_arr: np.ndarray,
    chr_l: Sequence[str],
    pos_arr: np.ndarray,
    ric_arr: np.ndarray,
    b_23: np.ndarray,
    *,
    run_holm: bool = True,
    with_rfd: bool = True,
) -> dict:
    """Compute H1a, H1b, H2a, H2b, direct C>G vs C>T, YTCA/RTCA, and optional RFD H3."""
    m_ct = mc_arr == 0
    m_cg = mc_arr == 1
    m_ca = mc_arr == 2
    m_tv = m_cg | m_ca

    h1a = _eval_h1_pair(arr20, tri_arr, donor_arr, m_ca, m_cg, b_23)
    h1b = _eval_h1_pair(arr20, tri_arr, donor_arr, m_ct, m_ca, b_23)
    h1_cg_vs_ct = _eval_h1_pair(arr20, tri_arr, donor_arr, m_ct, m_cg, b_23)
    h2 = _eval_h2_unclustered(arr20, tri_arr, donor_arr, m_ct, m_tv)

    b_m2 = arr20[:, OFF_IDX_20[-2]] if len(arr20) else np.zeros(0, dtype=np.uint8)
    b_m1 = arr20[:, OFF_IDX_20[-1]] if len(arr20) else np.zeros(0, dtype=np.uint8)
    is_ytca = (b_m1 == 3) & ((b_m2 == 1) | (b_m2 == 3))
    is_rtca = (b_m1 == 3) & ((b_m2 == 0) | (b_m2 == 2))
    ytca_rtca = {
        "YTCA_H1a_CG_vs_CA": _eval_h1_pair(arr20[is_ytca], tri_arr[is_ytca], donor_arr[is_ytca], m_ca[is_ytca], m_cg[is_ytca], b_23),
        "RTCA_H1a_CG_vs_CA": _eval_h1_pair(arr20[is_rtca], tri_arr[is_rtca], donor_arr[is_rtca], m_ca[is_rtca], m_cg[is_rtca], b_23),
        "YTCA_CG_vs_CT": _eval_h1_pair(arr20[is_ytca], tri_arr[is_ytca], donor_arr[is_ytca], m_ct[is_ytca], m_cg[is_ytca], b_23),
        "RTCA_CG_vs_CT": _eval_h1_pair(arr20[is_rtca], tri_arr[is_rtca], donor_arr[is_rtca], m_ct[is_rtca], m_cg[is_rtca], b_23),
        "YTCA_vs_RTCA_dd_CG_vs_CT": _eval_binary_dd(
            arr20[is_ytca | is_rtca], tri_arr[is_ytca | is_rtca],
            is_ytca[is_ytca | is_rtca], m_ct[is_ytca | is_rtca], m_cg[is_ytca | is_rtca],
            b_23, "YTCA_vs_RTCA",
        ),
    }

    out: Dict[str, object] = {
        "label": label,
        "counts": {
            "n_total": int(len(mc_arr)),
            "n_ct": int(m_ct.sum()),
            "n_cg": int(m_cg.sum()),
            "n_ca": int(m_ca.sum()),
            "n_donors": int(len(set(donor_arr.tolist()))) if len(donor_arr) else 0,
        },
        "H1a_CG_vs_CA": h1a,
        "H1b_CA_vs_CT_lt025": h1b,
        "H2a_cond_RC_odd": h2,
        "H2b_cond_off": h2,
        "direct_CG_vs_CT": h1_cg_vs_ct,
        "ytca_vs_rtca": ytca_rtca,
    }
    if with_rfd:
        out["RFD_H3"] = _compute_constitutive_rfd_h3(arr20, tri_arr, donor_arr, chr_l, pos_arr, ric_arr, m_ct, m_cg, b_23)

    if run_holm:
        p_raw = {
            "H1a_CG_vs_CA_1s_t": h1a["p_1s_pos_t"],
            "H1b_CA_vs_CT_lt025_t": h1b["p_upper_lt_025_t"],
            "H2a_cond_RC_odd_3df": h2["p_cond_RC_odd"],
            "H2b_cond_off_6df": h2["p_cond_off"],
        }
        p_holm = {k: float(f"{v:.3e}") for k, v in wi.holm_bonferroni(p_raw).items()}
        decisions = {
            "H1a": bool(h1a["K_inf_donors"] >= 10 and p_holm["H1a_CG_vs_CA_1s_t"] < 0.05 and h1a["gamma_hat"] > 0),
            "H1b": bool(h1b["K_inf_donors"] >= 10 and p_holm["H1b_CA_vs_CT_lt025_t"] < 0.05),
            "H2a": bool(p_holm["H2a_cond_RC_odd_3df"] < 0.05),
            "H2b": bool(p_holm["H2b_cond_off_6df"] < 0.05),
        }
        out["family_holm_p"] = p_holm
        out["family_pass_at_005"] = decisions
    return out


# ---------------------------------------------------------------------------
# Family 2 Accumulator (Exact P3-A Endogenous H4a/H4b/H5a/H5b Math)
# ---------------------------------------------------------------------------
class EndogenousFamilyAccumulator:
    """Chromosome-streaming accumulator for H4a, H4b, H5a, H5b, and pooled transversion checks."""

    def __init__(self, name: str, b_odd: np.ndarray, rng_seed: int, *, track_clusters: bool = False) -> None:
        self.name = name
        self.b_odd = b_odd
        self.rng = np.random.default_rng(rng_seed)
        self.track_clusters = track_clusters

        subs = wp.build_named_subspaces()
        phys_subs = wp.build_biophys_subspaces()
        self.B_phys3 = phys_subs["phys_dG_Roll_Twist_3df"]
        self.B_rce = subs["V4_rc_even_6df"]
        self.B_rco = subs["V4_rc_odd_3df"]

        self.target_pairs = [(-5, -4), (-5, -3)]
        self.U_h4 = {pr: np.zeros(9, dtype=np.float64) for pr in self.target_pairs}
        self.I_h4 = {pr: np.zeros((9, 9), dtype=np.float64) for pr in self.target_pairs}
        self.Ublk_h4: Dict[Tuple[int, int], Dict[Tuple[str, int], np.ndarray]] = {pr: {} for pr in self.target_pairs}
        self.n_h4_fg = 0

        self.h5_keys = ("h5a", "h5b", "tv_vs_ct", "sec_cg_ca")
        self.U_h5 = {k: np.zeros(9, dtype=np.float64) for k in self.h5_keys}
        self.I_h5 = {k: np.zeros((9, 9), dtype=np.float64) for k in self.h5_keys}
        self.Ublk_h5: Dict[str, Dict[Tuple[str, int], np.ndarray]] = {k: {} for k in self.h5_keys}
        self.h5_counts = {0: 0, 1: 0, 2: 0}

        self.cluster_u: Dict[str, Dict[str, float]] = {"h5a": defaultdict(float), "h5b": defaultdict(float), "tv_vs_ct": defaultdict(float)}
        self.cluster_h: Dict[str, Dict[str, float]] = {"h5a": defaultdict(float), "h5b": defaultdict(float), "tv_vs_ct": defaultdict(float)}
        self.n_pass_noncpg = 0

    def add_chromosome(
        self,
        chrom: str,
        arr_ch: np.ndarray,
        valid51: np.ndarray,
        gc51: np.ndarray,
        pos_a: np.ndarray,
        cls_a: np.ndarray,
        rc_a: np.ndarray,
        cluster_ids: Optional[np.ndarray] = None,
    ) -> None:
        """Process filtered non-CpG SNVs (already donor-deduped & min_dist>=10) on one autosome."""
        if len(pos_a) == 0:
            return
        L = len(arr_ch)
        in_bnd = (pos_a >= HALF_WIN + GC_HALF) & (pos_a < L - HALF_WIN - GC_HALF) & valid51[pos_a]
        if not np.any(in_bnd):
            return
        pos_a, cls_a, rc_a = pos_a[in_bnd], cls_a[in_bnd], rc_a[in_bnd]
        if cluster_ids is not None:
            cluster_ids = cluster_ids[in_bnd]

        self.n_pass_noncpg += int(len(pos_a))
        fg_arr = arr_ch[pos_a[:, None] + OFFS_REL[None, :]]
        fg_arr[rc_a] = COMP_LUT[fg_arr[rc_a, ::-1]]
        tri_fg = fg_arr[:, 9].astype(np.int32) * 4 + fg_arr[:, 10].astype(np.int32)

        is_vcn = fg_arr[:, 9] != 3
        i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
        for c_id in (0, 1, 2):
            self.h5_counts[c_id] += int(np.sum(is_vcn & (cls_a == c_id)))

        def _accum_h5(key: str, m_a: np.ndarray, m_b: np.ndarray) -> None:
            m = m_a | m_b
            if not np.any(m):
                return
            y = m_b[m].astype(np.int8)
            a_m = fg_arr[m]
            tr_m = tri_fg[m]
            p_m = pos_a[m]
            t0_t, t1_t = wp.build_stratified_2sample_tables(a_m, y, tr_m, i2, i3)
            res = wp.score_and_fisher_2sample(t0_t, t1_t)
            self.U_h5[key] += res["U"]
            self.I_h5[key] += res["I"]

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
            blk = p_m // 50_000
            uniq_b, inv_b = np.unique(blk, return_inverse=True)
            K_b = len(uniq_b)
            Qv = wp.Q_V4[cell]
            U_blk = np.zeros((K_b, 9), dtype=np.float64)
            for q in range(9):
                U_blk[:, q] = np.bincount(inv_b, weights=resid * Qv[:, q], minlength=K_b)
            blk_dict = self.Ublk_h5[key]
            for bi, b_id in enumerate(uniq_b):
                k_b = (chrom, int(b_id))
                if k_b in blk_dict:
                    blk_dict[k_b] += U_blk[bi]
                else:
                    blk_dict[k_b] = U_blk[bi].copy()

            if self.track_clusters and cluster_ids is not None and key in ("h5a", "h5b", "tv_vs_ct"):
                cl_m = cluster_ids[m]
                uniq_cl, inv_cl = np.unique(cl_m, return_inverse=True)
                flat = ((inv_cl * 16 + tr_m) * 2 + y.astype(np.int64)) * 16 + cell
                tens = np.bincount(flat, minlength=len(uniq_cl) * 512).reshape(len(uniq_cl), 16, 2, 16)
                for ci, cl_name in enumerate(uniq_cl):
                    if not np.any((tens[ci, :, 0, :].sum(axis=1) > 0) & (tens[ci, :, 1, :].sum(axis=1) > 0)):
                        continue
                    rk = wp.score_and_fisher_2sample(
                        [tens[ci, s, 0].reshape(4, 4) for s in range(16)],
                        [tens[ci, s, 1].reshape(4, 4) for s in range(16)],
                    )
                    self.cluster_u[key][str(cl_name)] += float(self.b_odd @ rk["U"])
                    self.cluster_h[key][str(cl_name)] += float(self.b_odd @ rk["I"] @ self.b_odd)

        _accum_h5("h5a", is_vcn & (cls_a == 0), is_vcn & (cls_a == 1))
        _accum_h5("h5b", is_vcn & (cls_a == 0), is_vcn & (cls_a == 2))
        _accum_h5("tv_vs_ct", is_vcn & (cls_a == 0), is_vcn & ((cls_a == 1) | (cls_a == 2)))
        _accum_h5("sec_cg_ca", is_vcn & (cls_a == 2), is_vcn & (cls_a == 1))

        N_CTRL = 2
        for cid in range(6):
            idxs = np.flatnonzero(cls_a == cid)
            if len(idxs) == 0:
                continue
            pyr_b = 1 if cid < 3 else 3
            rc_b = 3 - pyr_b
            ch_fg, ch_bg, ch_pos_f, ch_pos_b = [], [], [], []
            for idx_i in idxs:
                pos0 = int(pos_a[idx_i])
                l_b = int(fg_arr[idx_i, 9])
                r_b = int(fg_arr[idx_i, 10])
                gc_t = int(gc51[pos0])
                cpos = pos0 + CAND_OFFSETS
                cpos = cpos[valid51[cpos] & (np.abs(gc51[cpos] - gc_t) <= 1)]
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
                ch_pos_f.append(pos0)
                for pi in pick:
                    if pi < len(gf):
                        cp = gf[pi]
                        ch_bg.append(arr_ch[cp + OFFS_REL])
                    else:
                        cp = gr[pi - len(gf)]
                        ch_bg.append(COMP_LUT[arr_ch[cp + OFFS_REL][::-1]])
                    ch_pos_b.append(int(cp))
            if not ch_fg:
                continue
            f_a = np.vstack(ch_fg)
            b_a = np.vstack(ch_bg)
            self.n_h4_fg += len(f_a)
            arr_c = np.vstack([f_a, b_a])
            grp_c = np.concatenate([np.ones(len(f_a), dtype=np.int8), np.zeros(len(b_a), dtype=np.int8)])
            pos_c = np.concatenate([np.array(ch_pos_f, dtype=np.int64), np.array(ch_pos_b, dtype=np.int64)])
            tri_c = arr_c[:, 9].astype(np.int32) * 4 + arr_c[:, 10].astype(np.int32)
            blk_c = pos_c // 50_000
            uniq_bc, inv_bc = np.unique(blk_c, return_inverse=True)
            K_bc = len(uniq_bc)

            for pr in self.target_pairs:
                i1, i2_p = OFF_IDX_20[pr[0]], OFF_IDX_20[pr[1]]
                t0_c, t1_c = wp.build_stratified_2sample_tables(arr_c, grp_c, tri_c, i1, i2_p)
                rc = wp.score_and_fisher_2sample(t0_c, t1_c)
                self.U_h4[pr] += rc["U"]
                self.I_h4[pr] += rc["I"]
                cell_c = arr_c[:, i1].astype(np.int64) * 4 + arr_c[:, i2_p].astype(np.int64)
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
                blk_dict = self.Ublk_h4[pr]
                for q in range(9):
                    sums_q = np.bincount(inv_bc, weights=res_c * Qv[:, q], minlength=K_bc)
                    for bi, b_id in enumerate(uniq_bc):
                        k_b = (chrom, int(b_id))
                        if k_b not in blk_dict:
                            blk_dict[k_b] = np.zeros(9, dtype=np.float64)
                        blk_dict[k_b][q] += sums_q[bi]

    def finalize(self, *, run_holm: bool = True) -> dict:
        def _summarize_h4(pr: Tuple[int, int]) -> dict:
            blk_rows = list(self.Ublk_h4[pr].values())
            if not blk_rows:
                return {
                    "pair": list(pr), "n_fg_matched": 0, "n_blocks_50kb": 0,
                    "T9_sand": 0.0, "p_T9_sand": 1.0,
                    "T_dG_Roll_Twist_3df_sand": 0.0, "p_dG_Roll_Twist_3df_sand": 1.0,
                    "T_cond_RC_even_given_odd": 0.0, "T_cond_RC_odd_given_even": 0.0,
                    "rc_even_dominates": False,
                }
            U_blk = np.vstack(blk_rows)
            U, I = self.U_h4[pr], 0.5 * (self.I_h4[pr] + self.I_h4[pr].T)
            res_t9 = wi.block_sandwich_subspace_test(U_blk, I, np.eye(9, dtype=np.float64))
            res_p3 = wi.block_sandwich_subspace_test(U_blk, I, self.B_phys3)
            c_rce = wp.conditional_subspace_test(U, I, self.B_rce)
            c_rco = wp.conditional_subspace_test(U, I, self.B_rco)
            return {
                "pair": list(pr),
                "n_fg_matched": int(self.n_h4_fg),
                "n_blocks_50kb": len(blk_rows),
                "T9_sand": round(float(res_t9["T_sand"]), 2),
                "p_T9_sand": float(f"{res_t9['p_sand']:.3e}"),
                "T_dG_Roll_Twist_3df_sand": round(float(res_p3["T_sand"]), 2),
                "p_dG_Roll_Twist_3df_sand": float(f"{res_p3['p_sand']:.3e}"),
                "T_cond_RC_even_given_odd": round(float(c_rce["T"]), 2),
                "T_cond_RC_odd_given_even": round(float(c_rco["T"]), 2),
                "rc_even_dominates": bool(c_rce["T"] > c_rco["T"]),
            }

        def _summarize_h5(key: str, n_a: int, n_b: int) -> dict:
            blk_rows = list(self.Ublk_h5[key].values())
            if not blk_rows or n_a == 0 or n_b == 0:
                return {
                    "n_a": int(n_a), "n_b": int(n_b), "n_blocks_50kb": len(blk_rows),
                    "alpha_odd_cond_rc_even6": 0.0, "se_sand": float("inf"),
                    "Z_odd_cond_rc_even6_sand": 0.0, "p_2s_sand": 1.0,
                }
            U_blk = np.vstack(blk_rows)
            res = wi.block_sandwich_conditional_z(U_blk, self.I_h5[key], self.b_odd, self.B_rce, U_tot=self.U_h5[key])
            return {
                "n_a": int(n_a), "n_b": int(n_b), "n_blocks_50kb": len(blk_rows),
                "alpha_odd_cond_rc_even6": round(float(res["alpha"]), 4),
                "se_sand": round(float(res["se_sand"]), 4),
                "Z_odd_cond_rc_even6_sand": round(float(res["Z_sand"]), 2),
                "p_2s_sand": float(f"{res['p_2s_sand']:.3e}"),
            }

        h4a = _summarize_h4((-5, -4))
        h4b = _summarize_h4((-5, -3))
        h5a = _summarize_h5("h5a", self.h5_counts[0], self.h5_counts[1])
        h5b = _summarize_h5("h5b", self.h5_counts[0], self.h5_counts[2])
        tv_vs_ct = _summarize_h5("tv_vs_ct", self.h5_counts[0], self.h5_counts[1] + self.h5_counts[2])
        h5_sec = _summarize_h5("sec_cg_ca", self.h5_counts[2], self.h5_counts[1])

        out: Dict[str, object] = {
            "cohort": self.name,
            "n_pass_noncpg_snvs": self.n_pass_noncpg,
            "H4a_m5m4_biophys": h4a,
            "H4b_m5m3_palindromic": h4b,
            "H5a_VCN_CG_vs_CT": h5a,
            "H5b_VCN_CA_vs_CT": h5b,
            "secondary_pooled_VCN_TV_vs_CT": tv_vs_ct,
            "secondary_VCN_CG_vs_CA": h5_sec,
        }

        if self.track_clusters:
            cr1_out = {}
            for key in ("h5a", "h5b", "tv_vs_ct"):
                cls_names = sorted(self.cluster_u[key].keys())
                if cls_names:
                    u_arr = np.array([self.cluster_u[key][k] for k in cls_names], dtype=np.float64)
                    h_arr = np.array([self.cluster_h[key][k] for k in cls_names], dtype=np.float64)
                    cr1_out[key] = wi.cr1_cluster_1df(u_arr, h_arr)
                else:
                    cr1_out[key] = wi.cr1_cluster_1df(np.array([]), np.array([]))
            out["donor_cluster_cr1"] = cr1_out

        if run_holm:
            p_raw = {
                "H4a_m5m4_dG_Roll_Twist_3df_sand": h4a["p_dG_Roll_Twist_3df_sand"],
                "H4b_m5m3_T9_sand": h4b["p_T9_sand"],
                "H5a_VCN_CG_vs_CT_Zodd_sand_2s": h5a["p_2s_sand"],
                "H5b_VCN_CA_vs_CT_Zodd_sand_2s": h5b["p_2s_sand"],
            }
            p_holm = {k: float(f"{v:.3e}") for k, v in wi.holm_bonferroni(p_raw).items()}
            decisions = {
                "H4a": bool(p_holm["H4a_m5m4_dG_Roll_Twist_3df_sand"] < 0.05 and h4a["rc_even_dominates"]),
                "H4b": bool(p_holm["H4b_m5m3_T9_sand"] < 0.05 and h4b["rc_even_dominates"]),
                "H5a": bool(p_holm["H5a_VCN_CG_vs_CT_Zodd_sand_2s"] < 0.05 and h5a["Z_odd_cond_rc_even6_sand"] > 0),
                "H5b": bool(p_holm["H5b_VCN_CA_vs_CT_Zodd_sand_2s"] < 0.05 and h5b["Z_odd_cond_rc_even6_sand"] > 0),
            }
            out["family_holm_p"] = p_holm
            out["family_pass_at_005"] = decisions
        return out


# ---------------------------------------------------------------------------
# Archive Parsers & Donor-Level Deduplication
# ---------------------------------------------------------------------------
def parse_somamutdb_meta(path: Path) -> Dict[Tuple[str, str], Tuple[str, str, str]]:
    """Return {(Paper_ID, Sample): (IndividualID, Tissue, GenomeWide)}."""
    meta: Dict[Tuple[str, str], Tuple[str, str, str]] = {}
    with path.open("r", encoding="utf-8", errors="ignore") as f:
        f.readline()
        for ln in f:
            ps = ln.rstrip("\r\n").split("\t")
            if len(ps) >= 13:
                meta[(ps[0], ps[7])] = (ps[2], ps[5], ps[12])
    return meta


def parse_wang2023_normal() -> Tuple[List[dict], Dict[str, list]]:
    """Parse Wang et al. (2023) Normal small intestine crypt VCFs (excluding Coeliac)."""
    recs: Dict[str, list] = defaultdict(list)
    samples: List[dict] = []
    with tarfile.open(SMALL_BOWEL_TGZ, "r:gz") as tf:
        csv_m = [m for m in tf.getmembers() if m.name.endswith("Supplementary_Table4_crypt_summary.csv")][0]
        meta_rows = {r["sample"]: r for r in csv.DictReader(io.TextIOWrapper(tf.extractfile(csv_m), encoding="utf-8"))}
        for m in tf.getmembers():
            if not m.isfile() or "/data/vcf/" not in m.name or not m.name.endswith("_final_snp.vcf"):
                continue
            sname = m.name.split("/")[-1].replace("_final_snp.vcf", "")
            r = meta_rows.get(sname)
            if not r or r["condition"] != "Normal":
                continue
            sidx = len(samples)
            samples.append({
                "sample": sname,
                "donor": r["patient"],
                "apobec_pos": r["APOBEC_positive"].upper() == "TRUE",
            })
            fobj = tf.extractfile(m)
            assert fobj is not None
            for ln in fobj:
                if ln.startswith(b"#"):
                    continue
                ps = ln.decode("ascii", "ignore").rstrip("\r\n").split("\t")
                if len(ps) < 7 or ps[6] not in ("PASS", "."):
                    continue
                ref, alt = ps[3], ps[4]
                if len(ref) != 1 or len(alt) != 1 or ref == alt:
                    continue
                ri, ai = BASE_MAP.get(ref), BASE_MAP.get(alt)
                if ri is None or ai is None:
                    continue
                ch = ps[0] if ps[0].startswith("chr") else f"chr{ps[0]}"
                if ch not in VALID_CHROMS_X:
                    continue
                recs[ch].append((int(ps[1]) - 1, sidx, ri, ai))
    return samples, recs


def parse_somamutdb_tar(
    tgz_path: Path,
    pid: str,
    meta: Dict[Tuple[str, str], Tuple[str, str, str]],
    *,
    allowed_chroms: set,
    excl_tissues: Tuple[str, ...] = (),
) -> Tuple[List[dict], Dict[str, list]]:
    """Parse a SomaMutDB hg19 VCF tarball restricting strictly to GenomeWide == WGS."""
    recs: Dict[str, list] = defaultdict(list)
    samples: List[dict] = []
    with tarfile.open(tgz_path, "r:gz") as tf:
        for m in tf.getmembers():
            if not m.isfile():
                continue
            sname = m.name.split("/")[-1].replace(".vcf", "")
            info = meta.get((pid, sname))
            if info is None and sname.endswith(("_WGS", "_WES")):
                info = meta.get((pid, sname[:-4]))
            if info is None:
                continue
            donor_id, tissue, gw = info
            if gw != "WGS" or tissue in excl_tissues:
                continue
            sidx = len(samples)
            samples.append({"sample": sname, "donor": donor_id, "tissue": tissue})
            fobj = tf.extractfile(m)
            assert fobj is not None
            for ln in fobj:
                if ln.startswith(b"#"):
                    continue
                ps = ln.decode("ascii", "ignore").rstrip("\r\n").split("\t")
                if len(ps) < 7 or ps[6] not in ("PASS", "."):
                    continue
                ref, alt = ps[3], ps[4]
                if len(ref) != 1 or len(alt) != 1 or ref == alt:
                    continue
                ri, ai = BASE_MAP.get(ref), BASE_MAP.get(alt)
                if ri is None or ai is None:
                    continue
                ch = ps[0] if ps[0].startswith("chr") else f"chr{ps[0]}"
                if ch not in allowed_chroms:
                    continue
                recs[ch].append((int(ps[1]) - 1, sidx, ri, ai))
    return samples, recs


def _sample_dedup_and_mindist(pos: np.ndarray, grp: np.ndarray, tie: np.ndarray, min_dist: int = 10) -> np.ndarray:
    """Sort by (grp, pos, tie), drop duplicate (grp, pos, tie), drop pairs with dist < min_dist in same grp."""
    if len(pos) == 0:
        return np.zeros(0, dtype=bool)
    order = np.lexsort((tie, pos, grp))
    p_s, g_s, t_s = pos[order], grp[order], tie[order]
    dup = np.zeros(len(order), dtype=bool)
    if len(order) >= 2:
        dup[1:] = (g_s[1:] == g_s[:-1]) & (p_s[1:] == p_s[:-1]) & (t_s[1:] == t_s[:-1])
    keep_u = np.flatnonzero(~dup)
    p_u, g_u = p_s[keep_u], g_s[keep_u]
    bad = np.zeros(len(keep_u), dtype=bool)
    if len(keep_u) >= 2:
        close = (g_u[1:] == g_u[:-1]) & ((p_u[1:] - p_u[:-1]) < min_dist)
        bad[:-1] |= close
        bad[1:] |= close
    surv = order[keep_u[~bad]]
    mask = np.zeros(len(pos), dtype=bool)
    mask[surv] = True
    return mask


def _donor_dedup_arrays(
    pos: np.ndarray,
    didx: np.ndarray,
    alt: np.ndarray,
    score: Optional[np.ndarray] = None,
    min_dist: int = 10,
) -> np.ndarray:
    """Return sorted index array into inputs deduplicated by (donor, pos, alt) + min_dist>=10 per donor."""
    if len(pos) == 0:
        return np.zeros(0, dtype=np.int64)
    if score is None:
        order = np.lexsort((alt, pos, didx))
    else:
        # Highest score comes first for each (didx, pos, alt)
        order = np.lexsort((-score, alt, pos, didx))
    p_s, d_s, a_s = pos[order], didx[order], alt[order]
    dup = np.zeros(len(order), dtype=bool)
    if len(order) >= 2:
        dup[1:] = (d_s[1:] == d_s[:-1]) & (p_s[1:] == p_s[:-1]) & (a_s[1:] == a_s[:-1])
    uniq_idx = order[~dup]
    if len(uniq_idx) < 2:
        return uniq_idx
    p_u, d_u = pos[uniq_idx], didx[uniq_idx]
    close = (d_u[1:] == d_u[:-1]) & ((p_u[1:] - p_u[:-1]) < min_dist)
    bad = np.zeros(len(uniq_idx), dtype=bool)
    bad[:-1] |= close
    bad[1:] |= close
    return uniq_idx[~bad]


# ---------------------------------------------------------------------------
# Family P3C-1 Runner (Wang 2023 Normal Small Intestine + Lawson 2020 Bladder WGS)
# ---------------------------------------------------------------------------
def run_family_p3c_1(
    b_23: np.ndarray,
    b_odd: np.ndarray,
    bio_sigs: List[str],
    W_bio: np.ndarray,
    luts: Dict[str, np.ndarray],
    somameta: Dict[Tuple[str, str], Tuple[str, str, str]],
) -> dict:
    """Stream hg19 twice to run P3C-1A (Wang 2023), P3C-1B (Lawson 2020 WGS), and pooled normal checks."""
    t0 = time.time()
    idx_s2 = bio_sigs.index("SBS2")
    idx_s13 = bio_sigs.index("SBS13")

    wang_samples, wang_recs = parse_wang2023_normal()
    law_samples, law_recs = parse_somamutdb_tar(SOMAMUTDB_16_TGZ, "16", somameta, allowed_chroms=VALID_CHROMS_X)

    wang_donors = {s["donor"] for s in wang_samples}
    law_donors = {s["donor"] for s in law_samples}
    assert len(wang_donors & law_donors) == 0, f"Donor overlap between P3C-1A and P3C-1B: {wang_donors & law_donors}"

    cohorts_raw = {
        "P3C-1A": (wang_samples, wang_recs),
        "P3C-1B": (law_samples, law_recs),
    }

    # Build donor integer indices per cohort
    donor_maps: Dict[str, Tuple[List[str], np.ndarray]] = {}
    for cname, (samps, _) in cohorts_raw.items():
        d_names = sorted({s["donor"] for s in samps})
        d_to_i = {d: i for i, d in enumerate(d_names)}
        s_to_d = np.array([d_to_i[s["donor"]] for s in samps], dtype=np.int32)
        donor_maps[cname] = (d_names, s_to_d)

    c96 = {k: np.zeros((len(v[0]), 96), dtype=np.float64) for k, v in cohorts_raw.items()}
    qc_ref = {k: defaultdict(int) for k in cohorts_raw}
    kept_ch: Dict[str, Dict[str, tuple]] = {k: {} for k in cohorts_raw}

    # Pass 1: ref match, valid21, per-sample c96
    for ch, arr in iter_hg19_chroms(VALID_CHROMS_X):
        v21, _ = compute_valid_half_and_gc51(arr, need_gc51=False)
        L = len(arr)
        for cname, (_, recs_d) in cohorts_raw.items():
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
            rmask = (b0 >= 4) | (~v21[pos])
            qc_ref[cname]["n_repeat_masked_skip"] += int(np.sum(rmask))
            ok_v = ~rmask
            pos, sid, ri, ai, b0 = pos[ok_v], sid[ok_v], ri[ok_v], ai[ok_v], b0[ok_v]
            if len(pos) == 0:
                continue
            rok = b0 == ri
            qc_ref[cname]["n_ref_ok"] += int(np.sum(rok))
            qc_ref[cname]["n_ref_mismatch"] += int(np.sum(~rok))
            pos, sid, ri, ai = pos[rok], sid[rok], ri[rok], ai[rok]
            if len(pos) == 0:
                continue

            # Sample-level dedup + min_dist>=10 for clean c96 NNLS
            bl, br = arr[pos - 1], arr[pos + 1]
            ch96 = luts["ch96"][ri, ai, bl, br]
            cls6 = luts["cls6"][ri, ai, bl, br]
            tri16 = luts["tri16"][ri, ai, bl, br]
            ric = luts["ric"][ri, ai, bl, br]
            tcw = luts["tcw"][ri, ai, bl, br]
            cpg = luts["cpg"][ri, ai, bl, br]

            s_clean_mask = _sample_dedup_and_mindist(pos, sid, ai, min_dist=10)
            np.add.at(c96[cname], (sid[s_clean_mask], ch96[s_clean_mask]), 1.0)
            kept_ch[cname][ch] = (pos, sid, ai, ch96, cls6, tri16, ric, tcw, cpg)

    for cname in cohorts_raw:
        tot_r = qc_ref[cname]["n_ref_ok"] + qc_ref[cname]["n_ref_mismatch"]
        if tot_r == 0 or (qc_ref[cname]["n_ref_mismatch"] / tot_r) > 0.001:
            raise RuntimeError(f"HG19 REF MISMATCH GATE FAILED for {cname}: {dict(qc_ref[cname])}")

    # Biological COSMIC v3 NNLS per sample
    nnls_info: Dict[str, dict] = {}
    for cname, (samps, _) in cohorts_raw.items():
        n_s = len(samps)
        clean_bio = np.zeros(n_s, dtype=bool)
        ap_bio_ge50 = np.zeros(n_s, dtype=bool)
        p_s2 = np.zeros((n_s, 96), dtype=np.float64)
        p_s13 = np.zeros((n_s, 96), dtype=np.float64)
        qc_n = defaultdict(int)
        for si in range(n_s):
            c = c96[cname][si]
            if c.sum() < 50:
                qc_n["lt50"] += 1
                continue
            e, _ = nnls(W_bio, c)
            recon = W_bio @ e
            denom = float(np.linalg.norm(recon) * np.linalg.norm(c))
            acc = float((recon @ c) / denom) if denom > 0 else 0.0
            if acc < 0.70:
                qc_n["acc_lt070"] += 1
                continue
            clean_bio[si] = True
            qc_n["retained"] += 1
            num = W_bio * e[None, :]
            den = num.sum(axis=1)
            ok = den > 0
            p_s2[si, ok] = num[ok, idx_s2] / den[ok]
            p_s13[si, ok] = num[ok, idx_s13] / den[ok]
            if float(e[idx_s2] + e[idx_s13]) >= 50.0:
                ap_bio_ge50[si] = True
                qc_n["apobec_sbs2_13_ge50"] += 1
        active_mask = np.array([s["apobec_pos"] for s in samps], dtype=bool) if cname == "P3C-1A" else ap_bio_ge50
        nnls_info[cname] = {
            "clean_bio": clean_bio,
            "ap_bio_ge50": ap_bio_ge50,
            "active_mask": active_mask,
            "p_s2": p_s2,
            "p_s13": p_s13,
            "qc": dict(qc_n),
        }

    # Pass 2 over hg19: extract w20 for primary TCW, sensitivity Bio-NNLS, & run secondary VCN endogenous
    # Storage buckets for primary TCW & sensitivity Bio-NNLS
    def _empty_bucket():
        return {"donor": [], "chr": [], "pos": [], "ric": [], "mc": [], "tri": [], "w20": []}

    tcw_bkt = {"P3C-1A": _empty_bucket(), "P3C-1B": _empty_bucket()}
    nnls_bkt = {"P3C-1A": _empty_bucket(), "P3C-1B": _empty_bucket()}
    vcn_acc = {
        "P3C-1A": EndogenousFamilyAccumulator("P3C-1A_Wang2023_Normal_Endogenous", b_odd, rng_seed=20260405),
        "P3C-1B": EndogenousFamilyAccumulator("P3C-1B_Lawson2020_WGS_Endogenous", b_odd, rng_seed=20260405),
    }

    for ch, arr in iter_hg19_chroms(VALID_CHROMS_X):
        is_auto = ch in VALID_AUTOSOMES
        v51 = gc51 = None
        if is_auto:
            v51, gc51 = compute_valid_half_and_gc51(arr, need_gc51=True)

        for cname in ("P3C-1A", "P3C-1B"):
            if ch not in kept_ch[cname]:
                continue
            pos, sid, ai, ch96, cls6, tri16, ric, tcw, cpg = kept_ch[cname][ch]
            d_names, s_to_d = donor_maps[cname]
            didx = s_to_d[sid]
            ni = nnls_info[cname]

            # (a) Primary TCW in active samples (donor-deduped)
            m_act = ni["active_mask"][sid] & tcw & (cls6 >= 0) & (cls6 < 3)
            if np.any(m_act):
                sub_idx = np.flatnonzero(m_act)
                keep_local = _donor_dedup_arrays(pos[sub_idx], didx[sub_idx], ai[sub_idx], score=None, min_dist=10)
                sel = sub_idx[keep_local]
                if len(sel) > 0:
                    w20 = arr[pos[sel][:, None] + OFFS_REL[None, :]]
                    neg = ~ric[sel]
                    if np.any(neg):
                        w20[neg] = COMP_LUT[w20[neg, ::-1]]
                    b = tcw_bkt[cname]
                    b["donor"].extend(d_names[d] for d in didx[sel])
                    b["chr"].extend([ch] * len(sel))
                    b["pos"].append(pos[sel].astype(np.int64))
                    b["ric"].append(ric[sel])
                    b["mc"].append(cls6[sel])
                    b["tri"].append(tri16[sel].astype(np.int32))
                    b["w20"].append(w20)

            # (b) Secondary Bio-NNLS p >= 0.70 (donor-deduped keeping max(p_s2, p_s13))
            m_cln = ni["clean_bio"][sid] & (cls6 >= 0) & (cls6 < 3)
            if np.any(m_cln):
                sub_idx = np.flatnonzero(m_cln)
                ps2_v = ni["p_s2"][sid[sub_idx], ch96[sub_idx]]
                ps13_v = ni["p_s13"][sid[sub_idx], ch96[sub_idx]]
                sc_v = np.maximum(ps2_v, ps13_v)
                keep_local = _donor_dedup_arrays(pos[sub_idx], didx[sub_idx], ai[sub_idx], score=sc_v, min_dist=10)
                sel_c = sub_idx[keep_local]
                ps2_s = ni["p_s2"][sid[sel_c], ch96[sel_c]]
                ps13_s = ni["p_s13"][sid[sel_c], ch96[sel_c]]
                mc_s = cls6[sel_c]
                is_s2 = (ps2_s >= 0.70) & (ps13_s < 0.70) & (mc_s == 0)
                is_s13 = (ps13_s >= 0.70) & (ps2_s < 0.70) & ((mc_s == 1) | (mc_s == 2))
                sel = sel_c[is_s2 | is_s13]
                if len(sel) > 0:
                    w20 = arr[pos[sel][:, None] + OFFS_REL[None, :]]
                    neg = ~ric[sel]
                    if np.any(neg):
                        w20[neg] = COMP_LUT[w20[neg, ::-1]]
                    b = nnls_bkt[cname]
                    b["donor"].extend(d_names[d] for d in didx[sel])
                    b["chr"].extend([ch] * len(sel))
                    b["pos"].append(pos[sel].astype(np.int64))
                    b["ric"].append(ric[sel])
                    b["mc"].append(cls6[sel])
                    b["tri"].append(tri16[sel].astype(np.int32))
                    b["w20"].append(w20)

            # (c) Secondary VCN non-CpG endogenous across all samples (autosomes, valid51, non-CpG)
            if is_auto and v51 is not None and gc51 is not None:
                m_noncpg = (~cpg) & (cls6 >= 0)
                if np.any(m_noncpg):
                    sub_idx = np.flatnonzero(m_noncpg)
                    keep_local = _donor_dedup_arrays(pos[sub_idx], didx[sub_idx], cls6[sub_idx], score=None, min_dist=10)
                    sel = sub_idx[keep_local]
                    rc_flag = cls6[sel] >= 3
                    # Recompute exact ref_is_RC from ref base (cls6>=3 has ric=False, so infer directly from arr[pos]):
                    # In hg19 arr: 0=A, 1=C, 2=G, 3=T -> purines (A=0, G=2) are on minus pyrimidine strand!
                    b0_sel = arr[pos[sel]]
                    rc_bool = (b0_sel == 0) | (b0_sel == 2)
                    vcn_acc[cname].add_chromosome(ch, arr, v51, gc51, pos[sel].astype(np.int64), cls6[sel], rc_bool)

    kept_ch.clear()

    def _finalize_bucket(b: dict):
        if not b["donor"]:
            return (
                np.zeros((0, 20), dtype=np.uint8),
                np.zeros(0, dtype=np.int32),
                np.array([], dtype=object),
                np.zeros(0, dtype=np.int8),
                [],
                np.zeros(0, dtype=np.int64),
                np.zeros(0, dtype=bool),
            )
        return (
            np.vstack(b["w20"]),
            np.concatenate(b["tri"]),
            np.array(b["donor"], dtype=object),
            np.concatenate(b["mc"]),
            b["chr"],
            np.concatenate(b["pos"]),
            np.concatenate(b["ric"]),
        )

    t1a = _finalize_bucket(tcw_bkt["P3C-1A"])
    t1b = _finalize_bucket(tcw_bkt["P3C-1B"])
    n1a = _finalize_bucket(nnls_bkt["P3C-1A"])
    n1b = _finalize_bucket(nnls_bkt["P3C-1B"])

    res_1a = _summarize_family1_block("P3C-1A_Wang2023_Normal_SmallIntestine_TCW", *t1a, b_23, run_holm=True, with_rfd=True)
    res_1b = _summarize_family1_block("P3C-1B_Lawson2020_Normal_Bladder_WGS_TCW", *t1b, b_23, run_holm=True, with_rfd=True)

    # Pooled normal epithelial APOBEC (P3C-1A + P3C-1B, 0 overlapping donors)
    pooled_t = (
        np.vstack([t1a[0], t1b[0]]),
        np.concatenate([t1a[1], t1b[1]]),
        np.concatenate([t1a[2], t1b[2]]),
        np.concatenate([t1a[3], t1b[3]]),
        t1a[4] + t1b[4],
        np.concatenate([t1a[5], t1b[5]]),
        np.concatenate([t1a[6], t1b[6]]),
    )
    res_pool = _summarize_family1_block("P3C-1_Pooled_Normal_SmallIntestine_Plus_Bladder_TCW", *pooled_t, b_23, run_holm=False, with_rfd=True)

    sec_nnls_1a = _summarize_family1_block("P3C-1A_BioNNLS_p070_sensitivity", *n1a, b_23, run_holm=False, with_rfd=False)
    sec_nnls_1b = _summarize_family1_block("P3C-1B_BioNNLS_p070_sensitivity", *n1b, b_23, run_holm=False, with_rfd=False)

    print(f"[P3C-1] Complete ({time.time() - t0:.1f}s) | P3C-1A pass={res_1a['family_pass_at_005']} | P3C-1B pass={res_1b['family_pass_at_005']}", flush=True)
    return {
        "runtime_sec": round(time.time() - t0, 2),
        "donor_overlap_check": len(wang_donors & law_donors),
        "P3C-1A_Wang2023_Normal_SmallIntestine": {
            "qc": {**dict(qc_ref["P3C-1A"]), **nnls_info["P3C-1A"]["qc"], "n_normal_crypts": len(wang_samples), "n_normal_donors": len(wang_donors), "n_apobec_pos_crypts": int(nnls_info["P3C-1A"]["active_mask"].sum())},
            "confirmatory": res_1a,
            "secondary_bio_nnls_p070": sec_nnls_1a,
            "secondary_endogenous_VCN": vcn_acc["P3C-1A"].finalize(run_holm=False),
        },
        "P3C-1B_Lawson2020_Normal_Bladder_WGS": {
            "qc": {**dict(qc_ref["P3C-1B"]), **nnls_info["P3C-1B"]["qc"], "n_wgs_biopsies": len(law_samples), "n_wgs_donors": len(law_donors), "n_sbs2_13_ge50_biopsies": int(nnls_info["P3C-1B"]["active_mask"].sum())},
            "confirmatory": res_1b,
            "secondary_bio_nnls_p070": sec_nnls_1b,
            "secondary_endogenous_VCN": vcn_acc["P3C-1B"].finalize(run_holm=False),
        },
        "secondary_P3C-1_pooled": res_pool,
    }


# ---------------------------------------------------------------------------
# Family P3C-2 Runner (Abascal 2021 NanoSeq + Moore 2021 Pan-Body)
# ---------------------------------------------------------------------------
def run_family_p3c_2(
    b_23: np.ndarray,
    b_odd: np.ndarray,
    luts: Dict[str, np.ndarray],
    somameta: Dict[Tuple[str, str], Tuple[str, str, str]],
) -> dict:
    """Stream hg19 once across P3C-2A (Abascal NanoSeq) and P3C-2B (Moore Pan-Body excl. Small Intestine)."""
    t0 = time.time()
    nano_samps, nano_recs = parse_somamutdb_tar(SOMAMUTDB_33_TGZ, "33", somameta, allowed_chroms=VALID_CHROMS_X)
    moore_samps, moore_recs = parse_somamutdb_tar(
        SOMAMUTDB_35_TGZ, "35", somameta, allowed_chroms=VALID_AUTOSOMES, excl_tissues=("Small intestine",),
    )

    nano_donors = sorted({s["donor"] for s in nano_samps})
    nano_dtoi = {d: i for i, d in enumerate(nano_donors)}
    nano_stod = np.array([nano_dtoi[s["donor"]] for s in nano_samps], dtype=np.int32)
    nano_tis_cnt = defaultdict(int)
    for s in nano_samps:
        nano_tis_cnt[s["tissue"]] += 1

    moore_donors = sorted({s["donor"] for s in moore_samps})
    moore_dtoi = {d: i for i, d in enumerate(moore_donors)}
    moore_stod = np.array([moore_dtoi[s["donor"]] for s in moore_samps], dtype=np.int32)
    moore_tis = np.array([s["tissue"] for s in moore_samps], dtype=object)
    moore_is_skin = moore_tis == "Skin"
    moore_is_testis = moore_tis == "Testicle"
    moore_is_int_som = (~moore_is_skin) & (~moore_is_testis)
    moore_is_int_all = ~moore_is_skin

    acc_2a = EndogenousFamilyAccumulator("P3C-2A_Abascal2021_NanoSeq", b_odd, rng_seed=20260405, track_clusters=True)
    acc_2b = EndogenousFamilyAccumulator("P3C-2B_Moore2021_PanBody_exclSB", b_odd, rng_seed=20260405)
    acc_2b_int_som = EndogenousFamilyAccumulator("P3C-2B_Internal_NonUV_Somatic", b_odd, rng_seed=20260405)
    acc_2b_int_all = EndogenousFamilyAccumulator("P3C-2B_Internal_NonUV_All", b_odd, rng_seed=20260405)
    acc_2b_testis = EndogenousFamilyAccumulator("P3C-2B_Testicle_Only", b_odd, rng_seed=20260405)
    acc_2b_skin = EndogenousFamilyAccumulator("P3C-2B_Skin_Only", b_odd, rng_seed=20260405)

    qc_2a = defaultdict(int)
    qc_2b = defaultdict(int)
    nano_tcw = {"donor": [], "chr": [], "pos": [], "ric": [], "mc": [], "tri": [], "w20": []}

    for ch, arr in iter_hg19_chroms(VALID_CHROMS_X):
        is_auto = ch in VALID_AUTOSOMES
        v51, gc51 = compute_valid_half_and_gc51(arr, need_gc51=is_auto)
        v21 = v51 if not is_auto else None
        L = len(arr)

        # --- P3C-2A NanoSeq ---
        if ch in nano_recs:
            a = np.array(nano_recs[ch], dtype=np.int32)
            pos, sid, ri, ai = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
            in_b = (pos >= (HALF_WIN + GC_HALF if is_auto else 10)) & (pos < L - (HALF_WIN + GC_HALF if is_auto else 10))
            pos, sid, ri, ai = pos[in_b], sid[in_b], ri[in_b], ai[in_b]
            if len(pos) > 0:
                b0 = arr[pos]
                vmask = v51[pos] if is_auto else v21[pos]
                ok_v = (b0 < 4) & vmask
                qc_2a["n_repeat_masked_skip"] += int(np.sum(~ok_v))
                pos, sid, ri, ai, b0 = pos[ok_v], sid[ok_v], ri[ok_v], ai[ok_v], b0[ok_v]
                rok = b0 == ri
                qc_2a["n_ref_ok"] += int(np.sum(rok))
                qc_2a["n_ref_mismatch"] += int(np.sum(~rok))
                pos, sid, ri, ai = pos[rok], sid[rok], ri[rok], ai[rok]
                if len(pos) > 0:
                    bl, br = arr[pos - 1], arr[pos + 1]
                    cls6 = luts["cls6"][ri, ai, bl, br]
                    tri16 = luts["tri16"][ri, ai, bl, br]
                    ric = luts["ric"][ri, ai, bl, br]
                    tcw = luts["tcw"][ri, ai, bl, br]
                    cpg = luts["cpg"][ri, ai, bl, br]
                    didx = nano_stod[sid]

                    # Exploratory NanoSeq TCW across chr1..22, chrX
                    m_tcw = tcw & (cls6 >= 0) & (cls6 < 3)
                    if np.any(m_tcw):
                        sub_i = np.flatnonzero(m_tcw)
                        kl = _donor_dedup_arrays(pos[sub_i], didx[sub_i], ai[sub_i], score=None, min_dist=10)
                        sel = sub_i[kl]
                        if len(sel) > 0:
                            w20 = arr[pos[sel][:, None] + OFFS_REL[None, :]]
                            neg = ~ric[sel]
                            if np.any(neg):
                                w20[neg] = COMP_LUT[w20[neg, ::-1]]
                            nano_tcw["donor"].extend(nano_donors[d] for d in didx[sel])
                            nano_tcw["chr"].extend([ch] * len(sel))
                            nano_tcw["pos"].append(pos[sel].astype(np.int64))
                            nano_tcw["ric"].append(ric[sel])
                            nano_tcw["mc"].append(cls6[sel])
                            nano_tcw["tri"].append(tri16[sel].astype(np.int32))
                            nano_tcw["w20"].append(w20)

                    # Primary autosomal non-CpG Family 2
                    if is_auto:
                        qc_2a["n_cpg_excluded"] += int(np.sum(cpg))
                        m_nc = (~cpg) & (cls6 >= 0)
                        if np.any(m_nc):
                            sub_i = np.flatnonzero(m_nc)
                            kl = _donor_dedup_arrays(pos[sub_i], didx[sub_i], ai[sub_i], score=None, min_dist=10)
                            sel = sub_i[kl]
                            rc_b = (arr[pos[sel]] == 0) | (arr[pos[sel]] == 2)
                            cl_a = np.array([nano_donors[d] for d in didx[sel]], dtype=object)
                            acc_2a.add_chromosome(ch, arr, v51, gc51, pos[sel].astype(np.int64), cls6[sel], rc_b, cluster_ids=cl_a)

        # --- P3C-2B Moore Pan-Body (autosomes, excl. Small intestine) ---
        if is_auto and ch in moore_recs:
            a = np.array(moore_recs[ch], dtype=np.int32)
            pos, sid, ri, ai = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
            in_b = (pos >= HALF_WIN + GC_HALF) & (pos < L - HALF_WIN - GC_HALF)
            pos, sid, ri, ai = pos[in_b], sid[in_b], ri[in_b], ai[in_b]
            if len(pos) > 0:
                b0 = arr[pos]
                ok_v = (b0 < 4) & v51[pos]
                qc_2b["n_repeat_masked_skip"] += int(np.sum(~ok_v))
                pos, sid, ri, ai, b0 = pos[ok_v], sid[ok_v], ri[ok_v], ai[ok_v], b0[ok_v]
                rok = b0 == ri
                qc_2b["n_ref_ok"] += int(np.sum(rok))
                qc_2b["n_ref_mismatch"] += int(np.sum(~rok))
                pos, sid, ri, ai = pos[rok], sid[rok], ri[rok], ai[rok]
                if len(pos) > 0:
                    bl, br = arr[pos - 1], arr[pos + 1]
                    cls6 = luts["cls6"][ri, ai, bl, br]
                    cpg = luts["cpg"][ri, ai, bl, br]
                    qc_2b["n_cpg_excluded"] += int(np.sum(cpg))
                    didx = moore_stod[sid]
                    m_nc = (~cpg) & (cls6 >= 0)
                    if np.any(m_nc):
                        base_sub = np.flatnonzero(m_nc)
                        for tmask, target_acc in (
                            (np.ones(len(moore_samps), dtype=bool), acc_2b),
                            (moore_is_int_som, acc_2b_int_som),
                            (moore_is_int_all, acc_2b_int_all),
                            (moore_is_testis, acc_2b_testis),
                            (moore_is_skin, acc_2b_skin),
                        ):
                            sub_i = base_sub[tmask[sid[base_sub]]]
                            if len(sub_i) == 0:
                                continue
                            kl = _donor_dedup_arrays(pos[sub_i], didx[sub_i], ai[sub_i], score=None, min_dist=10)
                            sel = sub_i[kl]
                            rc_b = (arr[pos[sel]] == 0) | (arr[pos[sel]] == 2)
                            target_acc.add_chromosome(ch, arr, v51, gc51, pos[sel].astype(np.int64), cls6[sel], rc_b)

    for lbl, qd in (("P3C-2A", qc_2a), ("P3C-2B", qc_2b)):
        tot_r = qd["n_ref_ok"] + qd["n_ref_mismatch"]
        if tot_r == 0 or (qd["n_ref_mismatch"] / tot_r) > 0.001:
            raise RuntimeError(f"HG19 REF MISMATCH GATE FAILED for {lbl}: {dict(qd)}")

    res_2a = acc_2a.finalize(run_holm=True)
    res_2b = acc_2b.finalize(run_holm=True)

    # Exploratory NanoSeq TCW b_23 check
    if nano_tcw["donor"]:
        tcw_expl = _summarize_family1_block(
            "P3C-2A_NanoSeq_TCW_exploratory",
            np.vstack(nano_tcw["w20"]), np.concatenate(nano_tcw["tri"]),
            np.array(nano_tcw["donor"], dtype=object), np.concatenate(nano_tcw["mc"]),
            nano_tcw["chr"], np.concatenate(nano_tcw["pos"]), np.concatenate(nano_tcw["ric"]),
            b_23, run_holm=False, with_rfd=False,
        )
    else:
        tcw_expl = {"counts": {"n_total": 0}}

    print(f"[P3C-2] Complete ({time.time() - t0:.1f}s) | P3C-2A pass={res_2a['family_pass_at_005']} | P3C-2B pass={res_2b['family_pass_at_005']}", flush=True)
    return {
        "runtime_sec": round(time.time() - t0, 2),
        "P3C-2A_Abascal2021_NanoSeq": {
            "qc": {**dict(qc_2a), "n_samples": len(nano_samps), "n_donors": len(nano_donors), "samples_by_tissue": dict(nano_tis_cnt)},
            "confirmatory": res_2a,
            "exploratory_tcw_apobec": tcw_expl,
        },
        "P3C-2B_Moore2021_PanBody_exclSB": {
            "qc": {**dict(qc_2b), "n_samples_excl_sb": len(moore_samps), "n_donors": len(moore_donors)},
            "confirmatory": res_2b,
            "secondary_tissue_subsets": {
                "Internal_NonUV_Somatic": acc_2b_int_som.finalize(run_holm=False),
                "Internal_NonUV_All": acc_2b_int_all.finalize(run_holm=False),
                "Testicle_Only": acc_2b_testis.finalize(run_holm=False),
                "Skin_Only": acc_2b_skin.finalize(run_holm=False),
            },
        },
    }


# ---------------------------------------------------------------------------
# Synthetic Dry-Run (--dry-run-synth, zero real mutation I/O)
# ---------------------------------------------------------------------------
def run_dry_run_synth(b_23: np.ndarray, b_odd: np.ndarray) -> int:
    """Verify Family 1, Family 2, LUT strand orientation, RFD sign, and dedup on synthetic data."""
    rng = np.random.default_rng(20261206)

    # 1. Explicit strand-orientation & LUT verification (+ strand C vs - strand G)
    # Build canonical 96-channel map matching COSMIC_v3
    canonical_96 = {}
    idx = 0
    for mut in ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"):
        for b5 in BASE_CHARS:
            for b3 in BASE_CHARS:
                canonical_96[f"{b5}[{mut}]{b3}"] = idx
                idx += 1
    luts = build_base_luts(canonical_96)

    for rb, ab, exp_ric, exp_cls in (("C", "T", True, 0), ("C", "G", True, 1), ("C", "A", True, 2), ("G", "A", False, 0), ("G", "C", False, 1), ("G", "T", False, 2), ("T", "C", False, 3), ("A", "G", False, 3)):
        ri, ai = BASE_MAP[rb], BASE_MAP[ab]
        assert bool(luts["ric"][ri, ai, 3, 0]) is exp_ric, f"ric mismatch for {rb}>{ab}"
        assert int(luts["cls6"][ri, ai, 3, 0]) == exp_cls, f"cls6 mismatch for {rb}>{ab}"

    # Verify minus-strand reverse complement at +2 and RFD sign inversion
    test_seq = np.zeros(30, dtype=np.uint8)
    test_seq[13] = 3  # -2 on +strand = T -> +2 on -strand = A (0)
    test_seq[14] = 0  # -1 on +strand = A -> +1 on -strand = T (3)
    test_seq[15] = 2  # ref = G (minus-strand C)
    test_seq[16] = 0  # +1 on +strand = A -> -1 on -strand = T (3) -> TCA!
    assert bool(luts["tcw"][2, 1, 0, 0]) is True, "G>C in 5'-AGA-3' (RC=5'-TCT-3') must be TCW"
    w_g = COMP_LUT[test_seq[15 + OFFS_REL][::-1]]
    assert w_g[OFF_IDX_20[2]] == 0 and w_g[OFF_IDX_20[1]] == 3 and w_g[OFF_IDX_20[-1]] == 3
    rfd_test = np.array([0.6, 0.6], dtype=np.float64)
    ric_test = np.array([True, False], dtype=bool)
    assert np.allclose(LAG_SIGN_APRIORI * np.where(ric_test, rfd_test, -rfd_test), [0.6, -0.6])

    # Verify donor dedup keeps highest score and drops dist < 10
    p_d = np.array([100, 100, 150, 155, 300], dtype=np.int32)
    d_d = np.array([0, 0, 0, 0, 0], dtype=np.int32)
    a_d = np.array([2, 2, 2, 2, 2], dtype=np.int32)
    s_d = np.array([0.2, 0.9, 0.8, 0.8, 0.7], dtype=np.float64)
    kept_i = _donor_dedup_arrays(p_d, d_d, a_d, score=s_d, min_dist=10)
    assert kept_i.tolist() == [1, 4], f"Unexpected dedup result: {kept_i.tolist()}"

    # 2. Synthetic Family 1 smoke test (H1a, H1b, H2a, H2b, H3, YTCA/RTCA)
    n_d, n_per = 14, 150
    N1 = n_d * n_per
    arr20 = rng.integers(0, 4, size=(N1, 20), dtype=np.uint8)
    tri1 = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)
    dn1 = np.array([f"ND{i // n_per:02d}" for i in range(N1)], dtype=object)
    mc1 = rng.choice([0, 1, 2], size=N1, p=[0.4, 0.35, 0.25]).astype(np.int8)
    f1 = _summarize_family1_block("SYNTH_F1", arr20, tri1, dn1, mc1, ["chr1"] * N1, rng.integers(1000, 500000, size=N1), rng.random(N1) < 0.5, b_23, run_holm=True, with_rfd=False)
    rfd_fake = rng.uniform(-1.0, 1.0, size=N1)
    h3_syn = _eval_h3_rfd(arr20, tri1, dn1, mc1 == 0, mc1 == 1, rfd_fake >= 0.25, rfd_fake <= -0.25, b_23)

    # 3. Synthetic Family 2 smoke test (H4a, H4b, H5a, H5b, tv_vs_ct, donor CR1)
    L_syn = 120_000
    seq_syn = rng.integers(0, 4, size=L_syn, dtype=np.uint8)
    v51, gc51 = compute_valid_half_and_gc51(seq_syn, need_gc51=True)
    pos_cand = np.arange(HALF_WIN + GC_HALF + 20, L_syn - HALF_WIN - GC_HALF - 20, 180, dtype=np.int64)
    b0 = seq_syn[pos_cand]
    rc2 = (b0 == 0) | (b0 == 2)
    is_c = (b0 == 1) | (b0 == 2)
    cls2 = np.where(is_c, rng.choice([0, 1, 2], size=len(pos_cand)), rng.choice([3, 4, 5], size=len(pos_cand))).astype(np.int8)
    cl2 = np.array([f"D{i % 12:02d}" for i in range(len(pos_cand))], dtype=object)
    acc2 = EndogenousFamilyAccumulator("SYNTH_F2", b_odd, rng_seed=20260405, track_clusters=True)
    acc2.add_chromosome("chr1", seq_syn, v51, gc51, pos_cand, cls2, rc2, cluster_ids=cl2)
    f2 = acc2.finalize(run_holm=True)

    payload = json.dumps({"f1": f1, "h3_syn": h3_syn, "f2": f2}, allow_nan=False)
    print(f"[DRY-RUN SYNTH PASS] {len(payload)} bytes | F1 K_inf={f1['H1a_CG_vs_CA']['K_inf_donors']} | F2 n_fg={f2['H4a_m5m4_biophys']['n_fg_matched']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run-synth", action="store_true", help="Run synthetic smoke test (zero real data).")
    ap.add_argument("--confirm-prereg", action="store_true", help="Execute one-shot pre-registered P3-C run.")
    args = ap.parse_args()

    if not args.dry_run_synth and not args.confirm_prereg:
        ap.error("Specify --dry-run-synth or --confirm-prereg.")

    wp_paths.verify_sha256(TEMPLATE_JSON, LOCKED_SHA256[TEMPLATE_JSON])
    b_23, b_odd = load_frozen_templates()

    if args.dry_run_synth:
        return run_dry_run_synth(b_23, b_odd)

    if OUT_JSON.exists():
        raise RuntimeError(f"ONE-SHOT GUARD: {OUT_JSON} already exists; refusing to overwrite confirmatory output.")

    for p, exp_sha in LOCKED_SHA256.items():
        wp_paths.guard_forbidden_tokens(p, FORBIDDEN_TOKENS)
        wp_paths.verify_sha256(p, exp_sha)

    t_start = time.time()
    bio_sigs, ch_to_idx, W_bio = load_cosmic_v3_bio(COSMIC_V3_TXT)
    luts = build_base_luts(ch_to_idx)
    somameta = parse_somamutdb_meta(SOMAMUTDB_META)

    p3c_1 = run_family_p3c_1(b_23, b_odd, bio_sigs, W_bio, luts, somameta)
    p3c_2 = run_family_p3c_2(b_23, b_odd, luts, somameta)

    out = {
        "track": "P3-C",
        "runtime_sec": round(time.time() - t_start, 2),
        "locked_input_sha256": {p.name: s for p, s in LOCKED_SHA256.items()},
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "family_p3c_1_normal_apobec": p3c_1,
        "family_p3c_2_duplex_and_panbody": p3c_2,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")

    print("\n=== TRACK P3-C CONFIRMATORY SUMMARY ===")
    print("P3C-1A (Wang 2023 Small Intestine TCW):", json.dumps(p3c_1["P3C-1A_Wang2023_Normal_SmallIntestine"]["confirmatory"]["family_pass_at_005"]))
    print("P3C-1B (Lawson 2020 Bladder WGS TCW):  ", json.dumps(p3c_1["P3C-1B_Lawson2020_Normal_Bladder_WGS"]["confirmatory"]["family_pass_at_005"]))
    print("P3C-2A (Abascal 2021 NanoSeq):         ", json.dumps(p3c_2["P3C-2A_Abascal2021_NanoSeq"]["confirmatory"]["family_pass_at_005"]))
    print("P3C-2B (Moore 2021 Pan-Body excl SB):  ", json.dumps(p3c_2["P3C-2B_Moore2021_PanBody_exclSB"]["confirmatory"]["family_pass_at_005"]))
    print(f"[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
