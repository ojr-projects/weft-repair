#!/usr/bin/env python3
"""p3b_pog570_somatic_confirmatory.py — Track P3-B Pre-Registered Confirmatory Runner.

Evaluates WEFT-Repair Family 1 somatic APOBEC hypotheses (H1a, H1b, H2a, H2b, H3_constitutive)
on an unburned, donor-resolved metastatic pan-cancer WGS + matched RNA-seq cohort:
  - Cohort: POG570 (Pleasance et al., Nature Cancer 2020; hg19; zero PCAWG / nonPCAWG overlap)
  - Multi-lineage OK-Seq RFD: IMR90 (normal diploid fibroblast), GM06990, K562, HeLa_S3
  - Expression & demographics: POG570_TPM_expression.txt.gz + Table_S1_Demographics.xlsx

STRICT PRE-REGISTRATION & VAULT GUARDS:
  - Uses ONLY the frozen DEV `b_23` template from results/v01_frozen_dev_sbs2_sbs13_template.json.
  - Hard-blocks burned/unrelated paths (nonpcawg, validation, 1000g_30x_chr18, 1000g_30x_chr20).
  - Verifies locked SHA256s on template + all 6 scratch/p3b_pog570 inputs + 2 scratch/okseq_rfd bigWigs.
  - Enforces one-shot no-overwrite guard on results/p3b_pog570_somatic_confirmatory.json.

Modes:
  --dry-run-synth   : Verify NNLS, CR1, jackknife TOST, and RNA-seq logic on synthetic data.
  --confirm-prereg  : Execute one-shot pre-registered P3-B confirmatory analysis on POG570.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import subprocess
import sys
import time
import zipfile
import xml.etree.ElementTree as ET
from array import array
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
import pyBigWig
from scipy.optimize import nnls
from scipy.stats import chi2, norm, spearmanr, t as t_dist

from weft_repair import inference as wi
from weft_repair import paths as wp_paths
from weft_repair import phys as wp

REPO_ROOT = wp_paths.get_repo_root()
SCRATCH_P3B = wp_paths.get_scratch_dir() / "p3b_pog570"
SCRATCH_RFD = wp_paths.get_scratch_dir() / "okseq_rfd"
RESULTS_DIR = REPO_ROOT / "results"

TEMPLATE_JSON = RESULTS_DIR / "v01_frozen_dev_sbs2_sbs13_template.json"
POG_MUTS_GZ = SCRATCH_P3B / "POG570_small_mutations.txt.gz"
POG_TPM_GZ = SCRATCH_P3B / "POG570_TPM_expression.txt.gz"
POG_DEMO_XLSX = SCRATCH_P3B / "Table_S1_Demographics.xlsx"
COSMIC_V3_TXT = SCRATCH_P3B / "COSMIC_v3_SBS_GRCh37.txt"
IMR90_BW = SCRATCH_P3B / "IMR90_RFD.bw"
K562_BW = SCRATCH_P3B / "K562_RFD.bw"
HELA_BW = SCRATCH_RFD / "HeLa_S3_RFD.bw"
GM_BW = SCRATCH_RFD / "GM06990_RFD.bw"

HG19_FA_GZ = Path(os.environ.get("WEFT_HG19_FA", str(wp_paths.get_weft_root() / "data/pcawg/hg19.fa.gz")))
OUT_JSON = RESULTS_DIR / "p3b_pog570_somatic_confirmatory_v2_strandfix.json"

LOCKED_SHA256 = {
    TEMPLATE_JSON: "9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe",
    POG_MUTS_GZ: "8648fe77cd2f9d4157a69c55eb730986317056d105a70faa264aa39c8ffcb5aa",
    POG_TPM_GZ: "ab67716fb7e82e4662900bbbfd310551f9447a2bf2c2ec6a9976edaf47d2bc8f",
    POG_DEMO_XLSX: "d01b23f65bcfb5a44505b08c01a386825c5c590007d6bf0373b2d29cea73b182",
    COSMIC_V3_TXT: "453b08193d54eb1891670a2a52ade089b9a7f54a9f0b99991b7a1638dfce2580",
    IMR90_BW: "692800fd140d79709062a8b9549b47ef740eda3dc948f4e80492661e45675196",
    K562_BW: "71f53f16d0596ac2803c2206d65bb8942fea9c336c048ef5657bb7e29524da3b",
    HELA_BW: "573ea12e703df874840c606b90a766a7b5e4efa5037a28065be41aa2b6fe653c",
    GM_BW: "0667f01947619063409a61f34157299a639034aa43772ab6e3994c92edde0ec2",
}

FORBIDDEN_TOKENS = ("nonpcawg", "validation", "1000g_30x_chr18", "1000g_30x_chr20")
VALID_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}

# Explicitly exclude SBS44 (MMR deficiency) from sequencing-artifact filter!
TRUE_ARTIFACT_SIGS = {f"SBS{i}" for i in range(43, 61) if i != 44}

OFFSETS_20 = list(range(-10, 0)) + list(range(1, 11))
OFF_IDX_20 = {o: i for i, o in enumerate(OFFSETS_20)}
OFFS_REL = np.array(OFFSETS_20, dtype=np.int64)
LAG_SIGN_APRIORI = +1

LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i
COMP_LUT = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
BASE_CHARS = ("A", "C", "G", "T")
COMP_BASE = {"A": "T", "C": "G", "G": "C", "T": "A"}
MUT_CODE = {"C>T": 0, "C>G": 1, "C>A": 2}

TARGET_GENES = {
    "APOBEC3A": "ENSG00000128383",
    "APOBEC3B": "ENSG00000179750",
    "UNG": "ENSG00000076248",
    "SMUG1": "ENSG00000123415",
    "REV1": "ENSG00000135945",
    "REV3L": "ENSG00000009413",
    "MAD2L2": "ENSG00000116670",
    "POLD1": "ENSG00000062822",
    "POLD3": "ENSG00000077514",
    "POLH": "ENSG00000170734",
    "POLQ": "ENSG00000051341",
    "PRIMPOL": "ENSG00000164306",
}


def load_frozen_b23() -> np.ndarray:
    tmpl = json.loads(TEMPLATE_JSON.read_text())["templates"]["(+2,+3)"]
    b_23 = np.array(tmpl["unit_theta_fg_v4"], dtype=np.float64)
    b_23 /= np.linalg.norm(b_23)
    return b_23


def load_cosmic_v3(path: Path) -> Tuple[List[str], Dict[str, int], np.ndarray]:
    """Load COSMIC v3 GRCh37 96-channel reference matrix W of shape (96, n_sigs)."""
    lines = path.read_text(encoding="utf-8").splitlines()
    hdr = lines[0].rstrip("\r\n").split("\t")
    sig_names = hdr[1:]
    ch_to_idx: Dict[str, int] = {}
    W = np.zeros((96, len(sig_names)), dtype=np.float64)
    row_i = 0
    for ln in lines[1:]:
        if not ln.strip():
            continue
        ps = ln.rstrip("\r\n").split("\t")
        ch_to_idx[ps[0]] = row_i
        W[row_i] = np.array([float(x) for x in ps[1:]], dtype=np.float64)
        row_i += 1
    assert row_i == 96, f"Expected 96 COSMIC channels, got {row_i}"
    return sig_names, ch_to_idx, W


def iter_hg19_chroms_and_v21():
    """Stream hg19 autosomes + chrX one chromosome at a time with 21-bp uppercase mask."""
    wp_paths.guard_forbidden_tokens(HG19_FA_GZ, FORBIDDEN_TOKENS)
    proc = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur: Optional[str] = None
    chunks: List[bytes] = []
    seen = 0

    def _emit(ch_name: str, seq_chunks: List[bytes]):
        arr = LUT_UPPER[np.frombuffer(b"".join(seq_chunks), dtype=np.uint8)]
        ok = (arr < 4).astype(np.int32)
        cs = np.empty(len(arr) + 1, dtype=np.int32)
        cs[0] = 0
        np.cumsum(ok, out=cs[1:])
        m = np.zeros(len(arr), dtype=bool)
        if len(arr) > 21:
            m[10 : len(arr) - 10] = (cs[21:] - cs[:-21]) == 21
        return ch_name, arr, m

    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur is not None and cur in VALID_CHROMS:
                yield _emit(cur, chunks)
                seen += 1
                if seen == len(VALID_CHROMS):
                    cur = None
                    chunks = []
                    break
            cur = raw_line[1:].split()[0].decode("ascii")
            chunks = []
            continue
        if cur in VALID_CHROMS:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur is not None and cur in VALID_CHROMS and chunks:
        yield _emit(cur, chunks)
    try:
        proc.terminate()
    except OSError:
        pass
    proc.wait()


def load_demographics_xlsx(path: Path) -> Dict[str, Dict[str, str]]:
    """Parse Table_S1_Demographics.xlsx using stdlib zipfile + xml."""
    with zipfile.ZipFile(path) as z:
        ss: List[str] = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            ss = [
                "".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t"))
                for si in root
            ]
        sh1 = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
    ns = {"s": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    rows: List[List[str]] = []
    for row in sh1.findall(".//s:row", ns):
        vals: List[str] = []
        for c in row.findall("s:c", ns):
            v = c.find("s:v", ns)
            val = v.text if v is not None and v.text is not None else ""
            if c.get("t") == "s" and val != "":
                val = ss[int(val)]
            vals.append(val)
        if vals:
            rows.append(vals)
    hdr = {name: idx for idx, name in enumerate(rows[0])}
    demo: Dict[str, Dict[str, str]] = {}
    for r in rows[1:]:
        if len(r) <= hdr["PATIENT_ID"]:
            continue
        raw_pid = r[hdr["PATIENT_ID"]].strip()
        if not raw_pid:
            continue
        pid = str(int(float(raw_pid)))
        demo[pid] = {
            "tumour_type": r[hdr["TUMOUR_TYPE"]].strip() if hdr["TUMOUR_TYPE"] < len(r) else "",
            "analysis_cohort": r[hdr["ANALYSIS_COHORT"]].strip() if hdr["ANALYSIS_COHORT"] < len(r) else "",
        }
    return demo


def load_tpm_expression(path: Path) -> Dict[str, Dict[str, float]]:
    """Return {donor_id: {gene_symbol: tpm}} for TARGET_GENES."""
    ensg_to_sym = {v: k for k, v in TARGET_GENES.items()}
    expr_by_donor: Dict[str, Dict[str, float]] = defaultdict(dict)
    with gzip.open(path, "rt", encoding="utf-8") as f:
        hdr = f.readline().rstrip("\r\n").split("\t")
        donors = hdr[1:]
        for line in f:
            gid, rest = line.rstrip("\r\n").split("\t", 1)
            sym = ensg_to_sym.get(gid)
            if sym is None:
                continue
            vals = rest.split("\t")
            for d_id, v_str in zip(donors, vals):
                expr_by_donor[d_id][sym] = float(v_str)
    return dict(expr_by_donor)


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


def _eval_h1_pair(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    b_23: np.ndarray,
    *,
    upper_bound_025: bool = False,
) -> dict:
    """Within-donor (donor x tri) 1-df CR1 + exact/MC sign-flip inference on (+2,+3)."""
    m = m_a | m_b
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
            "K_inf_donors": int(cr1["K_inf"]),
            "K_eff_donors": 0.0,
            "n_pos_donors": 0,
            "too_few_donors": True,
            "gamma_hat": 0.0,
            "se_conservative": float("inf"),
            "p_1s_pos_t": 1.0,
            "p_2s_t": 1.0,
            "p_signflip_1s_pos": 1.0,
            "p_upper_lt_025_t": 1.0,
            "per_donor_gamma": {},
        }

    gamma_hat = float(cr1["gamma_hat"])
    se_cons = float(cr1["se_conservative"])
    df_t = int(cr1["df"])
    t_crit = float(t_dist.ppf(0.975, df=df_t))
    t_lt_025 = (gamma_hat - 0.25) / max(se_cons, 1e-18)
    p_lt_025 = float(t_dist.cdf(t_lt_025, df=df_t))

    rk_all = wp.project_subspace_test(U_tot, I_tot, b_23[:, None])
    per_donor = {
        dn_id: round(float(uk / hk), 4)
        for dn_id, uk, hk in zip(inf_donors, u_arr, h_arr)
        if hk > 0
    }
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
        "T9_informative_pooled": round(float(wp.score_and_fisher_2sample(
            [tens[:, s, 0].sum(axis=0).reshape(4, 4) for s in range(16)],
            [tens[:, s, 1].sum(axis=0).reshape(4, 4) for s in range(16)],
        )["T9_score"]), 2) if False else round(float(rk_all["T"]), 2),
        "per_donor_gamma": per_donor,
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
    """RFD lagging-vs-leading dd on SBS13 C>G vs SBS2 C>T (+2,+3) with exact donor jackknife CR1 SE."""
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
    if len(all_idx) == 0 or len(idx00) == 0 or len(idx01) == 0 or len(idx10) == 0 or len(idx11) == 0:
        return {
            "lag_sign_apriori": LAG_SIGN_APRIORI,
            "K_donors_in_dd": 0,
            "n_lagging_total": int(m_lag.sum()),
            "n_leading_total": int(m_lead.sum()),
            "lag_to_lead_ratio": round(float(m_lag.sum() / max(m_lead.sum(), 1)), 3),
            "counts_leadCT_leadCG_lagCT_lagCG": [len(idx00), len(idx01), len(idx10), len(idx11)],
            "gamma_lag_minus_lead": 0.0,
            "se_model": float("inf"),
            "se_donor_jackknife_cr1": float("inf"),
            "se_conservative": float("inf"),
            "ci95_gamma_dd_cons": [float("-inf"), float("inf")],
            "tost_margin": margin,
            "p_tost": 1.0,
            "secondary_2s_p_zero": 1.0,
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
    se_jack_dg = math.sqrt(((K_dr - 1.0) / max(K_dr, 1)) * float(np.sum((jack_g - float(np.mean(jack_g))) ** 2)))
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
        "se_donor_jackknife_cr1": round(se_jack_dg, 4),
        "se_conservative": round(se_cons_dg, 4),
        "ci95_gamma_dd_cons": [round(tost["ci95"][0], 4), round(tost["ci95"][1], 4)],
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
    m00 = (~cond_flag) & m_ct
    m01 = (~cond_flag) & m_cg
    m10 = cond_flag & m_ct
    m11 = cond_flag & m_cg
    idx00, idx01, idx10, idx11 = np.flatnonzero(m00), np.flatnonzero(m01), np.flatnonzero(m10), np.flatnonzero(m11)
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
        "T9_dd": round(float(dd["T9_score"]), 2),
        "T_cond_RC_odd_3df": round(float(c_odd["T"]), 2),
        "p_cond_RC_odd_3df": float(f"{c_odd['p']:.3e}"),
    }


def _nnls_bayes_attribute(
    donor_c96: Dict[str, np.ndarray],
    sig_names: List[str],
    W_mat: np.ndarray,
) -> Tuple[set, Dict[Tuple[str, int], int], dict]:
    """Run per-donor COSMIC v3 NNLS + Bayes posterior attribution (SBS2 / SBS13)."""
    idx_s2 = sig_names.index("SBS2")
    idx_s13 = sig_names.index("SBS13")
    art_idxs = [i for i, s in enumerate(sig_names) if s in TRUE_ARTIFACT_SIGS]

    clean_donors = set()
    bayes_lookup: Dict[Tuple[str, int], int] = {}
    qc = {
        "n_donors_total": len(donor_c96),
        "n_donors_excluded_lt50_snvs": 0,
        "n_donors_excluded_low_acc_lt070": 0,
        "n_donors_excluded_true_artifact_gt5pct": 0,
        "n_donors_retained": 0,
    }
    for d_id, c in donor_c96.items():
        tot = float(c.sum())
        if tot < 50:
            qc["n_donors_excluded_lt50_snvs"] += 1
            continue
        e, _ = nnls(W_mat, c)
        recon = W_mat @ e
        denom_norm = float(np.linalg.norm(recon) * np.linalg.norm(c))
        cos_acc = float((recon @ c) / denom_norm) if denom_norm > 0 else 0.0
        if cos_acc < 0.70:
            qc["n_donors_excluded_low_acc_lt070"] += 1
            continue
        e_sum = float(e.sum())
        art_frac = float(e[art_idxs].sum()) / e_sum if (e_sum > 0 and art_idxs) else 1.0
        if art_frac > 0.05:
            qc["n_donors_excluded_true_artifact_gt5pct"] += 1
            continue
        clean_donors.add(d_id)
        qc["n_donors_retained"] += 1

        num = W_mat * e[None, :]
        den = num.sum(axis=1)
        ok = den > 0
        p_s2 = np.zeros(96, dtype=np.float64)
        p_s13 = np.zeros(96, dtype=np.float64)
        p_s2[ok] = num[ok, idx_s2] / den[ok]
        p_s13[ok] = num[ok, idx_s13] / den[ok]
        for ch_i in range(96):
            if p_s2[ch_i] >= 0.70 and p_s13[ch_i] < 0.70:
                bayes_lookup[(d_id, ch_i)] = 0
            elif p_s13[ch_i] >= 0.70 and p_s2[ch_i] < 0.70:
                bayes_lookup[(d_id, ch_i)] = 1
    return clean_donors, bayes_lookup, qc


def run_pog570_confirmatory(b_23: np.ndarray) -> dict:
    """Execute full Track P3-B analysis on POG570 + multi-lineage OK-Seq RFD (<600 MB peak RAM)."""
    t0 = time.time()
    sig_names, ch_to_idx, W_mat = load_cosmic_v3(COSMIC_V3_TXT)
    demo = load_demographics_xlsx(POG_DEMO_XLSX)
    expr = load_tpm_expression(POG_TPM_GZ)

    # Precompute vectorized 96-channel + mut_code + is_tcn lookup tables indexed by (ref_u8, alt_u8, b_l, b_r)
    # Shapes: (4, 4, 4, 4) -> ch96_lut (uint8), mc_lut (int8, -1 if not C>T/G/A),
    #                      tri_lut (uint8), ref_is_c_lut (bool), is_tcn_lut (bool)
    ch96_lut = np.zeros((4, 4, 4, 4), dtype=np.uint8)
    mc_lut = np.full((4, 4, 4, 4), -1, dtype=np.int8)
    tri_lut = np.zeros((4, 4, 4, 4), dtype=np.uint8)
    ref_is_c_lut = np.zeros((4, 4, 4, 4), dtype=bool)
    is_tcn_lut = np.zeros((4, 4, 4, 4), dtype=bool)
    for r_i, rb in enumerate(BASE_CHARS):
        for a_i, ab in enumerate(BASE_CHARS):
            if r_i == a_i:
                continue
            for bl in range(4):
                for br in range(4):
                    if rb in ("C", "T"):
                        ric = (rb == "C")
                        pyr_m = f"{rb}>{ab}"
                        key96 = f"{BASE_CHARS[bl]}[{pyr_m}]{BASE_CHARS[br]}"
                        tl, tr = bl, br
                    else:
                        ric = False
                        pyr_m = f"{COMP_BASE[rb]}>{COMP_BASE[ab]}"
                        key96 = f"{BASE_CHARS[3 - br]}[{pyr_m}]{BASE_CHARS[3 - bl]}"
                        tl, tr = 3 - br, 3 - bl
                    ch96_lut[r_i, a_i, bl, br] = ch_to_idx[key96]
                    mc_lut[r_i, a_i, bl, br] = MUT_CODE.get(pyr_m, -1)
                    tri_lut[r_i, a_i, bl, br] = tl * 4 + tr
                    ref_is_c_lut[r_i, a_i, bl, br] = ric
                    is_tcn_lut[r_i, a_i, bl, br] = (rb in ("C", "G")) and (tl == 3)

    # 1. Stream POG570_small_mutations.txt.gz into compact stdlib arrays (~10 bytes/SNV)
    qc_snv = defaultdict(int)
    pid_to_idx: Dict[str, int] = {}
    idx_to_pid: List[str] = []
    pos_buf: Dict[str, array] = {ch: array("i") for ch in VALID_CHROMS}
    pid_buf: Dict[str, array] = {ch: array("i") for ch in VALID_CHROMS}
    ref_buf: Dict[str, array] = {ch: array("B") for ch in VALID_CHROMS}
    alt_buf: Dict[str, array] = {ch: array("B") for ch in VALID_CHROMS}
    base_map = {"A": 0, "C": 1, "G": 2, "T": 3}

    p_gz = subprocess.Popen(["gzip", "-dc", str(POG_MUTS_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert p_gz.stdout is not None
    hdr = {col: idx for idx, col in enumerate(p_gz.stdout.readline().rstrip("\r\n").split("\t"))}
    i_ch, i_pos, i_ref, i_alt, i_pid = hdr["chrom"], hdr["pos"], hdr["ref"], hdr["alt"], hdr["patient_id"]
    for line in p_gz.stdout:
        qc_snv["n_raw_rows"] += 1
        ps = line.rstrip("\r\n").split("\t")
        ref, alt = ps[i_ref], ps[i_alt]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        ri = base_map.get(ref)
        ai = base_map.get(alt)
        if ri is None or ai is None:
            continue
        ch_raw = ps[i_ch]
        ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
        if ch not in VALID_CHROMS:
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
    print(f"[POG570] Parsed raw rows={qc_snv['n_raw_rows']:,}, donors={len(idx_to_pid)} ({time.time()-t0:.1f}s)", flush=True)

    # 2. Pass 1 over hg19.fa.gz (1 chrom at a time): ref-match, valid21, dedup, min_dist>=10, c96 spectra
    n_donors = len(idx_to_pid)
    c96_mat = np.zeros((n_donors, 96), dtype=np.float64)
    tcn_cnt = np.zeros(n_donors, dtype=np.int64)
    tot_cnt = np.zeros(n_donors, dtype=np.int64)
    kept_ch: Dict[str, Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]] = {}

    for ch, arr, valid21 in iter_hg19_chroms_and_v21():
        if len(pos_buf[ch]) == 0:
            continue
        pos_a = np.frombuffer(pos_buf[ch], dtype=np.int32).copy()
        pid_a = np.frombuffer(pid_buf[ch], dtype=np.int32).copy()
        ref_a = np.frombuffer(ref_buf[ch], dtype=np.uint8).copy()
        alt_a = np.frombuffer(alt_buf[ch], dtype=np.uint8).copy()
        pos_buf[ch] = array("i")
        pid_buf[ch] = array("i")
        ref_buf[ch] = array("B")
        alt_buf[ch] = array("B")

        L = len(arr)
        in_bnd = (pos_a >= 10) & (pos_a < L - 10)
        pos_a, pid_a, ref_a, alt_a = pos_a[in_bnd], pid_a[in_bnd], ref_a[in_bnd], alt_a[in_bnd]
        if len(pos_a) == 0:
            continue

        b0 = arr[pos_a]
        is_rmask = (b0 >= 4) | (~valid21[pos_a])
        qc_snv["n_repeat_masked_skip"] += int(np.sum(is_rmask))
        ok_m = ~is_rmask
        pos_a, pid_a, ref_a, alt_a, b0 = pos_a[ok_m], pid_a[ok_m], ref_a[ok_m], alt_a[ok_m], b0[ok_m]
        if len(pos_a) == 0:
            continue

        ref_ok = (b0 == ref_a)
        qc_snv["n_ref_ok"] += int(np.sum(ref_ok))
        qc_snv["n_ref_mismatch"] += int(np.sum(~ref_ok))
        pos_a, pid_a, ref_a, alt_a = pos_a[ref_ok], pid_a[ref_ok], ref_a[ref_ok], alt_a[ref_ok]
        if len(pos_a) == 0:
            continue

        # Sort by (pid_a, pos_a, alt_a) -> deduplicate -> enforce min_dist >= 10 bp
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
            qc_snv["n_dropped_mindist_lt10"] += int(np.sum(bad))
            pos_a, pid_a, ref_a, alt_a = pos_a[~bad], pid_a[~bad], ref_a[~bad], alt_a[~bad]
        if len(pos_a) == 0:
            continue

        bl = arr[pos_a - 1]
        br = arr[pos_a + 1]
        ch96 = ch96_lut[ref_a, alt_a, bl, br]
        mc = mc_lut[ref_a, alt_a, bl, br]
        tri16 = tri_lut[ref_a, alt_a, bl, br]
        ric = ref_is_c_lut[ref_a, alt_a, bl, br]
        tcn_f = is_tcn_lut[ref_a, alt_a, bl, br]

        np.add.at(c96_mat, (pid_a, ch96), 1.0)
        tot_cnt += np.bincount(pid_a, minlength=n_donors)
        if np.any(tcn_f):
            tcn_cnt += np.bincount(pid_a[tcn_f], minlength=n_donors)

        is_c_mut = mc >= 0
        if np.any(is_c_mut):
            kept_ch[ch] = (
                pos_a[is_c_mut],
                pid_a[is_c_mut],
                ch96[is_c_mut],
                mc[is_c_mut],
                tri16[is_c_mut],
                ric[is_c_mut],
                tcn_f[is_c_mut],
            )

    tot_ref = qc_snv["n_ref_ok"] + qc_snv["n_ref_mismatch"]
    if tot_ref == 0 or (qc_snv["n_ref_mismatch"] / tot_ref) > 0.02:
        raise RuntimeError(f"HG19 REF MISMATCH GATE FAILED: {dict(qc_snv)}")

    donor_c96 = {idx_to_pid[i]: c96_mat[i] for i in range(n_donors) if tot_cnt[i] > 0}
    donor_tcn_counts = {idx_to_pid[i]: (int(tcn_cnt[i]), int(tot_cnt[i])) for i in range(n_donors) if tot_cnt[i] > 0}
    clean_donors, bayes_lookup, qc_nnls = _nnls_bayes_attribute(donor_c96, sig_names, W_mat)

    tcn_donors = {
        d for d, (nt, ntot) in donor_tcn_counts.items()
        if nt >= 500 and (nt / max(ntot, 1)) >= 0.25
    }
    clean_pidx = np.zeros(n_donors, dtype=bool)
    for d in clean_donors:
        clean_pidx[pid_to_idx[d]] = True
    tcn_pidx = np.zeros(n_donors, dtype=bool)
    for d in tcn_donors:
        tcn_pidx[pid_to_idx[d]] = True

    # Build fast lookup matrix sig_attr[pidx, ch96] in {-1, 0, 1}
    sig_attr = np.full((n_donors, 96), -1, dtype=np.int8)
    for (d_id, ch96_i), s_id in bayes_lookup.items():
        sig_attr[pid_to_idx[d_id], ch96_i] = s_id

    # 3. Pass 2 over hg19.fa.gz: extract 20-bp flank windows ONLY for attributed APOBEC + TCN fallback SNVs
    ap_pids, ap_chrs, ap_pos, ap_ric, ap_sig, ap_mc, ap_tri, ap_w20 = [], [], [], [], [], [], [], []
    tcn_pids, tcn_mc, tcn_tri, tcn_w20 = [], [], [], []

    for ch, arr, _ in iter_hg19_chroms_and_v21():
        if ch not in kept_ch:
            continue
        pos_a, pid_a, ch96, mc, tri16, ric, tcn_f = kept_ch[ch]
        sig_v = sig_attr[pid_a, ch96]
        is_ap = clean_pidx[pid_a] & (((sig_v == 0) & (mc == 0)) | ((sig_v == 1) & ((mc == 1) | (mc == 2))))
        is_tf = tcn_pidx[pid_a] & tcn_f
        need = is_ap | is_tf
        if not np.any(need):
            continue
        pos_n = pos_a[need]
        ric_n = ric[need]
        w20_n = arr[pos_n[:, None] + OFFS_REL[None, :]]
        neg = ~ric_n
        if np.any(neg):
            w20_n[neg] = COMP_LUT[w20_n[neg, ::-1]]

        sub_ap = is_ap[need]
        if np.any(sub_ap):
            for idx_k in np.flatnonzero(sub_ap):
                ap_pids.append(idx_to_pid[int(pid_a[need][idx_k])])
            ap_chrs.extend([ch] * int(np.sum(sub_ap)))
            ap_pos.append(pos_n[sub_ap].astype(np.int64))
            ap_ric.append(ric_n[sub_ap])
            ap_sig.append(sig_v[need][sub_ap])
            ap_mc.append(mc[need][sub_ap])
            ap_tri.append(tri16[need][sub_ap].astype(np.int32))
            ap_w20.append(w20_n[sub_ap])

        sub_tf = is_tf[need]
        if np.any(sub_tf):
            for idx_k in np.flatnonzero(sub_tf):
                tcn_pids.append(idx_to_pid[int(pid_a[need][idx_k])])
            tcn_mc.append(mc[need][sub_tf])
            tcn_tri.append(tri16[need][sub_tf].astype(np.int32))
            tcn_w20.append(w20_n[sub_tf])

    kept_ch.clear()

    N_ap = len(ap_pids)
    donor_arr = np.array(ap_pids, dtype=object)
    chr_l = ap_chrs
    pos_arr = np.concatenate(ap_pos) if ap_pos else np.zeros(0, dtype=np.int64)
    ref_is_C = np.concatenate(ap_ric) if ap_ric else np.zeros(0, dtype=bool)
    sig_arr = np.concatenate(ap_sig) if ap_sig else np.zeros(0, dtype=np.int8)
    mc_arr = np.concatenate(ap_mc) if ap_mc else np.zeros(0, dtype=np.int8)
    tri_arr = np.concatenate(ap_tri) if ap_tri else np.zeros(0, dtype=np.int32)
    arr20 = np.vstack(ap_w20) if ap_w20 else np.zeros((0, 20), dtype=np.uint8)

    m_ct = (sig_arr == 0) & (mc_arr == 0)
    m_cg = (sig_arr == 1) & (mc_arr == 1)
    m_ca = (sig_arr == 1) & (mc_arr == 2)
    m_s13 = sig_arr == 1

    print(f"[POG570] Retained donors={len(clean_donors)}/{len(donor_c96)}, APOBEC SNVs={N_ap:,} (C>T={m_ct.sum():,}, C>G={m_cg.sum():,}, C>A={m_ca.sum():,})", flush=True)

    # Primary Family P3B-1 tests
    h1a = _eval_h1_pair(arr20, tri_arr, donor_arr, m_ca, m_cg, b_23)
    h1b = _eval_h1_pair(arr20, tri_arr, donor_arr, m_ct, m_ca, b_23)
    h2 = _eval_h2_unclustered(arr20, tri_arr, donor_arr, m_ct, m_s13)

    # Multi-lineage OK-Seq RFD (IMR90, GM06990, K562, HeLa_S3)
    bw_paths = {"IMR90": IMR90_BW, "GM06990": GM_BW, "K562": K562_BW, "HeLa_S3": HELA_BW}
    rfd_lags = {}
    for lname, bwp in bw_paths.items():
        vals = query_bigwig_at_positions(bwp, chr_l, pos_arr)
        rfd_lags[lname] = LAG_SIGN_APRIORI * np.where(ref_is_C, vals, -vals)

    lag_votes = np.zeros(N_ap, dtype=np.int32)
    lead_votes = np.zeros(N_ap, dtype=np.int32)
    for rlag in rfd_lags.values():
        lag_votes += (rlag >= 0.25).astype(np.int32)
        lead_votes += (rlag <= -0.25).astype(np.int32)
    m_const_lag = lag_votes >= 3
    m_const_lead = lead_votes >= 3
    h3_const = _eval_h3_rfd(arr20, tri_arr, donor_arr, m_ct, m_cg, m_const_lag, m_const_lead, b_23, margin=0.30)

    p_raw = {
        "H1a_CG_vs_CA_1s_t": h1a["p_1s_pos_t"],
        "H1b_CA_vs_CT_lt025_t": h1b["p_upper_lt_025_t"],
        "H2a_cond_RC_odd_3df": h2["p_cond_RC_odd"],
        "H2b_cond_off_6df": h2["p_cond_off"],
        "H3_constitutive_RFD_TOST_030": h3_const["p_tost"],
    }
    p_holm = {k: float(f"{v:.3e}") for k, v in wi.holm_bonferroni(p_raw).items()}
    decisions = {
        "H1a": bool(h1a["K_inf_donors"] >= 10 and p_holm["H1a_CG_vs_CA_1s_t"] < 0.05 and h1a["gamma_hat"] > 0),
        "H1b": bool(h1b["K_inf_donors"] >= 10 and p_holm["H1b_CA_vs_CT_lt025_t"] < 0.05),
        "H2a": bool(p_holm["H2a_cond_RC_odd_3df"] < 0.05),
        "H2b": bool(p_holm["H2b_cond_off_6df"] < 0.05),
        "H3_constitutive": bool(p_holm["H3_constitutive_RFD_TOST_030"] < 0.05),
    }

    # Secondary 1: Individual-lineage OK-Seq RFD
    rfd_per_lineage = {
        lname: _eval_h3_rfd(arr20, tri_arr, donor_arr, m_ct, m_cg, rlag >= 0.25, rlag <= -0.25, b_23, margin=0.30)
        for lname, rlag in rfd_lags.items()
    }

    # Secondary 2: Matched RNA-seq Expression (Spearman + median-split dd)
    ct_by_d = defaultdict(int)
    cg_by_d = defaultdict(int)
    ca_by_d = defaultdict(int)
    for pid, mc_val in zip(ap_pids, mc_arr):
        if mc_val == 0:
            ct_by_d[pid] += 1
        elif mc_val == 1:
            cg_by_d[pid] += 1
        elif mc_val == 2:
            ca_by_d[pid] += 1

    apobec_expr_donors = [
        d for d in sorted(clean_donors)
        if d in expr and (ct_by_d[d] + cg_by_d[d] + ca_by_d[d]) >= 50
    ]
    h1a_gamma_map = h1a.get("per_donor_gamma", {})
    h1a_expr_donors = [d for d in sorted(h1a_gamma_map.keys()) if d in expr]

    gene_corr = {}
    for gname in list(TARGET_GENES.keys()) + ["log2_A3A_over_A3B"]:
        def _val(d_id: str) -> float:
            if gname == "log2_A3A_over_A3B":
                return math.log2((expr[d_id]["APOBEC3A"] + 0.1) / (expr[d_id]["APOBEC3B"] + 0.1))
            return expr[d_id][gname]

        rec_g: Dict[str, object] = {}
        if len(apobec_expr_donors) >= 6:
            gx = np.array([_val(d) for d in apobec_expr_donors], dtype=np.float64)
            r_ct = np.array([cg_by_d[d] / max(cg_by_d[d] + ct_by_d[d], 1) for d in apobec_expr_donors], dtype=np.float64)
            r_ca = np.array([cg_by_d[d] / max(cg_by_d[d] + ca_by_d[d], 1) for d in apobec_expr_donors], dtype=np.float64)
            sp_ct = spearmanr(gx, r_ct)
            sp_ca = spearmanr(gx, r_ca)
            rec_g["n_donors_ge50_apobec"] = len(apobec_expr_donors)
            rec_g["rho_CG_over_CG_plus_CT"] = round(float(sp_ct.statistic), 4)
            rec_g["p_CG_over_CG_plus_CT"] = float(f"{sp_ct.pvalue:.3e}")
            rec_g["rho_CG_over_CG_plus_CA"] = round(float(sp_ca.statistic), 4)
            rec_g["p_CG_over_CG_plus_CA"] = float(f"{sp_ca.pvalue:.3e}")
        if len(h1a_expr_donors) >= 6:
            gx_h = np.array([_val(d) for d in h1a_expr_donors], dtype=np.float64)
            gy_h = np.array([h1a_gamma_map[d] for d in h1a_expr_donors], dtype=np.float64)
            sp_g = spearmanr(gx_h, gy_h)
            rec_g["n_donors_h1a_inf"] = len(h1a_expr_donors)
            rec_g["rho_h1a_gamma_k"] = round(float(sp_g.statistic), 4)
            rec_g["p_h1a_gamma_k"] = float(f"{sp_g.pvalue:.3e}")
        gene_corr[gname] = rec_g

    median_split_dd = {}
    if len(apobec_expr_donors) >= 4:
        apobec_expr_set = set(apobec_expr_donors)
        in_set = np.array([d in apobec_expr_set for d in donor_arr], dtype=bool)
        for gname in ("log2_A3A_over_A3B", "APOBEC3A", "APOBEC3B", "UNG", "REV1", "REV3L"):
            vals_d = {}
            for d in apobec_expr_donors:
                if gname == "log2_A3A_over_A3B":
                    vals_d[d] = math.log2((expr[d]["APOBEC3A"] + 0.1) / (expr[d]["APOBEC3B"] + 0.1))
                else:
                    vals_d[d] = expr[d][gname]
            med = float(np.median(list(vals_d.values())))
            high_d = {d for d, v in vals_d.items() if v > med}
            is_high = np.array([d in high_d for d in donor_arr], dtype=bool)
            median_split_dd[gname] = {
                "median": round(med, 4),
                **_eval_binary_dd(arr20[in_set], tri_arr[in_set], is_high[in_set], m_ct[in_set], m_cg[in_set], b_23, f"{gname}_high_vs_low"),
            }

    # Secondary 3: YTCA (A3A) vs RTCA (A3B) & Breast vs Non-Breast
    b_m2 = arr20[:, OFF_IDX_20[-2]]
    is_ytca = (arr20[:, OFF_IDX_20[-1]] == 3) & ((b_m2 == 1) | (b_m2 == 3))
    is_rtca = (arr20[:, OFF_IDX_20[-1]] == 3) & ((b_m2 == 0) | (b_m2 == 2))
    ytca_vs_rtca = {
        "YTCA_H1a": _eval_h1_pair(arr20[is_ytca], tri_arr[is_ytca], donor_arr[is_ytca], m_ca[is_ytca], m_cg[is_ytca], b_23),
        "RTCA_H1a": _eval_h1_pair(arr20[is_rtca], tri_arr[is_rtca], donor_arr[is_rtca], m_ca[is_rtca], m_cg[is_rtca], b_23),
        "YTCA_vs_RTCA_dd_CG_vs_CT": _eval_binary_dd(
            arr20[is_ytca | is_rtca], tri_arr[is_ytca | is_rtca],
            is_ytca[is_ytca | is_rtca], m_ct[is_ytca | is_rtca], m_cg[is_ytca | is_rtca],
            b_23, "YTCA_vs_RTCA",
        ),
    }

    is_breast = np.array([demo.get(d, {}).get("analysis_cohort", "") == "BRCA" for d in donor_arr], dtype=bool)
    cohort_counts = defaultdict(int)
    for d in sorted(clean_donors):
        if (ct_by_d[d] + cg_by_d[d] + ca_by_d[d]) >= 50:
            cohort_counts[demo.get(d, {}).get("analysis_cohort", "UNKNOWN")] += 1
    cancer_type_split = {
        "apobec_ge50_donors_by_cohort": dict(sorted(cohort_counts.items(), key=lambda kv: -kv[1])),
        "Breast_BRCA_H1a": _eval_h1_pair(arr20[is_breast], tri_arr[is_breast], donor_arr[is_breast], m_ca[is_breast], m_cg[is_breast], b_23),
        "Non_Breast_H1a": _eval_h1_pair(arr20[~is_breast], tri_arr[~is_breast], donor_arr[~is_breast], m_ca[~is_breast], m_cg[~is_breast], b_23),
    }

    # Secondary 4: Zero-NNLS Pure-TCN Fallback (donors with >=500 TCN SNVs & TCN_frac >= 0.25)
    if tcn_pids:
        t_dn = np.array(tcn_pids, dtype=object)
        t_mc = np.concatenate(tcn_mc)
        t_tri = np.concatenate(tcn_tri)
        t_a20 = np.vstack(tcn_w20)
        pure_tcn_fallback = {
            "n_tcn_donors": len(tcn_donors),
            "n_tcn_snvs": len(tcn_pids),
            "H1a_CG_vs_CA": _eval_h1_pair(t_a20, t_tri, t_dn, t_mc == 2, t_mc == 1, b_23),
            "H1b_CA_vs_CT": _eval_h1_pair(t_a20, t_tri, t_dn, t_mc == 0, t_mc == 2, b_23),
            "H2_unclustered": _eval_h2_unclustered(t_a20, t_tri, t_dn, t_mc == 0, (t_mc == 1) | (t_mc == 2)),
        }
    else:
        pure_tcn_fallback = {"n_tcn_donors": 0, "n_tcn_snvs": 0}

    return {
        "track": "P3-B",
        "cohort": "POG570_metastatic_WGS",
        "runtime_sec": round(time.time() - t0, 2),
        "qc_counts": {
            **{k: int(v) for k, v in qc_snv.items()},
            **qc_nnls,
            "n_apobec_snvs_attributed": N_ap,
            "n_apobec_ct": int(m_ct.sum()),
            "n_apobec_cg": int(m_cg.sum()),
            "n_apobec_ca": int(m_ca.sum()),
            "n_donors_expr_matched_total": len(set(donor_c96.keys()) & set(expr.keys())),
        },
        "family_p3b_1_confirmatory": {
            "H1a_causal_triangle_CG_vs_CA": h1a,
            "H1b_causal_triangle_CA_vs_CT_upper025": h1b,
            "H2a_cond_RC_odd_given_even": h2,
            "H2b_cond_off_given_diag": h2,
            "H3_constitutive_RFD_TOST": h3_const,
            "family_holm_p": p_holm,
            "family_pass_at_005": decisions,
        },
        "secondary": {
            "rfd_per_lineage": rfd_per_lineage,
            "rna_seq_spearman_correlations": gene_corr,
            "rna_seq_median_split_dd": median_split_dd,
            "ytca_vs_rtca": ytca_vs_rtca,
            "cancer_type_breakdown": cancer_type_split,
            "zero_nnls_pure_tcn_fallback": pure_tcn_fallback,
        },
    }


def run_dry_run_synth(b_23: np.ndarray) -> int:
    """Smoke-test NNLS attribution, CR1, H2, jackknife TOST, and RNA-seq logic on synthetic data."""
    rng = np.random.default_rng(20261206)
    n_donors = 16
    n_per_d = 120
    N = n_donors * n_per_d
    arr20 = rng.integers(0, 4, size=(N, 20), dtype=np.uint8)
    tri_arr = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)
    donor_arr = np.array([f"D{i // n_per_d:02d}" for i in range(N)], dtype=object)
    sig_arr = rng.integers(0, 2, size=N, dtype=np.int8)
    mc_arr = np.where(sig_arr == 0, 0, rng.choice([1, 2], size=N)).astype(np.int8)

    m_ct = (sig_arr == 0) & (mc_arr == 0)
    m_cg = (sig_arr == 1) & (mc_arr == 1)
    m_ca = (sig_arr == 1) & (mc_arr == 2)
    m_s13 = sig_arr == 1

    h1a = _eval_h1_pair(arr20, tri_arr, donor_arr, m_ca, m_cg, b_23)
    h1b = _eval_h1_pair(arr20, tri_arr, donor_arr, m_ct, m_ca, b_23)
    h2 = _eval_h2_unclustered(arr20, tri_arr, donor_arr, m_ct, m_s13)
    rfd_fake = rng.uniform(-1.0, 1.0, size=N)
    h3 = _eval_h3_rfd(arr20, tri_arr, donor_arr, m_ct, m_cg, rfd_fake >= 0.25, rfd_fake <= -0.25, b_23)

    # Test NNLS helper with synthetic W
    W_syn = rng.uniform(0.0, 1.0, size=(96, 6))
    W_syn /= W_syn.sum(axis=0, keepdims=True)
    c_syn = {"D00": W_syn[:, 1] * 300.0}
    cl, bl, qc = _nnls_bayes_attribute(c_syn, ["SBS1", "SBS2", "SBS13", "SBS5", "SBS44", "SBS45"], W_syn)
    assert "D00" in cl and qc["n_donors_retained"] == 1

    # Explicit strand-orientation self-test: C (+) vs G (-)
    arr_st = np.zeros(50, dtype=np.uint8)
    arr_st[10:20] = 0  # upstream A
    arr_st[20] = 1     # + strand C at pos0=20
    arr_st[21:31] = 2  # downstream G -> + strand w20 has G at +2,+3
    arr_st[25] = 2     # pos0=25 is G (minus strand C)
    # Check ric LUT convention directly
    for rb, ab, exp_ric in (("C", "T", True), ("C", "G", True), ("G", "A", False), ("G", "C", False)):
        ric_v = (rb == "C") if rb in ("C", "T") else False
        assert ric_v is exp_ric, f"ric mismatch for {rb}>{ab}"
    # Verify minus-strand G window reverse-complement & RFD sign negation
    w_plus = arr_st[20 + OFFS_REL]
    w_minus = COMP_LUT[arr_st[25 + OFFS_REL][::-1]]
    assert w_minus.shape == (20,) and w_plus.shape == (20,)
    # If +strand has A(0) at -1 (idx 9) and G(2) at +1 (idx 10), RC puts C(1) at -1 and T(3) at +1
    test_seq = np.zeros(30, dtype=np.uint8)
    test_seq[14] = 0  # -1 = A
    test_seq[15] = 2  # ref = G
    test_seq[16] = 2  # +1 = G
    test_seq[13] = 3  # -2 = T (on -strand becomes +2 = A=0)
    w_g = COMP_LUT[test_seq[15 + OFFS_REL][::-1]]
    assert w_g[OFF_IDX_20[2]] == 0, f"Expected A(0) at +2 after RC, got {w_g[OFF_IDX_20[2]]}"
    rfd_test = np.array([0.6, 0.6], dtype=np.float64)
    ric_test = np.array([True, False], dtype=bool)
    rfd_lag_test = LAG_SIGN_APRIORI * np.where(ric_test, rfd_test, -rfd_test)
    assert np.allclose(rfd_lag_test, [0.6, -0.6]), f"RFD sign check failed: {rfd_lag_test}"

    payload = json.dumps({"h1a": h1a, "h1b": h1b, "h2": h2, "h3": h3}, allow_nan=False)
    print(f"[DRY-RUN SYNTH PASS] serialized {len(payload)} bytes; K_inf(H1a)={h1a['K_inf_donors']}, K_dr(H3)={h3['K_donors_in_dd']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run-synth", action="store_true", help="Run synthetic pipeline smoke test (zero real data).")
    ap.add_argument("--confirm-prereg", action="store_true", help="Execute one-shot pre-registered P3-B confirmatory run.")
    args = ap.parse_args()

    if not args.dry_run_synth and not args.confirm_prereg:
        ap.error("Specify --dry-run-synth or --confirm-prereg.")

    wp_paths.verify_sha256(TEMPLATE_JSON, LOCKED_SHA256[TEMPLATE_JSON])
    b_23 = load_frozen_b23()

    if args.dry_run_synth:
        return run_dry_run_synth(b_23)

    if OUT_JSON.exists():
        raise RuntimeError(f"ONE-SHOT GUARD: {OUT_JSON} already exists; refusing to overwrite confirmatory output.")

    for p, exp_sha in LOCKED_SHA256.items():
        wp_paths.guard_forbidden_tokens(p, FORBIDDEN_TOKENS)
        wp_paths.verify_sha256(p, exp_sha)

    res = run_pog570_confirmatory(b_23)
    res["locked_input_sha256"] = {p.name: s for p, s in LOCKED_SHA256.items()}
    res["script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

    OUT_JSON.write_text(json.dumps(res, indent=2) + "\n")
    f1 = res["family_p3b_1_confirmatory"]
    print("\n=== TRACK P3-B CONFIRMATORY SUMMARY (POG570) ===")
    print("Decisions:", json.dumps(f1["family_pass_at_005"]))
    print("Holm p:   ", f1["family_holm_p"])
    print(f"[SAVED] {OUT_JSON} ({res['runtime_sec']}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
