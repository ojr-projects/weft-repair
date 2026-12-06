#!/usr/bin/env python3
"""p3e_causal_yeast_aid_confirmatory.py — Track P3-E (Option A) Pre-Registered Confirmatory Runner.

Causal Genetic Dissection in Yeast (UNG1 / MPH1 / WT + Multi-Deaminase AID*/A3G*/A3A/A3B)
& Cross-Deaminase Generalization to Human B-Cell AID Somatic Hypermutation (WRC):
  - Family P3E-1: Puzon et al. (PNAS 2026, sd03.xlsx, sacCer3) — mph1Δ vs WT vs ung1Δ A3A/A3B WGS.
  - Family P3E-2: Taylor et al. (eLife 2013, supp1.xlsx, sacCer3) — BY4741 AID*, A3G*, A3A, A3B ± ung1Δ.
  - Family P3E-3: Machado et al. (Nature 2022, hg19) — Human Memory B-cell AID (WRC, IG vs non-IG)
                  vs same-donor Naive B / T / HSC non-AID lymphocyte controls.

STRICT PRE-REGISTRATION & VAULT GUARDS:
  - Uses ONLY frozen DEV templates from results/v01_frozen_dev_sbs2_sbs13_template.json.
  - Hard-blocks burned/unrelated tokens (nonpcawg, validation, 1000g_30x_chr18/20/22).
  - Verifies locked SHA256s on template + all 5 scratch/p3e_causal/ inputs.
  - Enforces one-shot no-overwrite guard on results/p3e_causal_yeast_aid_confirmatory.json.

Modes:
  --dry-run-synth   : Verify LUTs, RC strand orientation, CR1, 2-arm jackknife, 50-kb sandwich, and dd.
  --confirm-prereg  : Execute one-shot pre-registered Track P3-E confirmatory analysis.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import math
import os
import subprocess
import time
import zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
from scipy.stats import norm, t as t_dist

from weft_repair import inference as wi
from weft_repair import paths as wp_paths
from weft_repair import phys as wp

REPO_ROOT = wp_paths.get_repo_root()
SCRATCH_P3E = wp_paths.get_scratch_dir() / "p3e_causal"
RESULTS_DIR = REPO_ROOT / "results"

TEMPLATE_JSON = RESULTS_DIR / "v01_frozen_dev_sbs2_sbs13_template.json"
PUZON_ZIP = SCRATCH_P3E / "puzon2026_pmc13438585_supp.zip"
TAYLOR_XLSX = SCRATCH_P3E / "taylor2013_elife00534_supp1.xlsx"
SACCER3_FA_GZ = SCRATCH_P3E / "sacCer3.fa.gz"
MACHADO_COLONY = SCRATCH_P3E / "machado2022_colonyinfo.txt"
MACHADO_MUTS = SCRATCH_P3E / "machado2022_som2_indel_SNV_allDF_v2.txt.gz"

HG19_FA_GZ = Path(os.environ.get("WEFT_HG19_FA", str(wp_paths.get_weft_root() / "data/pcawg/hg19.fa.gz")))
OUT_JSON = RESULTS_DIR / "p3e_causal_yeast_aid_confirmatory.json"

LOCKED_SHA256 = {
    TEMPLATE_JSON: "9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe",
    PUZON_ZIP: "3a0d1ce9a64b97eb6743cd8d660a55ec8140be7df18de7d0166e0b56235bbbb8",
    TAYLOR_XLSX: "a4f53fabbbf0693d59193ff3d186de38f7310adc91f290577c5f8f91a5b385d5",
    SACCER3_FA_GZ: "e3a70396853eff5a012077efbd06cb97d858e12349745d102e316bb8f620f266",
    MACHADO_COLONY: "01a8268a4708feb60f0ce667b6794bd14f0b84efe02b9f7628c72d2a70e2c357",
    MACHADO_MUTS: "172a9e80933c32909d8483e0b5bf81bef6a4263beb094460d7f69245ece34ad0",
}

FORBIDDEN_TOKENS = ("nonpcawg", "validation", "1000g_30x_chr18", "1000g_30x_chr20", "1000g_30x_chr22")
VALID_HG19_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
NON_AID_TYPES = {"Naive B", "Naive T", "Memory T", "HSC"}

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

# Canonical hg19 Ig loci: IGH (chr14), IGK (chr2), IGL (chr22)
IG_BOUNDS = {
    "chr14": (106_000_000, 107_349_540),
    "chr2": (89_000_000, 90_300_000),
    "chr22": (22_300_000, 23_300_000),
}


# ---------------------------------------------------------------------------
# Frozen Templates, LUTs, XLSX Reader, and Genome Loaders
# ---------------------------------------------------------------------------
def load_frozen_templates() -> Tuple[Dict[Tuple[int, int], np.ndarray], np.ndarray]:
    """Load all frozen DEV pair unit_theta_fg_v4 vectors and b_odd = normalize(P_odd @ b_23)."""
    raw = json.loads(TEMPLATE_JSON.read_text())["templates"]
    pair_vecs: Dict[Tuple[int, int], np.ndarray] = {}
    for _, obj in raw.items():
        pr = (int(obj["pair"][0]), int(obj["pair"][1]))
        v = np.array(obj["unit_theta_fg_v4"], dtype=np.float64)
        v /= np.linalg.norm(v)
        pair_vecs[pr] = v
    subs = wp.build_named_subspaces()
    P_odd = subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T
    b_odd = P_odd @ pair_vecs[(2, 3)]
    b_odd /= np.linalg.norm(b_odd)
    return pair_vecs, b_odd


def _col_idx_from_ref(cell_ref: str) -> Optional[int]:
    letters = "".join(ch for ch in cell_ref if ch.isalpha())
    if not letters:
        return None
    col = 0
    for ch in letters.upper():
        col = col * 26 + (ord(ch) - 64)
    return col - 1


def read_xlsx_sheet_rows(xlsx_bytes: bytes, sheet_index_1based: int = 1) -> List[List[str]]:
    """Read an XLSX sheet using stdlib zipfile+XML, preserving sparse column positions."""
    ns = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(io.BytesIO(xlsx_bytes)) as z:
        ss: List[str] = []
        if "xl/sharedStrings.xml" in z.namelist():
            root = ET.fromstring(z.read("xl/sharedStrings.xml"))
            ss = [
                "".join(t.text or "" for t in si.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t"))
                for si in root
            ]
        xml = ET.fromstring(z.read(f"xl/worksheets/sheet{sheet_index_1based}.xml"))
    rows: List[List[str]] = []
    for r in xml.findall(".//m:row", ns):
        cells: Dict[int, str] = {}
        max_c = -1
        for seq_i, c in enumerate(r.findall("m:c", ns)):
            ref_str = c.get("r", "")
            cidx = _col_idx_from_ref(ref_str) if ref_str else seq_i
            if cidx is None:
                cidx = seq_i
            ctype = c.get("t")
            if ctype == "inlineStr":
                is_el = c.find("m:is", ns)
                val = "".join(t.text or "" for t in is_el.iter("{http://schemas.openxmlformats.org/spreadsheetml/2006/main}t")) if is_el is not None else ""
            else:
                v = c.find("m:v", ns)
                val = v.text if v is not None and v.text is not None else ""
                if ctype == "s" and val != "":
                    val = ss[int(val)]
            cells[cidx] = val
            if cidx > max_c:
                max_c = cidx
        rows.append([cells.get(i, "") for i in range(max_c + 1)] if max_c >= 0 else [])
    return rows


def load_saccer3() -> Dict[str, np.ndarray]:
    """Load all sacCer3 chromosomes into uint8 arrays (~12 MB)."""
    sac: Dict[str, np.ndarray] = {}
    cur: Optional[str] = None
    chunks: List[bytes] = []
    with gzip.open(SACCER3_FA_GZ, "rb") as f:
        for ln in f:
            if ln.startswith(b">"):
                if cur is not None:
                    sac[cur] = LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
                cur = ln[1:].split()[0].decode("ascii")
                chunks = []
            else:
                chunks.append(ln.strip())
        if cur is not None:
            sac[cur] = LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    return sac


def iter_hg19_chroms(target_chroms: set):
    """Stream target hg19 chromosomes one at a time as uint8 arrays with valid21 mask."""
    wp_paths.guard_forbidden_tokens(HG19_FA_GZ, FORBIDDEN_TOKENS)
    proc = subprocess.Popen(["gzip", "-dc", str(HG19_FA_GZ)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur: Optional[str] = None
    chunks: List[bytes] = []
    seen = 0

    def _emit(ch_name: str, seq_chunks: List[bytes]):
        arr = LUT_UPPER[np.frombuffer(b"".join(seq_chunks), dtype=np.uint8)]
        L = len(arr)
        ok = (arr < 4).astype(np.int32)
        cs = np.empty(L + 1, dtype=np.int32)
        cs[0] = 0
        np.cumsum(ok, out=cs[1:])
        v21 = np.zeros(L, dtype=bool)
        if L > 21:
            v21[10 : L - 10] = (cs[21:] - cs[:-21]) == 21
        return ch_name, arr, v21

    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur is not None and cur in target_chroms:
                yield _emit(cur, chunks)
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
        yield _emit(cur, chunks)
    try:
        proc.terminate()
    except OSError:
        pass
    proc.wait()


def extract_oriented_windows(arr: np.ndarray, pos: np.ndarray, ri: np.ndarray, ai: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Extract pyrimidine-C oriented 20-bp flank arrays, 6-class mut code, tri16, and ref_is_C."""
    w20 = arr[pos[:, None] + OFFS_REL[None, :]]
    ric = ri == 1  # True iff +strand ref is 'C'; False for 'G','T','A'
    is_rc = (ri == 0) | (ri == 2)  # purine ref on +strand -> reverse-complement to pyrimidine
    if np.any(is_rc):
        w20[is_rc] = COMP_LUT[w20[is_rc, ::-1]]
    tri16 = w20[:, 9].astype(np.int32) * 4 + w20[:, 10].astype(np.int32)

    # Pyrimidine-oriented alt: 0=A, 1=C, 2=G, 3=T
    alt_p = np.where(is_rc, COMP_LUT[ai], ai)
    cls6 = np.full(len(pos), -1, dtype=np.int8)
    is_c_pyr = (ri == 1) | (ri == 2)
    cls6[is_c_pyr & (alt_p == 3)] = 0  # C>T
    cls6[is_c_pyr & (alt_p == 2)] = 1  # C>G
    cls6[is_c_pyr & (alt_p == 0)] = 2  # C>A
    is_t_pyr = ~is_c_pyr
    cls6[is_t_pyr & (alt_p == 1)] = 3  # T>C
    cls6[is_t_pyr & (alt_p == 2)] = 4  # T>G
    cls6[is_t_pyr & (alt_p == 0)] = 5  # T>A
    return w20, cls6, tri16, ric


def dedup_and_mindist_mask(pos: np.ndarray, grp: np.ndarray, alt: np.ndarray, *, min_dist: int = 10) -> np.ndarray:
    """Return sorted index array deduplicated by (grp, pos, alt), optionally dropping pairs with dist < min_dist."""
    if len(pos) == 0:
        return np.zeros(0, dtype=np.int64)
    order = np.lexsort((alt, pos, grp))
    p_s, g_s, a_s = pos[order], grp[order], alt[order]
    dup = np.zeros(len(order), dtype=bool)
    if len(order) >= 2:
        dup[1:] = (g_s[1:] == g_s[:-1]) & (p_s[1:] == p_s[:-1]) & (a_s[1:] == a_s[:-1])
    uniq_idx = order[~dup]
    if min_dist <= 0 or len(uniq_idx) < 2:
        return uniq_idx
    p_u, g_u = pos[uniq_idx], grp[uniq_idx]
    close = (g_u[1:] == g_u[:-1]) & ((p_u[1:] - p_u[:-1]) < min_dist)
    bad = np.zeros(len(uniq_idx), dtype=bool)
    bad[:-1] |= close
    bad[1:] |= close
    return uniq_idx[~bad]


# ---------------------------------------------------------------------------
# Statistical Evaluators
# ---------------------------------------------------------------------------
def eval_cr1_within_cluster(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    cluster_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    b_vec: np.ndarray,
    *,
    pair: Tuple[int, int] = (2, 3),
) -> dict:
    """Within-cluster (cluster x tri) 1-df CR1 + exact/MC sign-flip inference."""
    m = m_a | m_b
    if not np.any(m):
        return {
            "n_a_informative": 0, "n_b_informative": 0,
            "K_inf_clusters": 0, "K_eff_clusters": 0.0, "n_pos_clusters": 0,
            "too_few_clusters": True, "gamma_hat": 0.0, "se_conservative": 0.0,
            "p_1s_pos_t": 1.0, "p_2s_t": 1.0, "p_signflip_1s_pos": 1.0, "p_upper_lt_025_t": 1.0,
        }
    y = m_b[m].astype(np.int64)
    cl = cluster_arr[m]
    tr = tri_arr[m].astype(np.int64)
    i1, i2 = OFF_IDX_20[pair[0]], OFF_IDX_20[pair[1]]
    cell = arr20[m, i1].astype(np.int64) * 4 + arr20[m, i2].astype(np.int64)

    uniq_c, inv_c = np.unique(cl, return_inverse=True)
    K_all = len(uniq_c)
    flat = ((inv_c * 16 + tr) * 2 + y) * 16 + cell
    tens = np.bincount(flat, minlength=K_all * 512).reshape(K_all, 16, 2, 16)

    u_list, h_list = [], []
    U_tot = np.zeros(9, dtype=np.float64)
    I_tot = np.zeros((9, 9), dtype=np.float64)
    n_a_inf = n_b_inf = 0
    for k in range(K_all):
        if not np.any((tens[k, :, 0, :].sum(axis=1) > 0) & (tens[k, :, 1, :].sum(axis=1) > 0)):
            continue
        rk = wp.score_and_fisher_2sample(
            [tens[k, s, 0].reshape(4, 4) for s in range(16)],
            [tens[k, s, 1].reshape(4, 4) for s in range(16)],
        )
        U_tot += rk["U"]
        I_tot += rk["I"]
        n_a_inf += int(rk["n0"])
        n_b_inf += int(rk["n1"])
        u_list.append(float(b_vec @ rk["U"]))
        h_list.append(float(b_vec @ rk["I"] @ b_vec))

    u_arr = np.array(u_list, dtype=np.float64)
    h_arr = np.array(h_list, dtype=np.float64)
    cr1 = wi.cr1_cluster_1df(u_arr, h_arr, exact_signflip_max_k=20, n_mc=2000, seed=2026120602)
    if cr1["too_few_clusters"]:
        return {
            "n_a_informative": n_a_inf, "n_b_informative": n_b_inf,
            "K_inf_clusters": int(cr1["K_inf"]), "K_eff_clusters": 0.0, "n_pos_clusters": 0,
            "too_few_clusters": True, "gamma_hat": 0.0, "se_conservative": 0.0,
            "p_1s_pos_t": 1.0, "p_2s_t": 1.0, "p_signflip_1s_pos": 1.0, "p_upper_lt_025_t": 1.0,
        }

    g_hat = float(cr1["gamma_hat"])
    se_cons = float(cr1["se_conservative"])
    df_t = int(cr1["df"])
    t_crit = float(t_dist.ppf(0.975, df=df_t))
    p_lt025 = float(t_dist.cdf((g_hat - 0.25) / max(se_cons, 1e-18), df=df_t))
    rk_all = wp.project_subspace_test(U_tot, I_tot, b_vec[:, None])
    return {
        "pair": list(pair),
        "n_a_informative": n_a_inf,
        "n_b_informative": n_b_inf,
        "K_inf_clusters": int(cr1["K_inf"]),
        "K_eff_clusters": round(float(cr1["K_eff"]), 2),
        "n_pos_clusters": int(cr1["n_pos"]),
        "signflip_mode": cr1["signflip_mode"],
        "gamma_hat": round(g_hat, 4),
        "se_model": round(float(cr1["se_model"]), 4),
        "se_cr1": round(float(cr1["se_cr1"]), 4),
        "se_conservative": round(se_cons, 4),
        "ci95_gamma_t": [round(g_hat - t_crit * se_cons, 4), round(g_hat + t_crit * se_cons, 4)],
        "t_stat": round(float(cr1["t_stat"]), 3),
        "df_t": df_t,
        "p_1s_pos_t": float(f"{cr1['p_1s_pos']:.3e}"),
        "p_2s_t": float(f"{cr1['p_2s']:.3e}"),
        "p_signflip_1s_pos": float(f"{cr1['p_signflip_1s_pos']:.3e}"),
        "p_upper_lt_025_t": float(f"{p_lt025:.3e}"),
        "T_1df_model": round(float(rk_all["T"]), 2),
    }


def eval_unclustered_cond(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    cluster_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    *,
    pair: Tuple[int, int] = (2, 3),
) -> dict:
    """Within-cluster (cluster x tri) unclustered conditional subspace tests (RC_odd|even, off|diag)."""
    m = m_a | m_b
    if not np.any(m):
        return {
            "n_a": int(m_a.sum()), "n_b": int(m_b.sum()), "n_informative_strata": 0,
            "T9_score": 0.0, "T_cond_RC_odd_3df_given_even": 0.0, "p_cond_RC_odd": 1.0,
            "T_cond_off_6df_given_diag": 0.0, "p_cond_off": 1.0,
        }
    y = m_b[m].astype(np.int64)
    cl = cluster_arr[m]
    tr = tri_arr[m].astype(np.int64)
    i1, i2 = OFF_IDX_20[pair[0]], OFF_IDX_20[pair[1]]
    cell = arr20[m, i1].astype(np.int64) * 4 + arr20[m, i2].astype(np.int64)

    _, inv_c = np.unique(cl, return_inverse=True)
    K_c = int(inv_c.max()) + 1
    flat = ((inv_c * 16 + tr) * 2 + y) * 16 + cell
    tens = np.bincount(flat, minlength=K_c * 512).reshape(K_c * 16, 2, 16)
    t0s, t1s = [], []
    for si in range(K_c * 16):
        if tens[si, 0].sum() > 0 and tens[si, 1].sum() > 0:
            t0s.append(tens[si, 0].reshape(4, 4))
            t1s.append(tens[si, 1].reshape(4, 4))
    res = wp.score_and_fisher_2sample(t0s, t1s)
    subs = wp.build_named_subspaces()
    c_odd = wp.conditional_subspace_test(res["U"], res["I"], subs["V4_rc_odd_3df"])
    c_off = wp.conditional_subspace_test(res["U"], res["I"], subs["V4_off_6df"])
    return {
        "pair": list(pair),
        "n_a": int(m_a.sum()),
        "n_b": int(m_b.sum()),
        "n_informative_strata": len(t0s),
        "T9_score": round(float(res["T9_score"]), 2),
        "T_cond_RC_odd_3df_given_even": round(float(c_odd["T"]), 2),
        "p_cond_RC_odd": float(f"{c_odd['p']:.3e}"),
        "T_cond_off_6df_given_diag": round(float(c_off["T"]), 2),
        "p_cond_off": float(f"{c_off['p']:.3e}"),
    }


def eval_cross_arm_jackknife(
    arr20_a: np.ndarray,
    strata_a: np.ndarray,
    cl_a: np.ndarray,
    arr20_b: np.ndarray,
    strata_b: np.ndarray,
    cl_b: np.ndarray,
    b_vec: np.ndarray,
    *,
    pair: Tuple[int, int] = (2, 3),
) -> dict:
    """Pooled-strata 2-sample comparison (arm A=0 vs arm B=1) with delete-1 cluster jackknife SE."""
    n_a, n_b = len(arr20_a), len(arr20_b)
    if n_a == 0 or n_b == 0:
        return {"n_a": n_a, "n_b": n_b, "K_clusters": 0, "gamma_hat": 0.0, "se_conservative": 0.0, "p_1s_pos_t": 1.0}
    arr_all = np.vstack([arr20_a, arr20_b])
    st_all = np.concatenate([strata_a, strata_b]).astype(np.int64)
    cl_all = np.concatenate([cl_a, cl_b])
    y_all = np.concatenate([np.zeros(n_a, dtype=np.int64), np.ones(n_b, dtype=np.int64)])

    i1, i2 = OFF_IDX_20[pair[0]], OFF_IDX_20[pair[1]]
    cell = arr_all[:, i1].astype(np.int64) * 4 + arr_all[:, i2].astype(np.int64)

    _, inv_s = np.unique(st_all, return_inverse=True)
    S = int(inv_s.max()) + 1
    uniq_c, inv_c = np.unique(cl_all, return_inverse=True)
    K = len(uniq_c)

    flat = ((inv_c * S + inv_s) * 2 + y_all) * 16 + cell
    tens = np.bincount(flat, minlength=K * S * 32).reshape(K, S, 2, 16)
    tot = tens.sum(axis=0)

    rk_full = wp.score_and_fisher_2sample(
        [tot[s, 0].reshape(4, 4) for s in range(S)],
        [tot[s, 1].reshape(4, 4) for s in range(S)],
    )
    p_full = wp.project_subspace_test(rk_full["U"], rk_full["I"], b_vec[:, None])
    g_hat = float(p_full["gamma"])
    se_model = float(p_full["se"])

    subs = wp.build_named_subspaces()
    c_odd = wp.conditional_subspace_test(rk_full["U"], rk_full["I"], subs["V4_rc_odd_3df"])
    c_off = wp.conditional_subspace_test(rk_full["U"], rk_full["I"], subs["V4_off_6df"])

    if K >= 2 and math.isfinite(se_model):
        jack = np.empty(K, dtype=np.float64)
        for k in range(K):
            loo = tot - tens[k]
            rl = wp.score_and_fisher_2sample(
                [loo[s, 0].reshape(4, 4) for s in range(S)],
                [loo[s, 1].reshape(4, 4) for s in range(S)],
            )
            jack[k] = wp.project_subspace_test(rl["U"], rl["I"], b_vec[:, None])["gamma"]
        se_jack = math.sqrt(((K - 1.0) / K) * float(np.sum((jack - float(np.mean(jack))) ** 2)))
        se_cons = max(se_model, se_jack)
        df_t = K - 1
        t_stat = g_hat / max(se_cons, 1e-18)
        t_crit = float(t_dist.ppf(0.975, df=df_t))
        ci95 = [round(g_hat - t_crit * se_cons, 4), round(g_hat + t_crit * se_cons, 4)]
        p_1s_t = float(t_dist.sf(t_stat, df=df_t))
        p_2s_t = float(2.0 * t_dist.sf(abs(t_stat), df=df_t))
        p_1s_z = float(norm.sf(t_stat))
    else:
        se_jack = 0.0
        se_cons = se_model
        df_t = 0
        t_stat = 0.0
        ci95 = [0.0, 0.0]
        p_1s_t = p_2s_t = p_1s_z = 1.0

    return {
        "n_a": int(rk_full["n0"]),
        "n_b": int(rk_full["n1"]),
        "n_raw": [n_a, n_b],
        "K_clusters": K,
        "gamma_hat": round(g_hat, 4),
        "se_model": round(se_model, 4) if math.isfinite(se_model) else 0.0,
        "se_cluster_jackknife_cr1": round(se_jack, 4),
        "se_conservative": round(se_cons, 4) if math.isfinite(se_cons) else 0.0,
        "ci95_gamma_t": ci95,
        "t_stat": round(t_stat, 3),
        "df_t": df_t,
        "p_1s_pos_t": float(f"{p_1s_t:.3e}"),
        "p_2s_t": float(f"{p_2s_t:.3e}"),
        "p_1s_pos_z": float(f"{p_1s_z:.3e}"),
        "T9_score": round(float(rk_full["T9_score"]), 2),
        "T_cond_RC_odd_3df_given_even": round(float(c_odd["T"]), 2),
        "p_cond_RC_odd": float(f"{c_odd['p']:.3e}"),
        "T_cond_off_6df_given_diag": round(float(c_off["T"]), 2),
        "p_cond_off": float(f"{c_off['p']:.3e}"),
    }


def eval_factorial_dd_jackknife(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    cond_flag: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    cl_arr: np.ndarray,
    b_vec: np.ndarray,
    label: str,
) -> dict:
    """2x2 factorial dd (cond=1 vs cond=0) x (m_b=1 vs m_a=0) on (+2,+3) with cluster jackknife SE."""
    i1, i2 = OFF_IDX_20[2], OFF_IDX_20[3]
    idx00 = np.flatnonzero((~cond_flag) & m_a)
    idx01 = np.flatnonzero((~cond_flag) & m_b)
    idx10 = np.flatnonzero(cond_flag & m_a)
    idx11 = np.flatnonzero(cond_flag & m_b)
    if any(len(x) == 0 for x in (idx00, idx01, idx10, idx11)):
        return {"label": label, "empty_arm": True, "p_1s_pos_t": 1.0}

    all_idx = np.concatenate([idx00, idx01, idx10, idx11])
    cnd = np.concatenate([np.zeros(len(idx00) + len(idx01), dtype=np.int64), np.ones(len(idx10) + len(idx11), dtype=np.int64)])
    grp = np.concatenate([
        np.zeros(len(idx00), dtype=np.int64), np.ones(len(idx01), dtype=np.int64),
        np.zeros(len(idx10), dtype=np.int64), np.ones(len(idx11), dtype=np.int64),
    ])
    tr_r = tri_arr[all_idx].astype(np.int64)
    cell_r = arr20[all_idx, i1].astype(np.int64) * 4 + arr20[all_idx, i2].astype(np.int64)
    arm_r = cnd * 2 + grp

    uniq_c, inv_c = np.unique(cl_arr[all_idx], return_inverse=True)
    K = len(uniq_c)
    flat = ((inv_c * 16 + tr_r) * 4 + arm_r) * 16 + cell_r
    tens = np.bincount(flat, minlength=K * 1024).reshape(K, 16, 4, 16)
    tot = tens.sum(axis=0)

    dd = wp.score_and_fisher_factorial_dd(
        [tot[s, 0].reshape(4, 4) for s in range(16)],
        [tot[s, 1].reshape(4, 4) for s in range(16)],
        [tot[s, 2].reshape(4, 4) for s in range(16)],
        [tot[s, 3].reshape(4, 4) for s in range(16)],
    )
    p_b = wp.project_subspace_test(dd["U"], dd["I"], b_vec[:, None])
    subs = wp.build_named_subspaces()
    c_odd = wp.conditional_subspace_test(dd["U"], dd["I"], subs["V4_rc_odd_3df"])

    dg = float(p_b["gamma"])
    se_model = float(p_b["se"])
    if K >= 2 and math.isfinite(se_model):
        jack = np.empty(K, dtype=np.float64)
        for k in range(K):
            loo = tot - tens[k]
            rl = wp.score_and_fisher_factorial_dd(
                [loo[s, 0].reshape(4, 4) for s in range(16)],
                [loo[s, 1].reshape(4, 4) for s in range(16)],
                [loo[s, 2].reshape(4, 4) for s in range(16)],
                [loo[s, 3].reshape(4, 4) for s in range(16)],
            )
            jack[k] = wp.project_subspace_test(rl["U"], rl["I"], b_vec[:, None])["gamma"]
        se_jack = math.sqrt(((K - 1.0) / K) * float(np.sum((jack - float(np.mean(jack))) ** 2)))
        se_cons = max(se_model, se_jack)
        df_t = K - 1
        t_stat = dg / max(se_cons, 1e-18)
        t_crit = float(t_dist.ppf(0.975, df=df_t))
        ci95 = [round(dg - t_crit * se_cons, 4), round(dg + t_crit * se_cons, 4)]
        p_1s_t = float(t_dist.sf(t_stat, df=df_t))
        p_2s_t = float(2.0 * t_dist.sf(abs(t_stat), df=df_t))
    else:
        se_jack = 0.0
        se_cons = se_model
        df_t = 0
        t_stat = 0.0
        ci95 = [0.0, 0.0]
        p_1s_t = p_2s_t = 1.0

    return {
        "label": label,
        "counts_0A_0B_1A_1B": [len(idx00), len(idx01), len(idx10), len(idx11)],
        "K_clusters": K,
        "gamma_dd": round(dg, 4),
        "se_model": round(se_model, 4) if math.isfinite(se_model) else 0.0,
        "se_cluster_jackknife_cr1": round(se_jack, 4),
        "se_conservative": round(se_cons, 4) if math.isfinite(se_cons) else 0.0,
        "ci95_gamma_dd_t": ci95,
        "t_stat": round(t_stat, 3),
        "df_t": df_t,
        "p_1s_pos_t": float(f"{p_1s_t:.3e}"),
        "p_2s_t": float(f"{p_2s_t:.3e}"),
        "Z_dd_model": round(float(p_b["Z"]), 2) if math.isfinite(p_b["Z"]) else 0.0,
        "T9_dd": round(float(dd["T9_score"]), 2),
        "T_cond_RC_odd_3df": round(float(c_odd["T"]), 2),
        "p_cond_RC_odd_3df": float(f"{c_odd['p']:.3e}"),
    }


def eval_block_sandwich_b23(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    chrom_l: Sequence[str],
    pos_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    b_23: np.ndarray,
) -> dict:
    """(donor x tri)-stratified 50-kb genomic block sandwich 1-df Z/gamma along frozen `b_23` on (+2,+3)."""
    m = m_a | m_b
    if not np.any(m):
        return {"n_a": 0, "n_b": 0, "n_blocks_50kb": 0, "gamma_hat": 0.0, "Z_sand": 0.0, "p_1s_pos_sand": 1.0, "p_2s_sand": 1.0}
    y = m_b[m].astype(np.int64)
    a_m = arr20[m]
    _, inv_d = np.unique(donor_arr[m], return_inverse=True)
    strata = inv_d * 16 + tri_arr[m].astype(np.int64)
    i1, i2 = OFF_IDX_20[2], OFF_IDX_20[3]
    cell = a_m[:, i1].astype(np.int64) * 4 + a_m[:, i2].astype(np.int64)

    uniq_s, inv_s = np.unique(strata, return_inverse=True)
    t0_t, t1_t = wp.build_stratified_2sample_tables(a_m, y, strata, i1, i2)
    res = wp.score_and_fisher_2sample(t0_t, t1_t)

    p1_hat = np.zeros((len(uniq_s), 16), dtype=np.float64)
    for si in range(len(uniq_s)):
        n0s, n1s = t0_t[si].astype(np.float64), t1_t[si].astype(np.float64)
        if n0s.sum() <= 0 or n1s.sum() <= 0:
            continue
        mu0, mu1 = wp.ipf_2x4x4_null(n0s, n1s)
        den = mu0 + mu1
        p1_hat[si] = np.divide(mu1, den, out=np.zeros_like(den), where=den > 0).reshape(16)

    resid = y.astype(np.float64) - p1_hat[inv_s, cell]
    Qv = wp.Q_V4[cell]
    p_m = pos_arr[m]
    blk_keys = [(chrom_l[idx], int(pos_arr[idx] // 50_000)) for idx in np.flatnonzero(m)]
    uniq_b_map: Dict[Tuple[str, int], int] = {}
    inv_b = np.empty(len(blk_keys), dtype=np.int64)
    for ii, bk in enumerate(blk_keys):
        bi = uniq_b_map.get(bk)
        if bi is None:
            bi = len(uniq_b_map)
            uniq_b_map[bk] = bi
        inv_b[ii] = bi
    K_b = len(uniq_b_map)
    U_blk = np.zeros((K_b, 9), dtype=np.float64)
    for q in range(9):
        U_blk[:, q] = np.bincount(inv_b, weights=resid * Qv[:, q], minlength=K_b)

    U_tot = res["U"]
    I_tot = 0.5 * (res["I"] + res["I"].T)
    V_s = 0.5 * (U_blk.T @ U_blk + (U_blk.T @ U_blk).T)
    u_b = float(b_23 @ U_tot)
    i_b = float(b_23 @ I_tot @ b_23)
    v_b = float(b_23 @ V_s @ b_23)
    if i_b <= 1e-12 or v_b <= 1e-12:
        return {"n_a": int(m_a.sum()), "n_b": int(m_b.sum()), "n_blocks_50kb": K_b, "gamma_hat": 0.0, "Z_sand": 0.0, "p_1s_pos_sand": 1.0, "p_2s_sand": 1.0}

    gamma_hat = u_b / i_b
    z_sand = u_b / math.sqrt(v_b)
    se_gamma_sand = math.sqrt(v_b) / i_b
    return {
        "n_a": int(res["n0"]),
        "n_b": int(res["n1"]),
        "n_blocks_50kb": K_b,
        "gamma_hat": round(gamma_hat, 4),
        "se_model": round(1.0 / math.sqrt(i_b), 4),
        "se_sand": round(se_gamma_sand, 4),
        "Z_sand": round(z_sand, 2),
        "p_1s_pos_sand": float(f"{norm.sf(z_sand):.3e}"),
        "p_2s_sand": float(f"{2.0 * norm.sf(abs(z_sand)):.3e}"),
    }


# ---------------------------------------------------------------------------
# Family P3E-1: Puzon et al. (2026) Yeast sacCer3 (mph1Δ, WT, ung1Δ)
# ---------------------------------------------------------------------------
def run_p3e_1_puzon(sac: Dict[str, np.ndarray], pair_vecs: Dict[Tuple[int, int], np.ndarray]) -> dict:
    t0 = time.time()
    b_23 = pair_vecs[(2, 3)]
    with zipfile.ZipFile(PUZON_ZIP) as zo:
        xb = zo.read("pnas.2609794123.sd03.xlsx")
    rows = read_xlsx_sheet_rows(xb, 1)
    hdr = {col: i for i, col in enumerate(rows[0])}
    i_ch, i_st, i_ctx, i_mut, i_mt, i_samp, i_cid = (
        hdr["CHROM"], hdr["START"], hdr["CONTEXT"], hdr["MUTATION"], hdr["MUT_TYPE"], hdr["SAMPLE"], hdr["COMPLEX_ID"]
    )

    parsed_by_ch: Dict[str, list] = defaultdict(list)
    samp_names: Dict[str, int] = {}
    samp_list: List[dict] = []
    qc = defaultdict(int)

    for r in rows[1:]:
        if len(r) <= i_cid:
            continue
        qc["n_raw_rows"] += 1
        if r[i_mt] != "SNV":
            qc["n_non_snv_skip"] += 1
            continue
        mut = r[i_mut]
        if ">" not in mut:
            continue
        ref, alt = mut.split(">")
        if ref not in BASE_MAP or alt not in BASE_MAP or ref == alt:
            continue
        ch = r[i_ch]
        if ch not in sac:
            continue
        pos0 = int(float(r[i_st]))  # Verified 0-based against sacCer3 (100,055/100,055)
        ctx = r[i_ctx].upper()
        seq = sac[ch]
        if pos0 < 10 or pos0 >= len(seq) - 10:
            qc["n_boundary_skip"] += 1
            continue
        if seq[pos0] != BASE_MAP[ref]:
            qc["n_ref_mismatch"] += 1
            continue
        c21_exp = LUT_UPPER[np.frombuffer(ctx[40:61].encode("ascii"), dtype=np.uint8)]
        if not np.array_equal(seq[pos0 - 10 : pos0 + 11], c21_exp):
            qc["n_context21_mismatch"] += 1
            continue
        qc["n_ref_and_ctx21_ok"] += 1

        samp = r[i_samp]
        sidx = samp_names.get(samp)
        if sidx is None:
            sidx = len(samp_list)
            samp_names[samp] = sidx
            samp_list.append({"sample": samp, "geno": samp.split("_")[0]})
        parsed_by_ch[ch].append((pos0, sidx, BASE_MAP[ref], BASE_MAP[alt], r[i_cid] == "."))

    if qc["n_ref_mismatch"] > 0 or qc["n_context21_mismatch"] > 0:
        raise RuntimeError(f"Puzon sacCer3/context check failed: {dict(qc)}")

    # Extract w20 for ALL valid SNVs (both min_dist>=10 filtered and unfiltered)
    buckets = {
        "filtered": {"w20": [], "tri": [], "cls6": [], "clone": [], "geno": [], "tcn": [], "simple": []},
        "raw": {"w20": [], "tri": [], "cls6": [], "clone": [], "geno": [], "tcn": [], "simple": []},
    }
    for ch, lst in parsed_by_ch.items():
        seq = sac[ch]
        a = np.array([x[:4] for x in lst], dtype=np.int32)
        simp_a = np.array([x[4] for x in lst], dtype=bool)
        pos, sid, ri, ai = a[:, 0], a[:, 1], a[:, 2], a[:, 3]

        w20_r, cls6_r, tri_r, _ = extract_oriented_windows(seq, pos, ri, ai)
        tcn_r = w20_r[:, OFF_IDX_20[-1]] == 3

        # Always store clone-deduped min_dist>=0 ("raw") & min_dist>=10 ("filtered")
        idx_raw = dedup_and_mindist_mask(pos, sid, ai, min_dist=0)
        idx_filt = dedup_and_mindist_mask(pos, sid, ai, min_dist=10)
        qc["n_kept_no_mindist"] += len(idx_raw)
        qc["n_kept_mindist_ge10"] += len(idx_filt)

        for tag, idx_s in (("filtered", idx_filt), ("raw", idx_raw)):
            if len(idx_s) == 0:
                continue
            b = buckets[tag]
            b["w20"].append(w20_r[idx_s])
            b["tri"].append(tri_r[idx_s])
            b["cls6"].append(cls6_r[idx_s])
            b["clone"].extend(samp_list[int(s)]["sample"] for s in sid[idx_s])
            b["geno"].extend(samp_list[int(s)]["geno"] for s in sid[idx_s])
            b["tcn"].append(tcn_r[idx_s])
            b["simple"].append(simp_a[idx_s])

    def _unpack(tag: str):
        b = buckets[tag]
        return (
            np.vstack(b["w20"]),
            np.concatenate(b["tri"]),
            np.concatenate(b["cls6"]),
            np.array(b["clone"], dtype=object),
            np.array(b["geno"], dtype=object),
            np.concatenate(b["tcn"]),
            np.concatenate(b["simple"]),
        )

    arr20, tri, cls6, cln, geno, is_tcn, is_simple = _unpack("filtered")
    is_mph1 = geno == "mph1"
    is_wt = geno == "wild-type"
    is_ung1 = geno == "ung1"

    m_mph_tcn = is_mph1 & is_tcn
    e1a = eval_cr1_within_cluster(arr20, tri, cln, m_mph_tcn & (cls6 == 0), m_mph_tcn & (cls6 == 1), b_23)
    e1b = eval_cr1_within_cluster(arr20, tri, cln, m_mph_tcn & (cls6 == 2), m_mph_tcn & (cls6 == 1), b_23)
    e1c = eval_unclustered_cond(arr20, tri, cln, m_mph_tcn & (cls6 == 0), m_mph_tcn & ((cls6 == 1) | (cls6 == 2)))
    e1d = e1c

    m_mcg = is_mph1 & is_tcn & (cls6 == 1)
    m_uct = is_ung1 & is_tcn & (cls6 == 0)
    e1e = eval_cross_arm_jackknife(arr20[m_uct], tri[m_uct], cln[m_uct], arr20[m_mcg], tri[m_mcg], cln[m_mcg], b_23)

    p_raw = {
        "E1a_mph1_TCN_CG_vs_CT": e1a["p_1s_pos_t"],
        "E1b_mph1_TCN_CG_vs_CA": e1b["p_1s_pos_t"],
        "E1c_mph1_TCN_cond_RC_odd": e1c["p_cond_RC_odd"],
        "E1d_mph1_TCN_cond_off": e1d["p_cond_off"],
        "E1e_mph1_CG_vs_ung1_CT": e1e["p_1s_pos_t"],
    }
    p_holm = {k: float(f"{v:.3e}") for k, v in wi.holm_bonferroni(p_raw).items()}
    decisions = {
        "E1a": bool(p_holm["E1a_mph1_TCN_CG_vs_CT"] < 0.05 and e1a["gamma_hat"] > 0),
        "E1b": bool(p_holm["E1b_mph1_TCN_CG_vs_CA"] < 0.05 and e1b["gamma_hat"] > 0),
        "E1c": bool(p_holm["E1c_mph1_TCN_cond_RC_odd"] < 0.05),
        "E1d": bool(p_holm["E1d_mph1_TCN_cond_off"] < 0.05),
        "E1e": bool(p_holm["E1e_mph1_CG_vs_ung1_CT"] < 0.05 and e1e["gamma_hat"] > 0),
    }

    # Secondary analyses
    m_mct = is_mph1 & is_tcn & (cls6 == 0)
    m_wct = is_wt & is_tcn & (cls6 == 0)
    m_wt_tcn = is_wt & is_tcn

    stage2_ung1_excision = {
        "mph1_CT_vs_ung1_CT": eval_cross_arm_jackknife(arr20[m_uct], tri[m_uct], cln[m_uct], arr20[m_mct], tri[m_mct], cln[m_mct], b_23),
        "WT_CT_vs_ung1_CT": eval_cross_arm_jackknife(arr20[m_uct], tri[m_uct], cln[m_uct], arr20[m_wct], tri[m_wct], cln[m_wct], b_23),
    }
    wt_checks = {
        "WT_TCN_CG_vs_CT": eval_cr1_within_cluster(arr20, tri, cln, m_wt_tcn & (cls6 == 0), m_wt_tcn & (cls6 == 1), b_23),
        "WT_TCN_CG_vs_CA": eval_cr1_within_cluster(arr20, tri, cln, m_wt_tcn & (cls6 == 2), m_wt_tcn & (cls6 == 1), b_23),
        "WT_TCN_cond_H2": eval_unclustered_cond(arr20, tri, cln, m_wt_tcn & (cls6 == 0), m_wt_tcn & ((cls6 == 1) | (cls6 == 2))),
        "mph1_vs_WT_dd_TCN_CG_vs_CT": eval_factorial_dd_jackknife(
            arr20[is_mph1 | is_wt], tri[is_mph1 | is_wt], is_mph1[is_mph1 | is_wt],
            is_tcn[is_mph1 | is_wt] & (cls6[is_mph1 | is_wt] == 0),
            is_tcn[is_mph1 | is_wt] & (cls6[is_mph1 | is_wt] == 1),
            cln[is_mph1 | is_wt], b_23, "mph1_vs_WT_dd",
        ),
    }

    b_m2 = arr20[:, OFF_IDX_20[-2]]
    is_ytca = m_mph_tcn & ((b_m2 == 1) | (b_m2 == 3)) & (arr20[:, OFF_IDX_20[1]] == 0)
    is_rtca = m_mph_tcn & ((b_m2 == 0) | (b_m2 == 2)) & (arr20[:, OFF_IDX_20[1]] == 0)
    m_mph_vcn = is_mph1 & (~is_tcn)

    # Extended +2..+7 window scan in mph1 TCN C>G vs C>T
    ext_scan = {}
    for pr in ((2, 3), (2, 4), (3, 4), (4, 5), (5, 6), (6, 7)):
        ext_scan[f"({pr[0]:+d},{pr[1]:+d})"] = {
            "cr1": eval_cr1_within_cluster(arr20, tri, cln, m_mph_tcn & (cls6 == 0), m_mph_tcn & (cls6 == 1), pair_vecs[pr], pair=pr),
            "cond": eval_unclustered_cond(arr20, tri, cln, m_mph_tcn & (cls6 == 0), m_mph_tcn & (cls6 == 1), pair=pr),
        }

    # Sensitivity: no-10bp-filter & COMPLEX_ID=='.' only
    arr20_r, tri_r, cls6_r, cln_r, geno_r, is_tcn_r, is_simp_r = _unpack("raw")
    m_mr = (geno_r == "mph1") & is_tcn_r
    m_ms = m_mph_tcn & is_simple
    sens = {
        "no_10bp_filter_E1a": eval_cr1_within_cluster(arr20_r, tri_r, cln_r, m_mr & (cls6_r == 0), m_mr & (cls6_r == 1), b_23),
        "no_10bp_filter_E1b": eval_cr1_within_cluster(arr20_r, tri_r, cln_r, m_mr & (cls6_r == 2), m_mr & (cls6_r == 1), b_23),
        "complex_dot_only_E1a": eval_cr1_within_cluster(arr20, tri, cln, m_ms & (cls6 == 0), m_ms & (cls6 == 1), b_23),
        "complex_dot_only_E1b": eval_cr1_within_cluster(arr20, tri, cln, m_ms & (cls6 == 2), m_ms & (cls6 == 1), b_23),
    }

    print(f"[P3E-1 Puzon] Complete ({time.time() - t0:.1f}s) | pass={decisions}", flush=True)
    return {
        "runtime_sec": round(time.time() - t0, 2),
        "qc": dict(qc),
        "confirmatory": {
            "E1a_mph1_TCN_CG_vs_CT": e1a,
            "E1b_mph1_TCN_CG_vs_CA": e1b,
            "E1c_mph1_TCN_cond_RC_odd": e1c,
            "E1d_mph1_TCN_cond_off": e1d,
            "E1e_mph1_CG_vs_ung1_CT": e1e,
            "family_holm_p": p_holm,
            "family_pass_at_005": decisions,
        },
        "secondary": {
            "stage2_ung1_excision_CT_vs_ung1_CT": stage2_ung1_excision,
            "wt_yeast_checks": wt_checks,
            "mph1_TCN_CA_vs_CT_h1b": eval_cr1_within_cluster(arr20, tri, cln, m_mph_tcn & (cls6 == 2), m_mph_tcn & (cls6 == 0), b_23),  # C>T vs C>A
            "mph1_TCN_CA_vs_CT_correct_dir": eval_cr1_within_cluster(arr20, tri, cln, m_mph_tcn & (cls6 == 0), m_mph_tcn & (cls6 == 2), b_23),
            "mph1_VCN_CG_vs_CT": eval_cr1_within_cluster(arr20, tri, cln, m_mph_vcn & (cls6 == 0), m_mph_vcn & (cls6 == 1), b_23),
            "mph1_VCN_CG_vs_CA": eval_cr1_within_cluster(arr20, tri, cln, m_mph_vcn & (cls6 == 2), m_mph_vcn & (cls6 == 1), b_23),
            "YTCA_vs_RTCA_mph1": {
                "YTCA": eval_cr1_within_cluster(arr20[is_ytca], tri[is_ytca], cln[is_ytca], cls6[is_ytca] == 0, cls6[is_ytca] == 1, b_23),
                "RTCA": eval_cr1_within_cluster(arr20[is_rtca], tri[is_rtca], cln[is_rtca], cls6[is_rtca] == 0, cls6[is_rtca] == 1, b_23),
            },
            "extended_2_to_7_scan_mph1": ext_scan,
            "clustering_and_complex_sensitivity": sens,
        },
    }


# ---------------------------------------------------------------------------
# Family P3E-2: Taylor et al. (2013) Multi-Deaminase Yeast Validation
# ---------------------------------------------------------------------------
def run_p3e_2_taylor(sac: Dict[str, np.ndarray], b_23: np.ndarray) -> dict:
    t0 = time.time()
    rows = read_xlsx_sheet_rows(TAYLOR_XLSX.read_bytes(), 1)
    hdr_idx = next(i for i, r in enumerate(rows) if "Genotype" in r)
    hdr_t = {col.strip(): idx for idx, col in enumerate(rows[hdr_idx]) if col.strip()}
    i_gen, i_dea, i_chr, i_pos, i_ref, i_alt, i_cid = (
        hdr_t["Genotype"], hdr_t["Deaminase"], hdr_t["Chromosome"], hdr_t["Position"],
        hdr_t["Reference_Base"], hdr_t["Mutated_Base"], hdr_t["Clone_ID"],
    )
    parsed_by_ch: Dict[str, list] = defaultdict(list)
    clone_ids: Dict[Tuple[str, str, str], int] = {}
    clone_meta: List[Tuple[str, str, str]] = []
    qc = defaultdict(int)

    for r in rows[hdr_idx + 1 :]:
        if len(r) <= max(i_gen, i_dea, i_chr, i_pos, i_ref, i_alt, i_cid) or not r[i_gen].strip():
            continue
        qc["n_raw_rows"] += 1
        geno, deam, ch_raw, pos_s, ref, alt, cid = [r[k].strip() for k in (i_gen, i_dea, i_chr, i_pos, i_ref, i_alt, i_cid)]
        if ref not in BASE_MAP or alt not in BASE_MAP or ref == alt:
            continue
        ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
        if ch not in sac:
            continue
        pos0 = int(float(pos_s)) - 1
        seq = sac[ch]
        if pos0 < 10 or pos0 >= len(seq) - 10:
            qc["n_boundary_skip"] += 1
            continue
        if seq[pos0] != BASE_MAP[ref]:
            qc["n_ref_mismatch"] += 1
            continue
        qc["n_ref_ok"] += 1
        key = (geno, deam, cid)
        kidx = clone_ids.get(key)
        if kidx is None:
            kidx = len(clone_meta)
            clone_ids[key] = kidx
            clone_meta.append(key)
        parsed_by_ch[ch].append((pos0, kidx, BASE_MAP[ref], BASE_MAP[alt]))

    if qc["n_ref_mismatch"] > 0:
        raise RuntimeError(f"Taylor sacCer3 mismatch check failed: {dict(qc)}")

    w20_l, tri_l, cls6_l, geno_l, deam_l, clone_l = [], [], [], [], [], []
    for ch, lst in parsed_by_ch.items():
        seq = sac[ch]
        a = np.array(lst, dtype=np.int32)
        pos, kid, ri, ai = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
        keep = dedup_and_mindist_mask(pos, kid, ai, min_dist=10)
        qc["n_kept_mindist_ge10"] += len(keep)
        if len(keep) == 0:
            continue
        w20_c, cls6_c, tri_c, _ = extract_oriented_windows(seq, pos[keep], ri[keep], ai[keep])
        w20_l.append(w20_c)
        tri_l.append(tri_c)
        cls6_l.append(cls6_c)
        for kk in kid[keep]:
            g, d, c = clone_meta[int(kk)]
            geno_l.append(g)
            deam_l.append(d)
            clone_l.append(f"{g}|{d}|{c}")

    arr20 = np.vstack(w20_l)
    tri = np.concatenate(tri_l)
    cls6 = np.concatenate(cls6_l)
    geno = np.array(geno_l, dtype=object)
    deam = np.array(deam_l, dtype=object)
    cln = np.array(clone_l, dtype=object)

    is_by_wt = geno == "BY4741"
    is_ung = geno == "BY4741 ung1::kanMX4"
    bm2 = arr20[:, OFF_IDX_20[-2]]
    bm1 = arr20[:, OFF_IDX_20[-1]]
    is_wrc = ((bm2 == 0) | (bm2 == 3)) & ((bm1 == 0) | (bm1 == 2))
    is_cc = bm1 == 1

    # Primary E2a: BY4741 WT (AID* + A3G*), C>G vs C>T stratified by (Deaminase x tri)
    m_non_tcw = is_by_wt & ((deam == "AID*") | (deam == "A3G*"))
    deam_id = np.where(deam == "AID*", 0, 1).astype(np.int64) * 16 + tri
    ma_2a = m_non_tcw & (cls6 == 0)
    mb_2a = m_non_tcw & (cls6 == 1)
    e2a = eval_cross_arm_jackknife(arr20[ma_2a], deam_id[ma_2a], cln[ma_2a], arr20[mb_2a], deam_id[mb_2a], cln[mb_2a], b_23)

    # Primary E2b: BY4741 WT AID* alone, C>G vs C>T stratified by tri
    m_aids = is_by_wt & (deam == "AID*")
    ma_2b = m_aids & (cls6 == 0)
    mb_2b = m_aids & (cls6 == 1)
    e2b = eval_cross_arm_jackknife(arr20[ma_2b], tri[ma_2b], cln[ma_2b], arr20[mb_2b], tri[mb_2b], cln[mb_2b], b_23)

    p_raw = {
        "E2a_BY4741_AIDs_plus_A3Gs_CG_vs_CT": e2a["p_1s_pos_t"],
        "E2b_BY4741_AIDs_alone_CG_vs_CT": e2b["p_1s_pos_t"],
    }
    p_holm = {k: float(f"{v:.3e}") for k, v in wi.holm_bonferroni(p_raw).items()}
    decisions = {
        "E2a": bool(p_holm["E2a_BY4741_AIDs_plus_A3Gs_CG_vs_CT"] < 0.05 and e2a["gamma_hat"] > 0),
        "E2b": bool(p_holm["E2b_BY4741_AIDs_alone_CG_vs_CT"] < 0.05 and e2b["gamma_hat"] > 0),
    }

    # Secondary breakdowns
    def _pair_check(mask_sub: np.ndarray, c_a: int, c_b: int, *, use_deam: bool = False) -> dict:
        ma = mask_sub & (cls6 == c_a)
        mb = mask_sub & (cls6 == c_b)
        st = (np.unique(deam, return_inverse=True)[1] * 16 + tri) if use_deam else tri
        return eval_cross_arm_jackknife(arr20[ma], st[ma], cln[ma], arr20[mb], st[mb], cln[mb], b_23)

    m_a3g = is_by_wt & (deam == "A3G*")
    m_3ab = is_by_wt & ((deam == "A3A") | (deam == "A3B"))
    m_all_wt = is_by_wt & np.isin(deam, ["AID*", "A3G*", "A3A", "A3B", "AID"])

    sec = {
        "BY4741_AIDs_strict_WRC_CG_vs_CT": _pair_check(m_aids & is_wrc, 0, 1),
        "BY4741_AIDs_CG_vs_CA": _pair_check(m_aids, 2, 1),
        "BY4741_A3Gs_allC_CG_vs_CT": _pair_check(m_a3g, 0, 1),
        "BY4741_A3Gs_CC_CG_vs_CT": _pair_check(m_a3g & is_cc, 0, 1),
        "BY4741_A3A_plus_A3B_CG_vs_CT": _pair_check(m_3ab, 0, 1, use_deam=True),
        "BY4741_all_WT_deam_CG_vs_CT": _pair_check(m_all_wt, 0, 1, use_deam=True),
        "BY4741_all_WT_deam_CG_vs_CA": _pair_check(m_all_wt, 2, 1, use_deam=True),
        "WT_CT_vs_ung1_CT_AIDs": eval_cross_arm_jackknife(
            arr20[is_ung & (deam == "AID*") & (cls6 == 0)], tri[is_ung & (deam == "AID*") & (cls6 == 0)], cln[is_ung & (deam == "AID*") & (cls6 == 0)],
            arr20[m_aids & (cls6 == 0)], tri[m_aids & (cls6 == 0)], cln[m_aids & (cls6 == 0)], b_23,
        ),
        "WT_CT_vs_ung1_CT_A3Gs": eval_cross_arm_jackknife(
            arr20[is_ung & (deam == "A3G*") & (cls6 == 0)], tri[is_ung & (deam == "A3G*") & (cls6 == 0)], cln[is_ung & (deam == "A3G*") & (cls6 == 0)],
            arr20[m_a3g & (cls6 == 0)], tri[m_a3g & (cls6 == 0)], cln[m_a3g & (cls6 == 0)], b_23,
        ),
    }

    print(f"[P3E-2 Taylor] Complete ({time.time() - t0:.1f}s) | pass={decisions}", flush=True)
    return {
        "runtime_sec": round(time.time() - t0, 2),
        "qc": dict(qc),
        "confirmatory": {
            "E2a_BY4741_AIDs_plus_A3Gs_CG_vs_CT": e2a,
            "E2b_BY4741_AIDs_alone_CG_vs_CT": e2b,
            "family_holm_p": p_holm,
            "family_pass_at_005": decisions,
        },
        "secondary": sec,
    }


# ---------------------------------------------------------------------------
# Family P3E-3: Machado et al. (2022) Human B-Cell AID SHM (hg19)
# ---------------------------------------------------------------------------
def _cluster_2kb_mask(pos_sorted: np.ndarray, max_gap: int = 2000, min_snvs: int = 3) -> np.ndarray:
    """Flag SNVs belonging to connected components with >= min_snvs and gap <= max_gap."""
    n = len(pos_sorted)
    out = np.zeros(n, dtype=bool)
    if n < min_snvs:
        return out
    i = 0
    while i < n:
        j = i + 1
        while j < n and (pos_sorted[j] - pos_sorted[j - 1]) <= max_gap:
            j += 1
        if (j - i) >= min_snvs:
            out[i:j] = True
        i = j
    return out


def run_p3e_3_machado(b_23: np.ndarray, b_odd: np.ndarray) -> dict:
    t0 = time.time()
    s_info: Dict[str, Tuple[int, int, str]] = {}
    donors_list: List[str] = []
    d_map: Dict[str, int] = {}
    clones_list: List[str] = []
    c_map: Dict[str, int] = {}

    with MACHADO_COLONY.open("r", encoding="utf-8", errors="ignore") as f:
        hdr = {c: i for i, c in enumerate(f.readline().rstrip("\r\n").split("\t"))}
        ic, idn, ict = hdr["colony"], hdr["Donor"], hdr["Cell.type2"]
        for ln in f:
            ps = ln.rstrip("\r\n").split("\t")
            if len(ps) <= max(ic, idn, ict):
                continue
            col, don, ct = ps[ic], ps[idn], ps[ict]
            if don not in d_map:
                d_map[don] = len(donors_list)
                donors_list.append(don)
            if col not in c_map:
                c_map[col] = len(clones_list)
                clones_list.append(col)
            s_info[col] = (d_map[don], c_map[col], ct)

    # Compact per-chrom record storage: separately for Memory B (arm=0) and Non-AID Controls (arm=1)
    # Using sorted tuples (pos0, didx, cidx, ri, ai, is_naive_b)
    recs_mb: Dict[str, list] = defaultdict(list)
    recs_ctrl: Dict[str, list] = defaultdict(list)
    qc = defaultdict(int)
    with gzip.open(MACHADO_MUTS, "rt", encoding="utf-8", errors="ignore") as f:
        hdr = {c: i for i, c in enumerate(f.readline().rstrip("\r\n").split("\t"))}
        ich, ipos, iref, ialt, isamp = hdr["chr"], hdr["pos"], hdr["ref"], hdr["mut"], hdr["sample"]
        for ln in f:
            qc["n_raw_rows"] += 1
            ps = ln.rstrip("\r\n").split("\t")
            if len(ps) <= isamp:
                continue
            ref, alt = ps[iref], ps[ialt]
            if len(ref) != 1 or len(alt) != 1 or ref == alt:
                qc["n_indel_skip"] += 1
                continue
            ri, ai = BASE_MAP.get(ref), BASE_MAP.get(alt)
            if ri is None or ai is None:
                continue
            ch = ps[ich] if ps[ich].startswith("chr") else f"chr{ps[ich]}"
            if ch not in VALID_HG19_CHROMS:
                continue
            info = s_info.get(ps[isamp])
            if info is None:
                qc["n_unmatched_colony_skip"] += 1
                continue
            didx, cidx, ct = info
            pos0 = int(float(ps[ipos])) - 1
            if ct == "Memory B":
                recs_mb[ch].append((pos0, didx, cidx, ri, ai))
            elif ct in NON_AID_TYPES:
                recs_ctrl[ch].append((pos0, didx, cidx, ri, ai, 1 if ct == "Naive B" else 0))

    # Collector helper for arm buckets
    def _empty_bkt():
        return {"w20": [], "tri": [], "cls6": [], "donor": [], "clone": [], "chr": [], "pos": [], "nb": []}

    bkt_mb = _empty_bkt()       # min_dist>=10 donor-deduped Memory B C/G WRC
    bkt_mb_ig_nodist = _empty_bkt()  # min_dist=0 donor-deduped Memory B IG (all C & WRC recorded)
    bkt_mb_clust = _empty_bkt()      # 2kb>=3 SNV clusters in Memory B (WRC)
    bkt_ctrl = _empty_bkt()     # min_dist>=10 donor-deduped Non-AID Controls C/G WRC
    bkt_ctrl_vcn = _empty_bkt() # min_dist>=10 donor-deduped Non-AID Controls non-CpG VCN (50-kb b_odd check)

    for ch, arr, v21 in iter_hg19_chroms(VALID_HG19_CHROMS):
        L = len(arr)
        lo_ig, hi_ig = IG_BOUNDS.get(ch, (-1, -1))

        # --- Arm A: Memory B ---
        if ch in recs_mb:
            a = np.array(recs_mb[ch], dtype=np.int32)
            pos, did, cid, ri, ai = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4]
            ok = (pos >= 10) & (pos < L - 10) & (arr[pos] < 4) & v21[pos]
            qc["mb_n_repeat_skip"] += int(np.sum(~ok))
            pos, did, cid, ri, ai = pos[ok], did[ok], cid[ok], ri[ok], ai[ok]
            rok = arr[pos] == ri
            qc["n_ref_ok"] += int(np.sum(rok))
            qc["n_ref_mismatch"] += int(np.sum(~rok))
            pos, did, cid, ri, ai = pos[rok], did[rok], cid[rok], ri[rok], ai[rok]

            # All donor-deduped (for 2kb cluster detection!) before WRC cut
            idx_nodist_all = dedup_and_mindist_mask(pos, did, ai, min_dist=0)
            # Detect 2kb clusters on sorted donor-deduped Memory B SNVs across chromosome
            pos_all_s = np.sort(pos[idx_nodist_all])
            # Recompute cluster flags cleanly in coordinate space
            # Wait: map each site in idx_nodist_all directly to sorted order
            ord_pos = np.argsort(pos[idx_nodist_all])
            idx_sorted_nd = idx_nodist_all[ord_pos]
            c2kb_mask = _cluster_2kb_mask(pos[idx_sorted_nd], max_gap=2000, min_snvs=3)

            # A1: IG no-min_dist check (canonical IGH/IGK/IGL)
            in_ig_nd = (pos[idx_nodist_all] >= lo_ig) & (pos[idx_nodist_all] <= hi_ig)
            sel_ig_nd = idx_nodist_all[in_ig_nd]
            if len(sel_ig_nd) > 0:
                w20, cls6, tri, _ = extract_oriented_windows(arr, pos[sel_ig_nd], ri[sel_ig_nd], ai[sel_ig_nd])
                isc = (cls6 >= 0) & (cls6 < 3)
                if np.any(isc):
                    bkt_mb_ig_nodist["w20"].append(w20[isc])
                    bkt_mb_ig_nodist["tri"].append(tri[isc])
                    bkt_mb_ig_nodist["cls6"].append(cls6[isc])
                    bkt_mb_ig_nodist["donor"].extend(donors_list[d] for d in did[sel_ig_nd][isc])
                    bkt_mb_ig_nodist["clone"].extend(clones_list[c] for c in cid[sel_ig_nd][isc])
                    bkt_mb_ig_nodist["chr"].extend([ch] * int(np.sum(isc)))
                    bkt_mb_ig_nodist["pos"].append(pos[sel_ig_nd][isc].astype(np.int64))

            # A2: 2kb clustered SHM hotspots WRC (C/G mutations, min_dist=0 inside SHM clusters)
            sel_cl = idx_sorted_nd[c2kb_mask]
            if len(sel_cl) > 0:
                w20, cls6, tri, _ = extract_oriented_windows(arr, pos[sel_cl], ri[sel_cl], ai[sel_cl])
                bm2, bm1 = w20[:, OFF_IDX_20[-2]], w20[:, OFF_IDX_20[-1]]
                m_wrc = (cls6 >= 0) & (cls6 < 3) & ((bm2 == 0) | (bm2 == 3)) & ((bm1 == 0) | (bm1 == 2))
                if np.any(m_wrc):
                    bkt_mb_clust["w20"].append(w20[m_wrc])
                    bkt_mb_clust["tri"].append(tri[m_wrc])
                    bkt_mb_clust["cls6"].append(cls6[m_wrc])
                    bkt_mb_clust["donor"].extend(donors_list[d] for d in did[sel_cl][m_wrc])
                    bkt_mb_clust["clone"].extend(clones_list[c] for c in cid[sel_cl][m_wrc])
                    bkt_mb_clust["chr"].extend([ch] * int(np.sum(m_wrc)))
                    bkt_mb_clust["pos"].append(pos[sel_cl][m_wrc].astype(np.int64))

            # A3: Primary Memory B donor-deduped + min_dist>=10, WRC C>T/G/A
            idx_md10 = dedup_and_mindist_mask(pos, did, ai, min_dist=10)
            if len(idx_md10) > 0:
                w20, cls6, tri, _ = extract_oriented_windows(arr, pos[idx_md10], ri[idx_md10], ai[idx_md10])
                bm2, bm1 = w20[:, OFF_IDX_20[-2]], w20[:, OFF_IDX_20[-1]]
                m_wrc = (cls6 >= 0) & (cls6 < 3) & ((bm2 == 0) | (bm2 == 3)) & ((bm1 == 0) | (bm1 == 2))
                if np.any(m_wrc):
                    bkt_mb["w20"].append(w20[m_wrc])
                    bkt_mb["tri"].append(tri[m_wrc])
                    bkt_mb["cls6"].append(cls6[m_wrc])
                    bkt_mb["donor"].extend(donors_list[d] for d in did[idx_md10][m_wrc])
                    bkt_mb["clone"].extend(clones_list[c] for c in cid[idx_md10][m_wrc])
                    bkt_mb["chr"].extend([ch] * int(np.sum(m_wrc)))
                    bkt_mb["pos"].append(pos[idx_md10][m_wrc].astype(np.int64))

        # --- Arm B: Non-AID Controls ---
        if ch in recs_ctrl:
            a = np.array(recs_ctrl[ch], dtype=np.int32)
            pos, did, cid, ri, ai, is_nb = a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]
            ok = (pos >= 10) & (pos < L - 10) & (arr[pos] < 4) & v21[pos]
            qc["ctrl_n_repeat_skip"] += int(np.sum(~ok))
            pos, did, cid, ri, ai, is_nb = pos[ok], did[ok], cid[ok], ri[ok], ai[ok], is_nb[ok]
            rok = arr[pos] == ri
            qc["n_ref_ok"] += int(np.sum(rok))
            qc["n_ref_mismatch"] += int(np.sum(~rok))
            pos, did, cid, ri, ai, is_nb = pos[rok], did[rok], cid[rok], ri[rok], ai[rok], is_nb[rok]

            idx_md10 = dedup_and_mindist_mask(pos, did, ai, min_dist=10)
            if len(idx_md10) > 0:
                w20, cls6, tri, _ = extract_oriented_windows(arr, pos[idx_md10], ri[idx_md10], ai[idx_md10])
                bm2, bm1, bp1 = w20[:, OFF_IDX_20[-2]], w20[:, OFF_IDX_20[-1]], w20[:, OFF_IDX_20[1]]
                m_wrc = (cls6 >= 0) & (cls6 < 3) & ((bm2 == 0) | (bm2 == 3)) & ((bm1 == 0) | (bm1 == 2))
                if np.any(m_wrc):
                    bkt_ctrl["w20"].append(w20[m_wrc])
                    bkt_ctrl["tri"].append(tri[m_wrc])
                    bkt_ctrl["cls6"].append(cls6[m_wrc])
                    bkt_ctrl["donor"].extend(donors_list[d] for d in did[idx_md10][m_wrc])
                    bkt_ctrl["chr"].extend([ch] * int(np.sum(m_wrc)))
                    bkt_ctrl["pos"].append(pos[idx_md10][m_wrc].astype(np.int64))
                    bkt_ctrl["nb"].append(is_nb[idx_md10][m_wrc].astype(bool))

                # Non-CpG VCN negative-control audit on autosomal non-AID cells
                if ch != "chrX":
                    m_vcn = (cls6 >= 0) & (cls6 < 3) & (bm1 != 3) & (bp1 != 2)
                    if np.any(m_vcn):
                        bkt_ctrl_vcn["w20"].append(w20[m_vcn])
                        bkt_ctrl_vcn["tri"].append(tri[m_vcn])
                        bkt_ctrl_vcn["cls6"].append(cls6[m_vcn])
                        bkt_ctrl_vcn["donor"].extend(donors_list[d] for d in did[idx_md10][m_vcn])
                        bkt_ctrl_vcn["chr"].extend([ch] * int(np.sum(m_vcn)))
                        bkt_ctrl_vcn["pos"].append(pos[idx_md10][m_vcn].astype(np.int64))

    recs_mb.clear()
    recs_ctrl.clear()
    tot_r = qc["n_ref_ok"] + qc["n_ref_mismatch"]
    if tot_r == 0 or (qc["n_ref_mismatch"] / tot_r) > 0.001:
        raise RuntimeError(f"Machado hg19 ref mismatch gate failed: {dict(qc)}")

    def _unpack_bkt(b: dict, has_nb: bool = False):
        if not b["donor"]:
            return (np.zeros((0, 20), dtype=np.uint8), np.zeros(0, dtype=np.int32), np.zeros(0, dtype=np.int8), np.array([], dtype=object), np.array([], dtype=object), [], np.zeros(0, dtype=np.int64)) + ((np.zeros(0, dtype=bool),) if has_nb else ())
        out = (
            np.vstack(b["w20"]),
            np.concatenate(b["tri"]),
            np.concatenate(b["cls6"]),
            np.array(b["donor"], dtype=object),
            np.array(b["clone"], dtype=object) if b["clone"] else np.array([], dtype=object),
            b["chr"],
            np.concatenate(b["pos"]),
        )
        return out + (np.concatenate(b["nb"]),) if has_nb else out

    mb_w20, mb_tri, mb_cls, mb_don, mb_cln, mb_chr, mb_pos = _unpack_bkt(bkt_mb)
    ignd_w20, ignd_tri, ignd_cls, ignd_don, ignd_cln, ignd_chr, ignd_pos = _unpack_bkt(bkt_mb_ig_nodist)
    cl_w20, cl_tri, cl_cls, cl_don, cl_cln, cl_chr, cl_pos = _unpack_bkt(bkt_mb_clust)
    ct_w20, ct_tri, ct_cls, ct_don, _, ct_chr, ct_pos, ct_nb = _unpack_bkt(bkt_ctrl, has_nb=True)
    vcn_w20, vcn_tri, vcn_cls, vcn_don, _, vcn_chr, vcn_pos = _unpack_bkt(bkt_ctrl_vcn)

    # Identify canonical IG mask inside min_dist>=10 Memory B WRC
    mb_in_ig = np.array([
        (ch in IG_BOUNDS) and (IG_BOUNDS[ch][0] <= int(p) <= IG_BOUNDS[ch][1])
        for ch, p in zip(mb_chr, mb_pos)
    ], dtype=bool)

    # E3a: Memory B Canonical IG Loci WRC C>G vs C>T (+2,+3), donor jackknife
    ma_3a = mb_in_ig & (mb_cls == 0)
    mb_3a = mb_in_ig & (mb_cls == 1)
    e3a = eval_cross_arm_jackknife(mb_w20[ma_3a], mb_tri[ma_3a], mb_don[ma_3a], mb_w20[mb_3a], mb_tri[mb_3a], mb_don[mb_3a], b_23)

    # E3b: Memory B Genome-Wide WRC C>G vs C>A (+2,+3), 50-kb block sandwich along b_23 (+ donor/clone CR1)
    e3b_sand = eval_block_sandwich_b23(mb_w20, mb_tri, mb_don, mb_chr, mb_pos, mb_cls == 2, mb_cls == 1, b_23)
    e3b_donor_cr1 = eval_cr1_within_cluster(mb_w20, mb_tri, mb_don, mb_cls == 2, mb_cls == 1, b_23)
    e3b_clone_cr1 = eval_cr1_within_cluster(mb_w20, mb_tri, mb_cln, mb_cls == 2, mb_cls == 1, b_23)
    e3b = {**e3b_sand, "donor_cr1": e3b_donor_cr1, "clone_cr1_on_donor_dedup": e3b_clone_cr1}

    # E3c: Memory B vs Non-AID Controls 2x2 factorial dd on WRC C>G vs C>T (+2,+3), donor jackknife
    comb_w20 = np.vstack([mb_w20, ct_w20])
    comb_tri = np.concatenate([mb_tri, ct_tri])
    comb_cls = np.concatenate([mb_cls, ct_cls])
    comb_don = np.concatenate([mb_don, ct_don])
    comb_is_mb = np.concatenate([np.ones(len(mb_w20), dtype=bool), np.zeros(len(ct_w20), dtype=bool)])
    e3c = eval_factorial_dd_jackknife(comb_w20, comb_tri, comb_is_mb, comb_cls == 0, comb_cls == 1, comb_don, b_23, "MemoryB_vs_NonAID_WRC_dd")

    p_raw = {
        "E3a_MemB_IG_WRC_CG_vs_CT": e3a["p_1s_pos_t"],
        "E3b_MemB_GW_WRC_CG_vs_CA_sand": e3b["p_1s_pos_sand"],
        "E3c_MemB_vs_NonAID_dd_CG_vs_CT": e3c["p_1s_pos_t"],
    }
    p_holm = {k: float(f"{v:.3e}") for k, v in wi.holm_bonferroni(p_raw).items()}
    decisions = {
        "E3a": bool(p_holm["E3a_MemB_IG_WRC_CG_vs_CT"] < 0.05 and e3a["gamma_hat"] > 0),
        "E3b": bool(p_holm["E3b_MemB_GW_WRC_CG_vs_CA_sand"] < 0.05 and e3b["Z_sand"] > 0),
        "E3c": bool(p_holm["E3c_MemB_vs_NonAID_dd_CG_vs_CT"] < 0.05 and e3c["gamma_dd"] > 0),
    }

    # Secondary checks
    ignd_bm2 = ignd_w20[:, OFF_IDX_20[-2]] if len(ignd_w20) else np.zeros(0, dtype=np.uint8)
    ignd_bm1 = ignd_w20[:, OFF_IDX_20[-1]] if len(ignd_w20) else np.zeros(0, dtype=np.uint8)
    ignd_wrc = ((ignd_bm2 == 0) | (ignd_bm2 == 3)) & ((ignd_bm1 == 0) | (ignd_bm1 == 2))

    # Memory B vs Naive B only dd
    nb_w20 = np.vstack([mb_w20, ct_w20[ct_nb]])
    nb_tri = np.concatenate([mb_tri, ct_tri[ct_nb]])
    nb_cls = np.concatenate([mb_cls, ct_cls[ct_nb]])
    nb_don = np.concatenate([mb_don, ct_don[ct_nb]])
    nb_is_mb = np.concatenate([np.ones(len(mb_w20), dtype=bool), np.zeros(int(ct_nb.sum()), dtype=bool)])

    sec = {
        "MemB_IG_no_10bp_filter": {
            "WRC_CG_vs_CT": eval_cross_arm_jackknife(
                ignd_w20[ignd_wrc & (ignd_cls == 0)], ignd_tri[ignd_wrc & (ignd_cls == 0)], ignd_don[ignd_wrc & (ignd_cls == 0)],
                ignd_w20[ignd_wrc & (ignd_cls == 1)], ignd_tri[ignd_wrc & (ignd_cls == 1)], ignd_don[ignd_wrc & (ignd_cls == 1)], b_23,
            ),
            "allC_CG_vs_CT": eval_cross_arm_jackknife(
                ignd_w20[ignd_cls == 0], ignd_tri[ignd_cls == 0], ignd_don[ignd_cls == 0],
                ignd_w20[ignd_cls == 1], ignd_tri[ignd_cls == 1], ignd_don[ignd_cls == 1], b_23,
            ),
            "allC_CG_vs_CA": eval_cross_arm_jackknife(
                ignd_w20[ignd_cls == 2], ignd_tri[ignd_cls == 2], ignd_don[ignd_cls == 2],
                ignd_w20[ignd_cls == 1], ignd_tri[ignd_cls == 1], ignd_don[ignd_cls == 1], b_23,
            ),
            "WRC_cond": eval_unclustered_cond(ignd_w20, ignd_tri, ignd_don, ignd_wrc & (ignd_cls == 0), ignd_wrc & (ignd_cls == 1)),
        },
        "MemB_2kb_clustered_SHM_WRC": {
            "n_snvs": int(len(cl_w20)),
            "CG_vs_CT": eval_cross_arm_jackknife(cl_w20[cl_cls == 0], cl_tri[cl_cls == 0], cl_don[cl_cls == 0], cl_w20[cl_cls == 1], cl_tri[cl_cls == 1], cl_don[cl_cls == 1], b_23),
            "CG_vs_CA": eval_cross_arm_jackknife(cl_w20[cl_cls == 2], cl_tri[cl_cls == 2], cl_don[cl_cls == 2], cl_w20[cl_cls == 1], cl_tri[cl_cls == 1], cl_don[cl_cls == 1], b_23),
        },
        "MemB_nonIG_WRC": {
            "CG_vs_CT_sand": eval_block_sandwich_b23(mb_w20[~mb_in_ig], mb_tri[~mb_in_ig], mb_don[~mb_in_ig], [c for c, f in zip(mb_chr, mb_in_ig) if not f], mb_pos[~mb_in_ig], mb_cls[~mb_in_ig] == 0, mb_cls[~mb_in_ig] == 1, b_23),
            "CG_vs_CA_sand": eval_block_sandwich_b23(mb_w20[~mb_in_ig], mb_tri[~mb_in_ig], mb_don[~mb_in_ig], [c for c, f in zip(mb_chr, mb_in_ig) if not f], mb_pos[~mb_in_ig], mb_cls[~mb_in_ig] == 2, mb_cls[~mb_in_ig] == 1, b_23),
        },
        "MemB_vs_NaiveB_only_WRC_dd": eval_factorial_dd_jackknife(nb_w20, nb_tri, nb_is_mb, nb_cls == 0, nb_cls == 1, nb_don, b_23, "MemB_vs_NaiveB"),
        "NonAID_Controls_neg_ctrl_WRC_CG_vs_CA_b23_sand": eval_block_sandwich_b23(ct_w20, ct_tri, ct_don, ct_chr, ct_pos, ct_cls == 2, ct_cls == 1, b_23),
        "NonAID_Controls_pos_ctrl_VCN_b_odd": {
            "H5a_CG_vs_CT": eval_block_sandwich_b23(vcn_w20, vcn_tri, vcn_don, vcn_chr, vcn_pos, vcn_cls == 0, vcn_cls == 1, b_odd),
            "H5b_CA_vs_CT": eval_block_sandwich_b23(vcn_w20, vcn_tri, vcn_don, vcn_chr, vcn_pos, vcn_cls == 0, vcn_cls == 2, b_odd),
        },
    }

    print(f"[P3E-3 Machado] Complete ({time.time() - t0:.1f}s) | pass={decisions}", flush=True)
    return {
        "runtime_sec": round(time.time() - t0, 2),
        "qc": {**dict(qc), "n_memB_wrc_md10": len(mb_w20), "n_memB_IG_wrc_md10": int(mb_in_ig.sum()), "n_nonAID_ctrl_wrc_md10": len(ct_w20)},
        "confirmatory": {
            "E3a_MemB_IG_WRC_CG_vs_CT": e3a,
            "E3b_MemB_GW_WRC_CG_vs_CA": e3b,
            "E3c_MemB_vs_NonAID_WRC_dd": e3c,
            "family_holm_p": p_holm,
            "family_pass_at_005": decisions,
        },
        "secondary": sec,
    }


# ---------------------------------------------------------------------------
# Synthetic Dry-Run (--dry-run-synth, zero real mutation I/O)
# ---------------------------------------------------------------------------
def run_dry_run_synth(pair_vecs: Dict[Tuple[int, int], np.ndarray], b_odd: np.ndarray) -> int:
    """Verify strand orientation, WRC/TCN windows, CR1, cross-arm jackknife, 50-kb sandwich, and dd."""
    rng = np.random.default_rng(20261206)
    b_23 = pair_vecs[(2, 3)]

    # 1. Minus-strand reverse-complement orientation unit test
    seq = np.zeros(40, dtype=np.uint8)
    seq[18] = 1  # -2 on +strand = C -> +2 on -strand = G(2)
    seq[19] = 3  # -1 on +strand = T -> +1 on -strand = A(0)
    seq[20] = 2  # ref = G (minus-strand C)
    seq[21] = 1  # +1 on +strand = C -> -1 on -strand = G(2)
    seq[22] = 0  # +2 on +strand = A -> -2 on -strand = T(3) -> TGC (WRC!)
    w20, cls6, tri16, ric = extract_oriented_windows(seq, np.array([20]), np.array([2]), np.array([1]))  # G>C == C>G (1)
    assert int(cls6[0]) == 1 and bool(ric[0]) is False
    assert w20[0, OFF_IDX_20[-2]] == 3 and w20[0, OFF_IDX_20[-1]] == 2 and w20[0, OFF_IDX_20[2]] == 2
    assert w20[0, OFF_IDX_20[1]] == 0

    # 2. Smoke-test CR1, cross-arm jackknife, 50-kb sandwich b_23, and factorial dd
    N = 1800
    arr20 = rng.integers(0, 4, size=(N, 20), dtype=np.uint8)
    tri = arr20[:, 9].astype(np.int32) * 4 + arr20[:, 10].astype(np.int32)
    cln = np.array([f"C{i % 18:02d}" for i in range(N)], dtype=object)
    mc = rng.choice([0, 1, 2], size=N, p=[0.4, 0.35, 0.25]).astype(np.int8)

    r_cr1 = eval_cr1_within_cluster(arr20, tri, cln, mc == 0, mc == 1, b_23)
    r_cnd = eval_unclustered_cond(arr20, tri, cln, mc == 0, (mc == 1) | (mc == 2))
    r_ca = eval_cross_arm_jackknife(arr20[mc == 0], tri[mc == 0], cln[mc == 0], arr20[mc == 1], tri[mc == 1], cln[mc == 1], b_23)
    chrs = ["chr1"] * N
    poss = rng.integers(1000, 1_500_000, size=N, dtype=np.int64)
    r_sb = eval_block_sandwich_b23(arr20, tri, cln, chrs, poss, mc == 2, mc == 1, b_23)
    cond = rng.random(N) < 0.5
    r_dd = eval_factorial_dd_jackknife(arr20, tri, cond, mc == 0, mc == 1, cln, b_23, "SYNTH_DD")

    payload = json.dumps({"cr1": r_cr1, "cnd": r_cnd, "ca": r_ca, "sb": r_sb, "dd": r_dd}, allow_nan=False)
    print(f"[DRY-RUN SYNTH PASS] {len(payload)} bytes | K_cr1={r_cr1['K_inf_clusters']} | K_ca={r_ca['K_clusters']} | n_blk={r_sb['n_blocks_50kb']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run-synth", action="store_true", help="Run synthetic smoke test (zero real data).")
    ap.add_argument("--confirm-prereg", action="store_true", help="Execute one-shot pre-registered Track P3-E run.")
    args = ap.parse_args()

    if not args.dry_run_synth and not args.confirm_prereg:
        ap.error("Specify --dry-run-synth or --confirm-prereg.")

    wp_paths.verify_sha256(TEMPLATE_JSON, LOCKED_SHA256[TEMPLATE_JSON])
    pair_vecs, b_odd = load_frozen_templates()

    if args.dry_run_synth:
        return run_dry_run_synth(pair_vecs, b_odd)

    if OUT_JSON.exists():
        raise RuntimeError(f"ONE-SHOT GUARD: {OUT_JSON} already exists; refusing to overwrite confirmatory output.")

    for p, exp_sha in LOCKED_SHA256.items():
        wp_paths.guard_forbidden_tokens(p, FORBIDDEN_TOKENS)
        wp_paths.verify_sha256(p, exp_sha)

    t0 = time.time()
    sac = load_saccer3()
    p3e_1 = run_p3e_1_puzon(sac, pair_vecs)
    p3e_2 = run_p3e_2_taylor(sac, pair_vecs[(2, 3)])
    del sac
    p3e_3 = run_p3e_3_machado(pair_vecs[(2, 3)], b_odd)

    out = {
        "track": "P3-E (Option A)",
        "runtime_sec": round(time.time() - t0, 2),
        "locked_input_sha256": {p.name: s for p, s in LOCKED_SHA256.items()},
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "family_p3e_1_puzon_yeast": p3e_1,
        "family_p3e_2_taylor_yeast_deaminases": p3e_2,
        "family_p3e_3_machado_bcell_aid": p3e_3,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")

    print("\n=== TRACK P3-E CONFIRMATORY SUMMARY ===")
    print("P3E-1 (Puzon 2026 Yeast):  ", json.dumps(p3e_1["confirmatory"]["family_pass_at_005"]))
    print("P3E-2 (Taylor 2013 Yeast): ", json.dumps(p3e_2["confirmatory"]["family_pass_at_005"]))
    print("P3E-3 (Machado 2022 AID):  ", json.dumps(p3e_3["confirmatory"]["family_pass_at_005"]))
    print(f"[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
