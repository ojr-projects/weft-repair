#!/usr/bin/env python3
"""p3a_germline_dnm_hgdp_confirmatory.py — Track P3-A Pre-Registered Confirmatory Runner.

Independently confirms WEFT-Repair Family 2 hypotheses (H4a, H4b, H5a, H5b) on:
  - Family P3A-1: deCODE 2025 Human Trio DNMs (Palsson et al., Nature 2025; GRCh38)
  - Family P3A-2: CEPH 2019 Three-Generation Pedigree DNMs (Sasani et al., eLife 2019; hg19)
  - Family P3A-3: HGDP 929 High-Coverage PCR-Free Genomes chr21 (Bergstrom et al., Science 2020; GRCh38)

STRICT PRE-REGISTRATION & VAULT GUARDS:
  - Uses ONLY the frozen DEV `b_odd` template from results/v01_frozen_dev_sbs2_sbs13_template.json
    (identical construction to v03_val_dev_confirmatory.py).
  - Hard-blocks all burned/unrelated vault files (nonpcawg, 1000g_30x_chr18/20/22).
  - Verifies locked SHA256s on template + all 5 scratch/p3a_germline inputs before confirmatory I/O.
  - Enforces one-shot no-overwrite guard on results/p3a_germline_dnm_hgdp_confirmatory.json.

Modes:
  --dry-run-synth   : Verify full statistical pipeline on synthetic chr21 data (no real data I/O).
  --confirm-prereg  : Execute one-shot confirmatory analysis across P3A-1, P3A-2, and P3A-3.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "3")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "3")
os.environ.setdefault("MKL_NUM_THREADS", "3")

import numpy as np
from scipy.stats import chi2, norm

from weft_repair import inference as wi
from weft_repair import paths as wp_paths
from weft_repair import phys as wp

REPO_ROOT = wp_paths.get_repo_root()
SCRATCH_P3A = wp_paths.get_scratch_dir() / "p3a_germline"
RESULTS_DIR = REPO_ROOT / "results"

TEMPLATE_JSON = RESULTS_DIR / "v01_frozen_dev_sbs2_sbs13_template.json"
DECODE_DNMS = SCRATCH_P3A / "decode2025_dnms.tsv"
DECODE_ONCOS = SCRATCH_P3A / "decode2025_oNCOs.tsv"
CEPH_2G = SCRATCH_P3A / "ceph2019_second_gen.dnms.txt"
CEPH_3G = SCRATCH_P3A / "ceph2019_third_gen.dnms.txt"
HGDP_CHR21_VCF = SCRATCH_P3A / "hgdp_wgs.20190516.full.chr21.vcf.gz"

HG38_FA_GZ = Path(os.environ.get("WEFT_HG38_FA", "/home/oliver/data/weft_shared/hg38.fa.gz"))
HG19_FA_GZ = Path(os.environ.get("WEFT_HG19_FA", str(wp_paths.get_weft_root() / "data/pcawg/hg19.fa.gz")))

OUT_JSON = RESULTS_DIR / "p3a_germline_dnm_hgdp_confirmatory.json"

LOCKED_SHA256 = {
    TEMPLATE_JSON: "9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe",
    DECODE_DNMS: "7c3faef1dd0c5846706fdb2933ff9b5c0c6d85e2fcc7ee85cd0981b00d03a748",
    DECODE_ONCOS: "594c06cb445fd30b620631018144f680de35b1356dce04cc3f3c4e4b8d837d73",
    CEPH_2G: "236aed18bead33181e526fee5d1472b6c48d5cdb0ed251c8ed32876c1c9c71e2",
    CEPH_3G: "7098120f4e770a0491daf6cd8cac7c73024316b1ac6b5cf56858b1e853439bd0",
    HGDP_CHR21_VCF: "6e32c54503b390b18335cd1ee17d52a19ac0a56f4f348a0d23e1de1c42d7ee47",
}

FORBIDDEN_TOKENS = ("nonpcawg", "1000g_30x_chr18", "1000g_30x_chr20", "1000g_30x_chr22")
VALID_CHROMS = {f"chr{i}" for i in range(1, 23)}

OFFSETS_20 = list(range(-10, 0)) + list(range(1, 11))
OFF_IDX_20 = {o: i for i, o in enumerate(OFFSETS_20)}
OFFS_REL = np.array(OFFSETS_20, dtype=np.int64)

LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i
COMP_LUT = np.array([3, 2, 1, 0, 4], dtype=np.uint8)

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


def load_frozen_b_odd() -> np.ndarray:
    """Reproduce exact frozen unit `b_odd` vector from v01_frozen_dev_sbs2_sbs13_template.json."""
    tmpl = json.loads(TEMPLATE_JSON.read_text())["templates"]["(+2,+3)"]
    b_23 = np.array(tmpl["unit_theta_fg_v4"], dtype=np.float64)
    b_23 /= np.linalg.norm(b_23)
    subs = wp.build_named_subspaces()
    P_odd = subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T
    b_odd = P_odd @ b_23
    b_odd /= np.linalg.norm(b_odd)
    return b_odd


def compute_valid51_and_gc51(arr_ch: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Compute 51-bp uppercase repeat-mask validity and GC counts along a chromosome."""
    L = len(arr_ch)
    ok = (arr_ch < 4).astype(np.int32)
    cs_ok = np.empty(L + 1, dtype=np.int32)
    cs_ok[0] = 0
    np.cumsum(ok, out=cs_ok[1:])
    valid51 = np.zeros(L, dtype=bool)
    if L > 2 * GC_HALF + 1:
        valid51[GC_HALF : L - GC_HALF] = (cs_ok[2 * GC_HALF + 1 :] - cs_ok[: -(2 * GC_HALF + 1)]) == (2 * GC_HALF + 1)
    is_gc = ((arr_ch == 1) | (arr_ch == 2)).astype(np.int32)
    cs_gc = np.empty(L + 1, dtype=np.int32)
    cs_gc[0] = 0
    np.cumsum(is_gc, out=cs_gc[1:])
    gc51 = np.zeros(L, dtype=np.int16)
    if L > 2 * GC_HALF + 1:
        gc51[GC_HALF : L - GC_HALF] = (cs_gc[2 * GC_HALF + 1 :] - cs_gc[: -(2 * GC_HALF + 1)]).astype(np.int16)
    return valid51, gc51


def iter_fasta_autosomes(fa_gz: Path, target_chroms: Optional[set] = None):
    """Stream autosomes from a gzipped FASTA one chromosome at a time."""
    wp_paths.guard_forbidden_tokens(fa_gz, FORBIDDEN_TOKENS)
    want = target_chroms if target_chroms is not None else VALID_CHROMS
    proc = subprocess.Popen(["gzip", "-dc", str(fa_gz)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    cur: Optional[str] = None
    chunks: List[bytes] = []
    seen = 0
    for line in proc.stdout:
        if line.startswith(b">"):
            if cur is not None and cur in want:
                yield cur, LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
                seen += 1
                if seen == len(want):
                    cur = None
                    chunks = []
                    break
            hdr = line[1:].split()[0].decode("ascii")
            cur = hdr if hdr in want else None
            chunks = []
            continue
        if cur is not None:
            chunks.append(line.rstrip(b"\r\n"))
    if cur is not None and cur in want and chunks:
        yield cur, LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    try:
        proc.terminate()
    except OSError:
        pass
    proc.wait()


class GermlineFamilyAccumulator:
    """Chromosome-streaming accumulator for H4a, H4b, H5a, H5b, and secondary germline tests."""

    def __init__(
        self,
        name: str,
        b_odd: np.ndarray,
        rng_seed: int,
        max_h4_per_class_per_chrom: Optional[int] = None,
        track_clusters: bool = False,
    ) -> None:
        self.name = name
        self.b_odd = b_odd
        self.rng = np.random.default_rng(rng_seed)
        self.max_h4_per_class_per_chrom = max_h4_per_class_per_chrom
        self.track_clusters = track_clusters

        subs = wp.build_named_subspaces()
        phys_subs = wp.build_biophys_subspaces()
        self.B_phys3 = phys_subs["phys_dG_Roll_Twist_3df"]
        self.B_rce = subs["V4_rc_even_6df"]
        self.B_rco = subs["V4_rc_odd_3df"]

        # H4a (-5,-4) & H4b (-5,-3) accumulators
        self.target_pairs = [(-5, -4), (-5, -3)]
        self.U_h4 = {pr: np.zeros(9, dtype=np.float64) for pr in self.target_pairs}
        self.I_h4 = {pr: np.zeros((9, 9), dtype=np.float64) for pr in self.target_pairs}
        self.Ublk_h4: Dict[Tuple[int, int], Dict[Tuple[str, int], np.ndarray]] = {
            pr: {} for pr in self.target_pairs
        }
        self.n_h4_fg = 0

        # H5 VCN (+2,+3) accumulators: 0=CT, 1=CG, 2=CA
        self.U_h5: Dict[str, np.ndarray] = {"h5a": np.zeros(9), "h5b": np.zeros(9), "sec_cg_ca": np.zeros(9)}
        self.I_h5: Dict[str, np.ndarray] = {"h5a": np.zeros((9, 9)), "h5b": np.zeros((9, 9)), "sec_cg_ca": np.zeros((9, 9))}
        self.Ublk_h5: Dict[str, Dict[Tuple[str, int], np.ndarray]] = {"h5a": {}, "h5b": {}, "sec_cg_ca": {}}
        self.h5_counts = {0: 0, 1: 0, 2: 0}

        # Optional proband/cluster accumulator for (+2,+3) projected onto b_odd
        self.cluster_u: Dict[str, Dict[str, float]] = {"h5a": defaultdict(float), "h5b": defaultdict(float)}
        self.cluster_h: Dict[str, Dict[str, float]] = {"h5a": defaultdict(float), "h5b": defaultdict(float)}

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
        """Process all filtered non-CpG SNVs on a single chromosome."""
        if len(pos_a) == 0:
            return
        L = len(arr_ch)
        self.n_pass_noncpg += int(len(pos_a))

        fg_arr = arr_ch[pos_a[:, None] + OFFS_REL[None, :]]
        fg_arr[rc_a] = COMP_LUT[fg_arr[rc_a, ::-1]]
        tri_fg = fg_arr[:, 9].astype(np.int32) * 4 + fg_arr[:, 10].astype(np.int32)

        # 1. H5a, H5b, & secondary VCN C>G vs C>A on (+2,+3)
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

            if self.track_clusters and cluster_ids is not None and key in ("h5a", "h5b"):
                cl_m = cluster_ids[m]
                uniq_cl, inv_cl = np.unique(cl_m, return_inverse=True)
                flat = ((inv_cl * 16 + tr_m) * 2 + y.astype(np.int64)) * 16 + cell
                tens = np.bincount(flat, minlength=len(uniq_cl) * 512).reshape(len(uniq_cl), 16, 2, 16)
                for ci, cl_name in enumerate(uniq_cl):
                    has_both = np.any((tens[ci, :, 0, :].sum(axis=1) > 0) & (tens[ci, :, 1, :].sum(axis=1) > 0))
                    if not has_both:
                        continue
                    rk = wp.score_and_fisher_2sample(
                        [tens[ci, s, 0].reshape(4, 4) for s in range(16)],
                        [tens[ci, s, 1].reshape(4, 4) for s in range(16)],
                    )
                    self.cluster_u[key][str(cl_name)] += float(self.b_odd @ rk["U"])
                    self.cluster_h[key][str(cl_name)] += float(self.b_odd @ rk["I"] @ self.b_odd)

        _accum_h5("h5a", is_vcn & (cls_a == 0), is_vcn & (cls_a == 1))
        _accum_h5("h5b", is_vcn & (cls_a == 0), is_vcn & (cls_a == 2))
        _accum_h5("sec_cg_ca", is_vcn & (cls_a == 2), is_vcn & (cls_a == 1))

        # 2. H4a (-5,-4) & H4b (-5,-3) with 2:1 local +-500bp exact tri + 50bp GC(+-1) controls
        N_CTRL = 2
        for cid in range(6):
            idxs = np.flatnonzero(cls_a == cid)
            if len(idxs) == 0:
                continue
            if self.max_h4_per_class_per_chrom is not None and len(idxs) > self.max_h4_per_class_per_chrom:
                idxs = np.sort(self.rng.choice(idxs, size=self.max_h4_per_class_per_chrom, replace=False))
            pyr_b = 1 if cid < 3 else 3
            rc_b = 3 - pyr_b
            ch_fg, ch_bg, ch_pos_f, ch_pos_b = [], [], [], []
            for idx_i in idxs:
                pos0 = int(pos_a[idx_i])
                if pos0 < HALF_WIN + GC_HALF or pos0 >= L - HALF_WIN - GC_HALF:
                    continue
                l_b = int(fg_arr[idx_i, 9])
                r_b = int(fg_arr[idx_i, 10])
                gc_t = int(gc51[pos0])
                cpos = pos0 + CAND_OFFSETS
                cmask = valid51[cpos] & (np.abs(gc51[cpos] - gc_t) <= 1)
                cpos = cpos[cmask]
                if len(cpos) < N_CTRL:
                    continue
                cb0 = arr_ch[cpos]
                m_fwd = (cb0 == pyr_b) & (arr_ch[cpos - 1] == l_b) & (arr_ch[cpos + 1] == r_b)
                m_rc = (cb0 == rc_b) & (arr_ch[cpos + 1] == (3 - l_b)) & (arr_ch[cpos - 1] == (3 - r_b))
                gf, gr = cpos[m_fwd], cpos[m_rc]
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
        """Compute final sandwich + conditional statistics and optional Holm-Bonferroni decisions."""

        def _summarize_h4(pr: Tuple[int, int]) -> dict:
            U = self.U_h4[pr]
            I = 0.5 * (self.I_h4[pr] + self.I_h4[pr].T)
            blk_rows = list(self.Ublk_h4[pr].values())
            if not blk_rows:
                return {
                    "pair": list(pr),
                    "n_fg_matched": int(self.n_h4_fg),
                    "n_blocks_50kb": 0,
                    "T9_sand": 0.0,
                    "p_T9_sand": 1.0,
                    "T_dG_Roll_Twist_3df_sand": 0.0,
                    "p_dG_Roll_Twist_3df_sand": 1.0,
                    "T_cond_RC_even_given_odd": 0.0,
                    "T_cond_RC_odd_given_even": 0.0,
                    "rc_even_dominates": False,
                }
            U_blk = np.vstack(blk_rows)
            # Align U_tot with accumulated U (exact equality since all strata contribute to U_blk)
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
                    "n_a": int(n_a),
                    "n_b": int(n_b),
                    "n_blocks_50kb": len(blk_rows),
                    "alpha_odd_cond_rc_even6": 0.0,
                    "se_sand": float("inf"),
                    "Z_odd_cond_rc_even6_sand": 0.0,
                    "p_2s_sand": 1.0,
                }
            U_blk = np.vstack(blk_rows)
            res = wi.block_sandwich_conditional_z(U_blk, self.I_h5[key], self.b_odd, self.B_rce, U_tot=self.U_h5[key])
            return {
                "n_a": int(n_a),
                "n_b": int(n_b),
                "n_blocks_50kb": len(blk_rows),
                "alpha_odd_cond_rc_even6": round(float(res["alpha"]), 4),
                "se_sand": round(float(res["se_sand"]), 4),
                "Z_odd_cond_rc_even6_sand": round(float(res["Z_sand"]), 2),
                "p_2s_sand": float(f"{res['p_2s_sand']:.3e}"),
            }

        h4a = _summarize_h4((-5, -4))
        h4b = _summarize_h4((-5, -3))
        h5a = _summarize_h5("h5a", self.h5_counts[0], self.h5_counts[1])
        h5b = _summarize_h5("h5b", self.h5_counts[0], self.h5_counts[2])
        h5_sec = _summarize_h5("sec_cg_ca", self.h5_counts[2], self.h5_counts[1])

        out: Dict[str, object] = {
            "cohort": self.name,
            "n_pass_noncpg_snvs": self.n_pass_noncpg,
            "H4a_m5m4_biophys": h4a,
            "H4b_m5m3_palindromic": h4b,
            "H5a_VCN_CG_vs_CT": h5a,
            "H5b_VCN_CA_vs_CT": h5b,
            "H5_secondary_VCN_CG_vs_CA": h5_sec,
        }

        if self.track_clusters:
            cr1_out = {}
            for key in ("h5a", "h5b"):
                cls_names = sorted(self.cluster_u[key].keys())
                if cls_names:
                    u_arr = np.array([self.cluster_u[key][k] for k in cls_names], dtype=np.float64)
                    h_arr = np.array([self.cluster_h[key][k] for k in cls_names], dtype=np.float64)
                    cr1_out[key] = wi.cr1_cluster_1df(u_arr, h_arr)
                else:
                    cr1_out[key] = wi.cr1_cluster_1df(np.array([]), np.array([]))
            out["proband_cluster_cr1"] = cr1_out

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


class H5OnlyAccumulator:
    """Lightweight streaming accumulator for (+2,+3) VCN H5a/H5b & pooled-transversion sensitivity checks."""

    def __init__(self, name: str, b_odd: np.ndarray) -> None:
        self.name = name
        self.b_odd = b_odd
        self.B_rce = wp.build_named_subspaces()["V4_rc_even_6df"]
        self.keys = ("h5a", "h5b", "tv_vs_ct", "cg_vs_ca")
        self.U = {k: np.zeros(9, dtype=np.float64) for k in self.keys}
        self.I = {k: np.zeros((9, 9), dtype=np.float64) for k in self.keys}
        self.Ublk: Dict[str, Dict[Tuple[str, int], np.ndarray]] = {k: {} for k in self.keys}
        self.counts = {0: 0, 1: 0, 2: 0}
        self.n_pass_noncpg = 0

    def add_chromosome(
        self,
        chrom: str,
        arr_ch: np.ndarray,
        pos_a: np.ndarray,
        cls_a: np.ndarray,
        rc_a: np.ndarray,
    ) -> None:
        if len(pos_a) == 0:
            return
        self.n_pass_noncpg += int(len(pos_a))
        fg_arr = arr_ch[pos_a[:, None] + OFFS_REL[None, :]]
        fg_arr[rc_a] = COMP_LUT[fg_arr[rc_a, ::-1]]
        tri_fg = fg_arr[:, 9].astype(np.int32) * 4 + fg_arr[:, 10].astype(np.int32)
        is_vcn = fg_arr[:, 9] != 3
        i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
        for c_id in (0, 1, 2):
            self.counts[c_id] += int(np.sum(is_vcn & (cls_a == c_id)))

        def _accum(key: str, m_a: np.ndarray, m_b: np.ndarray) -> None:
            m = m_a | m_b
            if not np.any(m):
                return
            y = m_b[m].astype(np.int8)
            a_m = fg_arr[m]
            tr_m = tri_fg[m]
            p_m = pos_a[m]
            t0_t, t1_t = wp.build_stratified_2sample_tables(a_m, y, tr_m, i2, i3)
            res = wp.score_and_fisher_2sample(t0_t, t1_t)
            self.U[key] += res["U"]
            self.I[key] += res["I"]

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
            blk_dict = self.Ublk[key]
            for bi, b_id in enumerate(uniq_b):
                k_b = (chrom, int(b_id))
                if k_b in blk_dict:
                    blk_dict[k_b] += U_blk[bi]
                else:
                    blk_dict[k_b] = U_blk[bi].copy()

        _accum("h5a", is_vcn & (cls_a == 0), is_vcn & (cls_a == 1))
        _accum("h5b", is_vcn & (cls_a == 0), is_vcn & (cls_a == 2))
        _accum("tv_vs_ct", is_vcn & (cls_a == 0), is_vcn & ((cls_a == 1) | (cls_a == 2)))
        _accum("cg_vs_ca", is_vcn & (cls_a == 2), is_vcn & (cls_a == 1))

    def finalize(self) -> dict:
        pairs = {
            "h5a": (self.counts[0], self.counts[1]),
            "h5b": (self.counts[0], self.counts[2]),
            "tv_vs_ct": (self.counts[0], self.counts[1] + self.counts[2]),
            "cg_vs_ca": (self.counts[2], self.counts[1]),
        }
        out: Dict[str, object] = {"cohort": self.name, "n_pass_noncpg_snvs": self.n_pass_noncpg}
        for key, (na, nb) in pairs.items():
            blk_rows = list(self.Ublk[key].values())
            if not blk_rows or na == 0 or nb == 0:
                out[key] = {
                    "n_a": int(na),
                    "n_b": int(nb),
                    "n_blocks_50kb": len(blk_rows),
                    "alpha_odd_cond_rc_even6": 0.0,
                    "se_sand": float("inf"),
                    "Z_odd_cond_rc_even6_sand": 0.0,
                    "p_2s_sand": 1.0,
                }
            else:
                U_blk = np.vstack(blk_rows)
                res = wi.block_sandwich_conditional_z(U_blk, self.I[key], self.b_odd, self.B_rce, U_tot=self.U[key])
                out[key] = {
                    "n_a": int(na),
                    "n_b": int(nb),
                    "n_blocks_50kb": len(blk_rows),
                    "alpha_odd_cond_rc_even6": round(float(res["alpha"]), 4),
                    "se_sand": round(float(res["se_sand"]), 4),
                    "Z_odd_cond_rc_even6_sand": round(float(res["Z_sand"]), 2),
                    "p_2s_sand": float(f"{res['p_2s_sand']:.3e}"),
                }
        return out


def _apply_proband_min_dist_filter(records_by_chrom: Dict[str, list], min_dist: int = 10) -> Tuple[Dict[str, list], int]:
    """Apply same-proband min_dist >= 10 bp filter across chromosomes (matching v04 convention)."""
    by_pc: Dict[Tuple[str, str], List[Tuple[int, int]]] = defaultdict(list)
    total_before = 0
    kept_before_dedup: Dict[str, list] = {}
    for ch, recs in records_by_chrom.items():
        total_before += len(recs)
        for idx, r in enumerate(recs):
            by_pc[(r[3], ch)].append((r[0], idx))  # (pos0, idx), r[3] = proband_id

    drop_mask: Dict[str, np.ndarray] = {ch: np.zeros(len(recs), dtype=bool) for ch, recs in records_by_chrom.items()}
    for (pid, ch), items in by_pc.items():
        if len(items) < 2:
            continue
        items.sort(key=lambda x: x[0])
        for j in range(len(items) - 1):
            if items[j + 1][0] - items[j][0] < min_dist:
                drop_mask[ch][items[j][1]] = True
                drop_mask[ch][items[j + 1][1]] = True

    n_dropped = 0
    for ch, recs in records_by_chrom.items():
        dm = drop_mask[ch]
        n_dropped += int(np.sum(dm))
        kept_before_dedup[ch] = [r for i, r in enumerate(recs) if not dm[i]]
    return kept_before_dedup, n_dropped


def _filter_chrom_snvs(
    arr_ch: np.ndarray,
    valid51: np.ndarray,
    recs: Sequence[tuple],
    qc: Dict[str, int],
    *,
    dedup: bool = True,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Validate Ref == FASTA, 51-bp repeat-mask, non-CpG, and optional (pos0, cid) deduplication.
    Each record tuple is (pos0, ref, alt, proband_id, origin_str, extra_flag).
    """
    L = len(arr_ch)
    pos_list, cls_list, rc_list, pid_list, orig_list, extra_list = [], [], [], [], [], []
    seen = set()
    for pos0, ref, alt, pid, orig, extra in recs:
        if pos0 < HALF_WIN + GC_HALF or pos0 >= L - HALF_WIN - GC_HALF:
            qc["n_boundary_skip"] += 1
            continue
        b0 = int(arr_ch[pos0])
        if b0 >= 4:
            qc["n_repeat_masked_skip"] += 1
            continue
        if "ACGT"[b0] != ref:
            qc["n_ref_mismatch"] += 1
            continue
        qc["n_ref_ok"] += 1
        if not valid51[pos0]:
            qc["n_repeat_masked_skip"] += 1
            continue
        rec = RAW_TO_PYR.get((ref, alt))
        if rec is None:
            continue
        cid, rcf = rec
        # Exclude true CpG for C-mutations
        if cid < 3:
            p1_b = int(3 - arr_ch[pos0 - 1]) if rcf else int(arr_ch[pos0 + 1])
            if p1_b == 2:
                qc["n_cpg_excluded"] += 1
                continue
        if dedup:
            skey = (pos0, cid)
            if skey in seen:
                qc["n_dup_site_skip"] += 1
                continue
            seen.add(skey)
        pos_list.append(pos0)
        cls_list.append(cid)
        rc_list.append(rcf)
        pid_list.append(pid)
        orig_list.append(orig)
        extra_list.append(extra)
    return (
        np.array(pos_list, dtype=np.int64),
        np.array(cls_list, dtype=np.int8),
        np.array(rc_list, dtype=bool),
        np.array(pid_list, dtype=object),
        np.array(orig_list, dtype=object),
        np.array(extra_list, dtype=bool),
    )


def _check_ref_rate(qc: Dict[str, int], label: str) -> None:
    tot = qc["n_ref_ok"] + qc["n_ref_mismatch"]
    rate = qc["n_ref_mismatch"] / max(1, tot)
    if tot == 0 or rate > 0.02:
        raise RuntimeError(
            f"REFERENCE MISMATCH GATE FAILED for {label}: ok={qc['n_ref_ok']}, mismatch={qc['n_ref_mismatch']} (rate={rate:.4%})"
        )


def _load_merged_oncos(pad: int = 5000) -> Dict[str, Tuple[np.ndarray, np.ndarray]]:
    """Load decode2025_oNCOs.tsv and return sorted merged [start, end] 0-based padded intervals per chrom."""
    raw: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    with DECODE_ONCOS.open("r", encoding="utf-8") as f:
        hdr = None
        for line in f:
            if line.startswith("#"):
                continue
            ps = line.rstrip("\r\n").split("\t")
            if hdr is None:
                hdr = {col: idx for idx, col in enumerate(ps)}
                continue
            ch = ps[hdr["Chr"]]
            if ch not in VALID_CHROMS:
                continue
            b0 = max(0, int(ps[hdr["Begin"]]) - 1 - pad)
            e0 = int(ps[hdr["End"]]) + pad
            raw[ch].append((b0, e0))
    merged: Dict[str, Tuple[np.ndarray, np.ndarray]] = {}
    for ch, ivs in raw.items():
        ivs.sort()
        m_s: List[int] = []
        m_e: List[int] = []
        for s, e in ivs:
            if not m_s or s > m_e[-1]:
                m_s.append(s)
                m_e.append(e)
            elif e > m_e[-1]:
                m_e[-1] = e
        merged[ch] = (np.array(m_s, dtype=np.int64), np.array(m_e, dtype=np.int64))
    return merged


def _positions_in_intervals(pos_a: np.ndarray, iv_pair: Optional[Tuple[np.ndarray, np.ndarray]]) -> np.ndarray:
    if iv_pair is None or len(pos_a) == 0:
        return np.zeros(len(pos_a), dtype=bool)
    starts, ends = iv_pair
    idx = np.searchsorted(starts, pos_a, side="right") - 1
    ok = idx >= 0
    out = np.zeros(len(pos_a), dtype=bool)
    out[ok] = pos_a[ok] <= ends[idx[ok]]
    return out


def _run_parent_dd(
    b_odd: np.ndarray,
    arr_list: List[np.ndarray],
    cond_list: List[np.ndarray],
    cls_list: List[np.ndarray],
    tri_list: List[np.ndarray],
) -> dict:
    """Direct 2x2 factorial dd (mother=1 vs father=0) x (transversion=1 vs C>T=0) on VCN (+2,+3)."""
    if not arr_list:
        return {"error": "empty"}
    arr_all = np.vstack(arr_list)
    cond_all = np.concatenate(cond_list)
    cls_all = np.concatenate(cls_list)
    tri_all = np.concatenate(tri_list)
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
    subs = wp.build_named_subspaces()
    B_odd_3 = subs["V4_rc_odd_3df"]

    out = {}
    for label, tv_code in (("CG_vs_CT", 1), ("CA_vs_CT", 2)):
        m = (cls_all == 0) | (cls_all == tv_code)
        if not np.any(m):
            out[label] = {"n_total": 0}
            continue
        grp = (cls_all[m] == tv_code).astype(np.int64)
        cnd = cond_all[m].astype(np.int64)
        a_m = arr_all[m]
        tr_m = tri_all[m].astype(np.int64)
        t00, t01, t10, t11 = wp.build_stratified_factorial_tables(a_m, cnd, grp, tr_m, i2, i3)
        dd = wp.score_and_fisher_factorial_dd(t00, t01, t10, t11)
        U, I_mat = dd["U"], dd["I"]
        c_odd = wp.conditional_subspace_test(U, I_mat, B_odd_3)
        p_bodd = wp.project_subspace_test(U, I_mat, b_odd)
        out[label] = {
            "counts_fatherCT_fatherTV_motherCT_motherTV": [int(x) for x in dd["counts_00_01_10_11"]],
            "T9_dd": round(float(dd["T9_score"]), 2),
            "p_T9_dd": float(f"{dd['p_T9']:.3e}"),
            "T_cond_RC_odd_3df_given_even": round(float(c_odd["T"]), 2),
            "p_cond_RC_odd_3df": float(f"{c_odd['p']:.3e}"),
            "Z_dd_frozen_b_odd": round(float(p_bodd["Z"]), 2),
            "p_2s_dd_frozen_b_odd": float(f"{2.0 * norm.sf(abs(float(p_bodd['Z']))):.3e}") if math.isfinite(p_bodd["Z"]) else 1.0,
        }
    return out


def run_decode_and_hgdp_on_hg38(b_odd: np.ndarray) -> Tuple[dict, dict]:
    """Stream hg38.fa.gz once to evaluate Family P3A-1 (deCODE 2025) and Family P3A-3 (HGDP 929 chr21)."""
    t0 = time.time()
    wp_paths.guard_forbidden_tokens(HG38_FA_GZ, FORBIDDEN_TOKENS)

    # 1. Load deCODE 2025 DNMs & oNCOs
    decode_raw_by_ch: Dict[str, list] = defaultdict(list)
    n_decode_raw_rows = 0
    with DECODE_DNMS.open("r", encoding="utf-8") as f:
        hdr = None
        for line in f:
            if line.startswith("#"):
                continue
            ps = line.rstrip("\r\n").split("\t")
            if hdr is None:
                hdr = {col: idx for idx, col in enumerate(ps)}
                continue
            n_decode_raw_rows += 1
            ch = ps[hdr["Chr"]]
            if ch not in VALID_CHROMS:
                continue
            ref, alt = ps[hdr["Ref"]].upper(), ps[hdr["Alt"]].upper()
            if (ref, alt) not in RAW_TO_PYR:
                continue
            pos0 = int(ps[hdr["pos"]]) - 1
            pid = ps[hdr["pid"]]
            orig = ps[hdr["mut_orig"]].strip().lower()
            decode_raw_by_ch[ch].append((pos0, ref, alt, pid, orig, False))

    decode_kept_by_ch, n_decode_mindist_dropped = _apply_proband_min_dist_filter(decode_raw_by_ch, min_dist=10)
    onco_ivs = _load_merged_oncos(pad=5000)

    # 2. Stream HGDP chr21 (using gzip -dc | cut -f1-8 in C to bypass 929 genotype columns!)
    hgdp_by_ch: Dict[str, list] = defaultdict(list)
    n_hgdp_pass_biallelic = 0
    p_gz = subprocess.Popen(["gzip", "-dc", str(HGDP_CHR21_VCF)], stdout=subprocess.PIPE)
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
        if (ref, alt) not in RAW_TO_PYR:
            continue
        ac_val = -1
        an_val = -1
        for part in ps[7].split(";"):
            if part.startswith("AC="):
                s_ac = part[3:]
                if "," not in s_ac:
                    ac_val = int(s_ac)
            elif part.startswith("AN="):
                an_val = int(part[3:])
        if ac_val < 1 or an_val <= 0:
            continue
        n_hgdp_pass_biallelic += 1
        pos0 = int(ps[1]) - 1
        # Store ac_val in orig slot, an_val in pid slot (not used as cluster here)
        hgdp_by_ch[ch].append((pos0, ref, alt, str(an_val), str(ac_val), ac_val == 1))
    p_cut.wait()
    p_gz.wait()
    print(f"[P3A hg38 inputs] deCODE raw={n_decode_raw_rows:,} (min_dist dropped={n_decode_mindist_dropped:,}); HGDP chr21 PASS={n_hgdp_pass_biallelic:,} ({time.time()-t0:.1f}s)", flush=True)

    # 3. Accumulators
    acc_dec = GermlineFamilyAccumulator("deCODE_2025_DNM", b_odd, rng_seed=2026120601, max_h4_per_class_per_chrom=None, track_clusters=True)
    acc_dec_mat = GermlineFamilyAccumulator("deCODE_2025_maternal", b_odd, rng_seed=2026120611, max_h4_per_class_per_chrom=None)
    acc_dec_pat = GermlineFamilyAccumulator("deCODE_2025_paternal", b_odd, rng_seed=2026120612, max_h4_per_class_per_chrom=None)
    acc_dec_no10 = H5OnlyAccumulator("deCODE_2025_no10bp_filter", b_odd)
    acc_dec_onco = H5OnlyAccumulator("deCODE_2025_oNCO_5kb", b_odd)
    acc_dec_non_onco = H5OnlyAccumulator("deCODE_2025_non_oNCO", b_odd)

    dd_arrs, dd_conds, dd_clss, dd_tris = [], [], [], []

    acc_hgdp = GermlineFamilyAccumulator("HGDP_929_chr21", b_odd, rng_seed=2026120603, max_h4_per_class_per_chrom=40_000)
    acc_hgdp_sing = GermlineFamilyAccumulator("HGDP_929_chr21_singleton_AC1", b_odd, rng_seed=2026120631, max_h4_per_class_per_chrom=40_000)
    acc_hgdp_comm = GermlineFamilyAccumulator("HGDP_929_chr21_common_AFge005", b_odd, rng_seed=2026120632, max_h4_per_class_per_chrom=40_000)

    qc_dec = defaultdict(int)
    qc_dec_no10 = defaultdict(int)
    qc_hgdp = defaultdict(int)

    for chrom, arr_ch in iter_fasta_autosomes(HG38_FA_GZ, target_chroms=VALID_CHROMS):
        valid51, gc51 = compute_valid51_and_gc51(arr_ch)

        # deCODE primary & secondary splits
        if chrom in decode_kept_by_ch:
            pos_a, cls_a, rc_a, pid_a, orig_a, _ = _filter_chrom_snvs(arr_ch, valid51, decode_kept_by_ch[chrom], qc_dec, dedup=True)
            acc_dec.add_chromosome(chrom, arr_ch, valid51, gc51, pos_a, cls_a, rc_a, cluster_ids=pid_a)

            m_mat = orig_a == "mother"
            m_pat = orig_a == "father"
            if np.any(m_mat):
                acc_dec_mat.add_chromosome(chrom, arr_ch, valid51, gc51, pos_a[m_mat], cls_a[m_mat], rc_a[m_mat])
            if np.any(m_pat):
                acc_dec_pat.add_chromosome(chrom, arr_ch, valid51, gc51, pos_a[m_pat], cls_a[m_pat], rc_a[m_pat])

            m_phased = m_mat | m_pat
            if np.any(m_phased):
                fg_p = arr_ch[pos_a[m_phased, None] + OFFS_REL[None, :]]
                fg_p[rc_a[m_phased]] = COMP_LUT[fg_p[rc_a[m_phased], ::-1]]
                vcn_p = fg_p[:, 9] != 3
                if np.any(vcn_p):
                    dd_arrs.append(fg_p[vcn_p])
                    dd_conds.append(m_mat[m_phased][vcn_p].astype(np.int8))
                    dd_clss.append(cls_a[m_phased][vcn_p])
                    dd_tris.append(fg_p[vcn_p, 9].astype(np.int32) * 4 + fg_p[vcn_p, 10].astype(np.int32))

            in_onco = _positions_in_intervals(pos_a, onco_ivs.get(chrom))
            if np.any(in_onco):
                acc_dec_onco.add_chromosome(chrom, arr_ch, pos_a[in_onco], cls_a[in_onco], rc_a[in_onco])
            if np.any(~in_onco):
                acc_dec_non_onco.add_chromosome(chrom, arr_ch, pos_a[~in_onco], cls_a[~in_onco], rc_a[~in_onco])

        if chrom in decode_raw_by_ch:
            pos_n10, cls_n10, rc_n10, _, _, _ = _filter_chrom_snvs(arr_ch, valid51, decode_raw_by_ch[chrom], qc_dec_no10, dedup=True)
            acc_dec_no10.add_chromosome(chrom, arr_ch, pos_n10, cls_n10, rc_n10)

        # HGDP chr21
        if chrom == "chr21" and "chr21" in hgdp_by_ch:
            recs_h = hgdp_by_ch["chr21"]
            pos_h, cls_h, rc_h, an_s, ac_s, is_sing = _filter_chrom_snvs(arr_ch, valid51, recs_h, qc_hgdp, dedup=True)
            acc_hgdp.add_chromosome(chrom, arr_ch, valid51, gc51, pos_h, cls_h, rc_h)
            if np.any(is_sing):
                acc_hgdp_sing.add_chromosome(chrom, arr_ch, valid51, gc51, pos_h[is_sing], cls_h[is_sing], rc_h[is_sing])
            ac_arr = np.array([int(x) for x in ac_s], dtype=np.float64)
            an_arr = np.array([int(x) for x in an_s], dtype=np.float64)
            is_comm = (ac_arr / np.maximum(an_arr, 1.0)) >= 0.05
            if np.any(is_comm):
                acc_hgdp_comm.add_chromosome(chrom, arr_ch, valid51, gc51, pos_h[is_comm], cls_h[is_comm], rc_h[is_comm])

    _check_ref_rate(qc_dec, "deCODE_2025")
    _check_ref_rate(qc_hgdp, "HGDP_929_chr21")

    fam1 = acc_dec.finalize(run_holm=True)
    fam1["qc_counts"] = {
        "n_raw_rows": n_decode_raw_rows,
        "n_dropped_proband_mindist_lt10": n_decode_mindist_dropped,
        **{k: int(v) for k, v in qc_dec.items()},
    }
    fam1["secondary"] = {
        "maternal": acc_dec_mat.finalize(run_holm=False),
        "paternal": acc_dec_pat.finalize(run_holm=False),
        "mother_vs_father_dd_vcn_2_3": _run_parent_dd(b_odd, dd_arrs, dd_conds, dd_clss, dd_tris),
        "no_10bp_filter": acc_dec_no10.finalize(),
        "onco_proximal_5kb": acc_dec_onco.finalize(),
        "non_onco": acc_dec_non_onco.finalize(),
    }

    fam3 = acc_hgdp.finalize(run_holm=True)
    fam3["qc_counts"] = {
        "n_pass_biallelic_chr21": n_hgdp_pass_biallelic,
        **{k: int(v) for k, v in qc_hgdp.items()},
    }
    fam3["secondary"] = {
        "singleton_AC1": acc_hgdp_sing.finalize(run_holm=False),
        "common_AFge005": acc_hgdp_comm.finalize(run_holm=False),
    }
    print(f"[P3A hg38 done] ({time.time()-t0:.1f}s)", flush=True)
    return fam1, fam3


def run_ceph_on_hg19(b_odd: np.ndarray) -> dict:
    """Stream hg19.fa.gz once to evaluate Family P3A-2 (CEPH 2019 3-generation DNMs)."""
    t0 = time.time()
    wp_paths.guard_forbidden_tokens(HG19_FA_GZ, FORBIDDEN_TOKENS)

    seen_sample_dnm = set()
    counts_src = {"second_gen_rows": 0, "third_gen_rows": 0, "cross_file_overlap": 0}
    raw_by_ch: Dict[str, list] = defaultdict(list)

    for src_name, path in (("second_gen_rows", CEPH_2G), ("third_gen_rows", CEPH_3G)):
        with path.open("r", encoding="utf-8") as f:
            hdr = None
            for line in f:
                ps = line.rstrip("\r\n").split("\t")
                if hdr is None:
                    hdr = {col: idx for idx, col in enumerate(ps)}
                    continue
                counts_src[src_name] += 1
                ch_raw = ps[hdr["chrom"]]
                ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
                if ch not in VALID_CHROMS:
                    continue
                ref, alt = ps[hdr["ref"]].upper(), ps[hdr["alt"]].upper()
                if (ref, alt) not in RAW_TO_PYR:
                    continue
                pos0 = int(ps[hdr["start"]])
                sid = ps[hdr["new_sample_id"]]
                phase = ps[hdr["phase"]].strip().lower()
                skey = (ch, pos0, ref, alt, sid)
                if skey in seen_sample_dnm:
                    counts_src["cross_file_overlap"] += 1
                    continue
                seen_sample_dnm.add(skey)
                raw_by_ch[ch].append((pos0, ref, alt, sid, phase, False))

    kept_by_ch, n_mindist_dropped = _apply_proband_min_dist_filter(raw_by_ch, min_dist=10)

    acc_ceph = GermlineFamilyAccumulator("CEPH_2019_DNM", b_odd, rng_seed=2026120602, max_h4_per_class_per_chrom=None, track_clusters=True)
    acc_mat = GermlineFamilyAccumulator("CEPH_2019_maternal", b_odd, rng_seed=2026120621, max_h4_per_class_per_chrom=None)
    acc_pat = GermlineFamilyAccumulator("CEPH_2019_paternal", b_odd, rng_seed=2026120622, max_h4_per_class_per_chrom=None)
    acc_tv = H5OnlyAccumulator("CEPH_2019_h5_and_pooled_tv", b_odd)
    qc_ceph = defaultdict(int)

    for chrom, arr_ch in iter_fasta_autosomes(HG19_FA_GZ, target_chroms=VALID_CHROMS):
        if chrom not in kept_by_ch:
            continue
        valid51, gc51 = compute_valid51_and_gc51(arr_ch)
        pos_a, cls_a, rc_a, pid_a, phase_a, _ = _filter_chrom_snvs(arr_ch, valid51, kept_by_ch[chrom], qc_ceph, dedup=True)
        acc_ceph.add_chromosome(chrom, arr_ch, valid51, gc51, pos_a, cls_a, rc_a, cluster_ids=pid_a)
        acc_tv.add_chromosome(chrom, arr_ch, pos_a, cls_a, rc_a)
        m_mat = phase_a == "maternal"
        m_pat = phase_a == "paternal"
        if np.any(m_mat):
            acc_mat.add_chromosome(chrom, arr_ch, valid51, gc51, pos_a[m_mat], cls_a[m_mat], rc_a[m_mat])
        if np.any(m_pat):
            acc_pat.add_chromosome(chrom, arr_ch, valid51, gc51, pos_a[m_pat], cls_a[m_pat], rc_a[m_pat])

    _check_ref_rate(qc_ceph, "CEPH_2019")
    fam2 = acc_ceph.finalize(run_holm=True)
    fam2["qc_counts"] = {
        **counts_src,
        "n_dropped_sample_mindist_lt10": n_mindist_dropped,
        **{k: int(v) for k, v in qc_ceph.items()},
    }
    fam2["secondary"] = {
        "pooled_transversion_vcn": acc_tv.finalize(),
        "maternal": acc_mat.finalize(run_holm=False),
        "paternal": acc_pat.finalize(run_holm=False),
    }
    print(f"[P3A CEPH hg19 done] ({time.time()-t0:.1f}s)", flush=True)
    return fam2


def run_dry_run_synth(b_odd: np.ndarray) -> int:
    """Smoke-test exact accumulator & statistical paths on tiny synthetic chromosome (zero real data I/O)."""
    rng = np.random.default_rng(20261206)
    L = 100_000
    arr_ch = rng.integers(0, 4, size=L, dtype=np.uint8)
    valid51, gc51 = compute_valid51_and_gc51(arr_ch)
    pos_a = np.sort(rng.choice(np.arange(HALF_WIN + GC_HALF, L - HALF_WIN - GC_HALF), size=1800, replace=False))
    cls_a = rng.integers(0, 6, size=len(pos_a), dtype=np.int8)
    rc_a = rng.integers(0, 2, size=len(pos_a), dtype=bool)
    pids = np.array([f"P{i % 25}" for i in range(len(pos_a))], dtype=object)

    acc = GermlineFamilyAccumulator("SYNTH_DRYRUN", b_odd, rng_seed=1, max_h4_per_class_per_chrom=None, track_clusters=True)
    acc.add_chromosome("chr21", arr_ch, valid51, gc51, pos_a, cls_a, rc_a, cluster_ids=pids)
    res = acc.finalize(run_holm=True)

    acc_h5 = H5OnlyAccumulator("SYNTH_H5", b_odd)
    acc_h5.add_chromosome("chr21", arr_ch, pos_a, cls_a, rc_a)
    res_h5 = acc_h5.finalize()

    assert res["n_pass_noncpg_snvs"] == 1800
    assert set(res["family_pass_at_005"].keys()) == {"H4a", "H4b", "H5a", "H5b"}
    assert "proband_cluster_cr1" in res
    assert "tv_vs_ct" in res_h5
    # Ensure JSON serializable with zero NaNs
    s = json.dumps({"synth": res, "synth_h5": res_h5}, allow_nan=False)
    print(f"[DRY-RUN SYNTH PASS] serialized {len(s)} bytes; decisions={res['family_pass_at_005']}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry-run-synth", action="store_true", help="Run synthetic pipeline smoke test (zero real data).")
    ap.add_argument("--confirm-prereg", action="store_true", help="Execute one-shot pre-registered P3-A confirmatory run.")
    args = ap.parse_args()

    if not args.dry_run_synth and not args.confirm_prereg:
        ap.error("Specify --dry-run-synth or --confirm-prereg.")

    wp_paths.verify_sha256(TEMPLATE_JSON, LOCKED_SHA256[TEMPLATE_JSON])
    b_odd = load_frozen_b_odd()

    if args.dry_run_synth:
        return run_dry_run_synth(b_odd)

    if OUT_JSON.exists():
        raise RuntimeError(f"ONE-SHOT GUARD: {OUT_JSON} already exists; refusing to overwrite confirmatory output.")

    for p, exp_sha in LOCKED_SHA256.items():
        wp_paths.guard_forbidden_tokens(p, FORBIDDEN_TOKENS)
        wp_paths.verify_sha256(p, exp_sha)

    t0 = time.time()
    fam1, fam3 = run_decode_and_hgdp_on_hg38(b_odd)
    fam2 = run_ceph_on_hg19(b_odd)

    out = {
        "track": "P3-A",
        "runtime_sec": round(time.time() - t0, 2),
        "locked_input_sha256": {p.name: s for p, s in LOCKED_SHA256.items()},
        "script_sha256": wp_paths.verify_sha256(Path(__file__), hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),
        "family_p3a_1_decode_2025": fam1,
        "family_p3a_2_ceph_2019": fam2,
        "family_p3a_3_hgdp_929_chr21": fam3,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2) + "\n")

    print("\n=== TRACK P3-A CONFIRMATORY SUMMARY ===")
    print("P3A-1 (deCODE 2025):", json.dumps(fam1["family_pass_at_005"]), "| Holm p:", fam1["family_holm_p"])
    print("P3A-2 (CEPH 2019):  ", json.dumps(fam2["family_pass_at_005"]), "| Holm p:", fam2["family_holm_p"])
    print("P3A-3 (HGDP chr21): ", json.dumps(fam3["family_pass_at_005"]), "| Holm p:", fam3["family_holm_p"])
    print(f"[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
