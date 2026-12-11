#!/usr/bin/env python3
"""One-command reproducible (+2,+3) RC-odd germline projection verifier.

Computes 50-kb block-sandwich conditional Z statistics (``Z_odd | RC-even6``)
for non-CpG germline ``VCN`` transversion-versus-transition contrasts (``C>G`` vs
``C>T``, ``C>A`` vs ``C>T``, and negative control ``C>G`` vs ``C>A``) projected onto
the frozen ``(+2,+3)`` RC-odd unit vector from ``results/v01_frozen_dev_sbs2_sbs13_template.json``.

Usage:
  # Fast zero-dependency synthetic verification (~0.2 s)
  python examples/run_germline_projection.py --synthetic-demo

  # Exact reproduction of 1000 Genomes chr20 (matches H5a=+7.05, H5b=+6.95, CGvsCA=+0.27)
  python examples/run_germline_projection.py \\
      --vcf /path/to/1000g_30x_chr20.annotated.vcf.gz \\
      --fasta /path/to/hg38.fa.gz \\
      --chrom chr20
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

from weft_repair import inference as wi  # noqa: E402
from weft_repair import phys as wp  # noqa: E402

DEFAULT_TEMPLATE = REPO_ROOT / "results" / "v01_frozen_dev_sbs2_sbs13_template.json"

LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i
COMP_LUT = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
OFFSETS_20 = list(range(-10, 0)) + list(range(1, 11))
OFF_IDX_20 = {o: i for i, o in enumerate(OFFSETS_20)}
RAW_TO_PYR = {
    ("C", "T"): (0, False), ("G", "A"): (0, True),
    ("C", "G"): (1, False), ("G", "C"): (1, True),
    ("C", "A"): (2, False), ("G", "T"): (2, True),
}


def load_frozen_rc_odd_template(template_path: Path = DEFAULT_TEMPLATE) -> np.ndarray:
    """Load and project the frozen (+2,+3) template onto the 3-df RC-odd subspace."""
    tmpl = json.loads(template_path.read_text(encoding="utf-8"))["templates"]["(+2,+3)"]
    b_23 = np.array(tmpl["unit_theta_fg_v4"], dtype=np.float64)
    b_23 /= np.linalg.norm(b_23)
    subs = wp.build_named_subspaces()
    P_odd = subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T
    b_odd = P_odd @ b_23
    b_odd /= np.linalg.norm(b_odd)
    return b_odd


def load_chrom_array(fasta_path: Path, chrom: str) -> np.ndarray:
    """Stream one repeat-masked chromosome from gzipped/plain FASTA (uppercase ACGT -> 0..3)."""
    opener = ["gzip", "-dc", str(fasta_path)] if str(fasta_path).endswith(".gz") else ["cat", str(fasta_path)]
    proc = subprocess.Popen(opener, stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    targets = {chrom, chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"}
    in_target = False
    chunks: List[bytes] = []
    for line in proc.stdout:
        if line.startswith(b">"):
            if in_target:
                break
            hdr = line[1:].split()[0].decode("ascii", errors="ignore")
            in_target = hdr in targets
            continue
        if in_target:
            chunks.append(line.rstrip(b"\r\n"))
    proc.terminate()
    proc.wait()
    if not chunks:
        raise RuntimeError(f"Chromosome '{chrom}' not found in FASTA: {fasta_path}")
    return LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]


def load_germline_vcn_arrays(
    vcf_path: Path,
    fasta_path: Path,
    chrom: str,
    *,
    gc_half: int = 25,
    half_win: int = 500,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Load PASS biallelic non-CpG C>T/C>G/C>A SNVs on ``chrom`` matching repeat-masked FASTA."""
    arr_ch = load_chrom_array(fasta_path, chrom)
    chrom_len = len(arr_ch)
    ok = (arr_ch < 4).astype(np.int32)
    cs_ok = np.empty(chrom_len + 1, dtype=np.int32)
    cs_ok[0] = 0
    np.cumsum(ok, out=cs_ok[1:])
    valid51 = np.zeros(chrom_len, dtype=bool)
    valid51[gc_half : chrom_len - gc_half] = (
        cs_ok[2 * gc_half + 1 :] - cs_ok[: -(2 * gc_half + 1)]
    ) == (2 * gc_half + 1)

    opener = ["gzip", "-dc", str(vcf_path)] if str(vcf_path).endswith(".gz") else ["cat", str(vcf_path)]
    proc_v = subprocess.Popen(opener, stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc_v.stdout is not None
    targets = {chrom, chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"}
    snv_pos, snv_cls, snv_rc = [], [], []
    seen = set()
    for line in proc_v.stdout:
        if line.startswith("#"):
            continue
        ps = line.split("\t", 8)
        if ps[0] not in targets or ps[6] != "PASS":
            continue
        rec = RAW_TO_PYR.get((ps[3], ps[4]))
        if rec is None:
            continue
        pos0 = int(ps[1]) - 1
        if pos0 < half_win + gc_half or pos0 >= chrom_len - half_win - gc_half or not valid51[pos0]:
            continue
        cid, rcf = rec
        b0 = int(arr_ch[pos0])
        if b0 >= 4 or "ACGT"[b0] != ps[3]:
            continue
        # Exclude CpG sites in canonical C-centered orientation (+1 == G)
        p1_b = int(3 - arr_ch[pos0 - 1]) if rcf else int(arr_ch[pos0 + 1])
        if p1_b == 2:
            continue
        skey = (pos0, cid)
        if skey in seen:
            continue
        seen.add(skey)
        snv_pos.append(pos0)
        snv_cls.append(cid)
        snv_rc.append(rcf)
    proc_v.wait()

    pos_a = np.array(snv_pos, dtype=np.int64)
    cls_a = np.array(snv_cls, dtype=np.int8)
    rc_a = np.array(snv_rc, dtype=bool)
    offs_rel = np.array(OFFSETS_20, dtype=np.int64)
    fg_arr = arr_ch[pos_a[:, None] + offs_rel[None, :]]
    fg_arr[rc_a] = COMP_LUT[fg_arr[rc_a, ::-1]]
    tri_fg = fg_arr[:, 9].astype(np.int32) * 4 + fg_arr[:, 10].astype(np.int32)
    return pos_a, cls_a, fg_arr, tri_fg


def eval_vcn_block_sandwich(
    pos_a: np.ndarray,
    fg_arr: np.ndarray,
    tri_fg: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    b_odd: np.ndarray,
    *,
    block_size: int = 50_000,
) -> Dict[str, float]:
    """Compute 50-kb block-sandwich conditional Z along ``b_odd`` profiling out 6-df RC-even."""
    m = m_a | m_b
    y = m_b[m].astype(np.int8)
    a_m = fg_arr[m]
    tr_m = tri_fg[m]
    p_m = pos_a[m]
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]

    t0_t, t1_t = wp.build_stratified_2sample_tables(a_m, y, tr_m, i2, i3)
    res = wp.score_and_fisher_2sample(t0_t, t1_t)
    U, I = res["U"], res["I"]

    subs = wp.build_named_subspaces()
    B_even = subs["V4_rc_even_6df"]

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

    blk = p_m // block_size
    _, inv_b = np.unique(blk, return_inverse=True)
    K_b = int(inv_b.max()) + 1
    U_blk = np.zeros((K_b, 9), dtype=np.float64)
    Qv = wp.Q_V4[cell]
    for q in range(9):
        U_blk[:, q] = np.bincount(inv_b, weights=resid * Qv[:, q], minlength=K_b)

    sand = wi.block_sandwich_conditional_z(U_blk, I, b_odd, B_even, U_tot=U)
    return {
        "n_a": int(m_a.sum()),
        "n_b": int(m_b.sum()),
        "n_blocks": K_b,
        "alpha_odd_cond_rc_even6": round(float(sand["alpha"]), 4),
        "se_sand": round(float(sand["se_sand"]), 4),
        "Z_odd_cond_rc_even6_sand": round(float(sand["Z_sand"]), 2),
        "p_2s_sand": float(f"{float(sand['p_2s_sand']):.3e}"),
    }


def run_synthetic_demo(b_odd: np.ndarray, seed: int = 20261211) -> dict:
    """Run fast zero-dependency synthetic VCN germline projection sanity check."""
    rng = np.random.default_rng(seed)
    n_snv = 30_000
    pos_a = np.sort(rng.integers(0, 2_500_000, size=n_snv, dtype=np.int64))
    cls_a = rng.choice([0, 1, 2], size=n_snv, p=[0.60, 0.20, 0.20]).astype(np.int8)
    fg_arr = rng.integers(0, 4, size=(n_snv, len(OFFSETS_20)), dtype=np.uint8)
    # Force non-CpG VCN motif (-1 != T [3], +1 != G [2])
    fg_arr[:, OFF_IDX_20[-1]] = rng.integers(0, 3, size=n_snv, dtype=np.uint8)
    fg_arr[:, OFF_IDX_20[1]] = rng.choice([0, 1, 3], size=n_snv).astype(np.uint8)
    tri_fg = fg_arr[:, 9].astype(np.int32) * 4 + fg_arr[:, 10].astype(np.int32)

    # Inject (+2,+3) RC-odd shift along b_odd into transversions (cls 1 and 2) vs C>T (cls 0)
    theta_odd_4x4 = wp.v4_to_table(0.75 * b_odd)
    i2, i3 = OFF_IDX_20[2], OFF_IDX_20[3]
    is_tv = cls_a != 0
    w_odd = np.exp(theta_odd_4x4[fg_arr[is_tv, i2], fg_arr[is_tv, i3]])
    keep = rng.random(int(is_tv.sum())) < (w_odd / (1.0 + w_odd))
    idx_tv = np.flatnonzero(is_tv)[keep]
    idx_all = np.sort(np.concatenate([np.flatnonzero(~is_tv), idx_tv]))

    pos_a, cls_a, fg_arr, tri_fg = pos_a[idx_all], cls_a[idx_all], fg_arr[idx_all], tri_fg[idx_all]
    return evaluate_contrasts(pos_a, cls_a, fg_arr, tri_fg, b_odd, cohort="synthetic_vcn_demo")


def evaluate_contrasts(
    pos_a: np.ndarray,
    cls_a: np.ndarray,
    fg_arr: np.ndarray,
    tri_fg: np.ndarray,
    b_odd: np.ndarray,
    *,
    cohort: str,
    block_size: int = 50_000,
) -> dict:
    """Run VCN C>G vs C>T, C>A vs C>T, and C>G vs C>A on (+2,+3) RC-odd."""
    is_vcn = fg_arr[:, 9] != 3
    cg_vs_ct = eval_vcn_block_sandwich(pos_a, fg_arr, tri_fg, is_vcn & (cls_a == 0), is_vcn & (cls_a == 1), b_odd, block_size=block_size)
    ca_vs_ct = eval_vcn_block_sandwich(pos_a, fg_arr, tri_fg, is_vcn & (cls_a == 0), is_vcn & (cls_a == 2), b_odd, block_size=block_size)
    cg_vs_ca = eval_vcn_block_sandwich(pos_a, fg_arr, tri_fg, is_vcn & (cls_a == 2), is_vcn & (cls_a == 1), b_odd, block_size=block_size)
    holm = wi.holm_bonferroni({"VCN_CG_vs_CT": cg_vs_ct["p_2s_sand"], "VCN_CA_vs_CT": ca_vs_ct["p_2s_sand"]})
    return {
        "cohort": cohort,
        "n_vcn_noncpg_c_snvs": int((is_vcn & (cls_a < 3)).sum()),
        "VCN_CG_vs_CT": cg_vs_ct,
        "VCN_CA_vs_CT": ca_vs_ct,
        "VCN_CG_vs_CA_secondary": cg_vs_ca,
        "holm_2test_p": {k: float(f"{v:.3e}") for k, v in holm.items()},
    }


def main(argv: Optional[List[str]] = None) -> None:
    ap = argparse.ArgumentParser(description="One-command (+2,+3) RC-odd germline projection verifier.")
    ap.add_argument("--synthetic-demo", action="store_true", help="Run fast zero-dependency synthetic check.")
    ap.add_argument("--vcf", type=Path, help="Path to annotated germline VCF (.vcf or .vcf.gz).")
    ap.add_argument("--fasta", type=Path, help="Path to repeat-masked reference FASTA (.fa or .fa.gz).")
    ap.add_argument("--chrom", type=str, default="chr20", help="Target chromosome (default: chr20).")
    ap.add_argument("--block-size", type=int, default=50_000, help="Sandwich block size in bp (default: 50000).")
    ap.add_argument("--template", type=Path, default=DEFAULT_TEMPLATE, help="Frozen (+2,+3) template JSON.")
    ap.add_argument("--json-out", type=Path, default=None, help="Optional output JSON path.")
    args = ap.parse_args(argv)

    b_odd = load_frozen_rc_odd_template(args.template)
    if args.synthetic_demo:
        res = run_synthetic_demo(b_odd)
    else:
        if args.vcf is None or args.fasta is None:
            ap.error("Specify --synthetic-demo, or provide both --vcf and --fasta.")
        pos_a, cls_a, fg_arr, tri_fg = load_germline_vcn_arrays(args.vcf, args.fasta, args.chrom)
        res = evaluate_contrasts(pos_a, cls_a, fg_arr, tri_fg, b_odd, cohort=args.chrom, block_size=args.block_size)

    out_txt = json.dumps(res, indent=2)
    print(out_txt)
    if args.json_out is not None:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        args.json_out.write_text(out_txt + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
