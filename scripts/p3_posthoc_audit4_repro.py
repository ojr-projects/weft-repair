#!/usr/bin/env python3
"""p3_posthoc_audit4_repro.py — POST-HOC, NON-CONFIRMATORY AUDIT 4 Reproduction Script.

Closes AUDIT 4 blocking steers A4-S2, A4-S3, and Dust-Floor Conditions 4-5 without modifying
any committed confirmatory `results/p3*.json` output:
  1. `p3c_donor_concentration`: Moore 2021 (excl. Small intestine) and Abascal 2021 NanoSeq
     raw WGS call concentration, inverse-Herfindahl K_eff, and cross-cohort donor overlap.
  2. `p3c_true_ytca_vs_rtca`: True tetranucleotide `YTCA` vs `RTCA` (`+1 == A` enforced)
     on P3C-1A (Wang 2023 Normal Small Intestine) and P3C-1B (Lawson 2020 Normal Bladder WGS).
  3. `p3e_machado_checks`: Machado 2022 Non-AID VCN conditional `b_odd | RC_even6` H5a/H5b
     and `E3b` one-sided stratum residual fix (`p1_hat = 1.0` when `n0s == 0, n1s > 0`).
  4. `p3e_puzon_checks`: Puzon 2026 `E1e` exact two-sample delete-1 clone jackknife
     (Welch-Satterthwaite `df_WS` across 29 `mph1` vs 17 `ung1` clones).
  5. `primary_cr1_min_h_audit`: Per-cluster `h_k` distribution audit on P3C-1A/1B H1a/H1b
     and P3E-1 E1a/E1b, plus finite `per_donor_gamma` verification on P3-B v2 H1a/H1b.
  6. `p3c_nanoseq_cross_chrom_donor_cr1`: Cross-autosome accumulated donor `CR1` evaluation
     for Abascal 2021 NanoSeq VCN (H5a, H5b, pooled TV vs CT) using the patched relative
     dust floor in `weft_repair.inference.cr1_cluster_1df`.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import sys
import tarfile
import time
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
from scipy.optimize import nnls
from scipy.stats import chi2, norm, t as t_dist

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS_DIR = ROOT / "scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

from weft_repair import inference as wi
from weft_repair import phys as wp

import p3c_normal_tissue_confirmatory as p3c
import p3e_causal_yeast_aid_confirmatory as p3e

OUT_JSON = ROOT / "results" / "p3_posthoc_audit4_repro.json"


def _donor_conc_from_tar(
    tgz_path: Path,
    pid: str,
    meta: Dict[Tuple[str, str], Tuple[str, str, str]],
    *,
    excl_tissues: Tuple[str, ...] = (),
) -> dict:
    """Count raw rows & PASS non-indels per sample/donor directly from a SomaMutDB WGS tar."""
    by_donor_calls: Dict[str, int] = defaultdict(int)
    by_donor_samples: Dict[str, int] = defaultdict(int)
    by_donor_pass_snvs: Dict[str, int] = defaultdict(int)
    total_raw_lines = 0
    total_samples = 0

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
            total_samples += 1
            by_donor_samples[donor_id] += 1
            fobj = tf.extractfile(m)
            assert fobj is not None
            for ln in fobj:
                if ln.startswith(b"#"):
                    continue
                total_raw_lines += 1
                by_donor_calls[donor_id] += 1
                ps = ln.decode("ascii", "ignore").rstrip("\r\n").split("\t")
                if len(ps) >= 7 and ps[6] in ("PASS", ".") and len(ps[3]) == 1 and len(ps[4]) == 1 and ps[3] != ps[4]:
                    by_donor_pass_snvs[donor_id] += 1

    ranked = sorted(by_donor_calls.items(), key=lambda kv: (-kv[1], kv[0]))
    shares = np.array([c / max(total_raw_lines, 1) for _, c in ranked], dtype=np.float64)
    k_eff = float(1.0 / np.sum(shares ** 2)) if len(shares) > 0 and np.sum(shares ** 2) > 0 else 0.0
    top3_sum = sum(c for _, c in ranked[:3])
    return {
        "n_samples_wgs": total_samples,
        "n_donors": len(ranked),
        "total_raw_vcf_calls": total_raw_lines,
        "total_pass_snvs": int(sum(by_donor_pass_snvs.values())),
        "k_eff_inv_herfindahl_calls": round(k_eff, 4),
        "top3_cum_share_pct": round(100.0 * top3_sum / max(total_raw_lines, 1), 2),
        "top_donors": [
            {
                "donor_id": did,
                "n_samples": int(by_donor_samples[did]),
                "raw_calls": int(cnt),
                "share_pct": round(100.0 * cnt / max(total_raw_lines, 1), 2),
                "pass_snvs": int(by_donor_pass_snvs[did]),
            }
            for did, cnt in ranked[:10]
        ],
        "donor_ids_raw": sorted(by_donor_calls.keys()),
    }


def compute_p3c_donor_concentration() -> dict:
    """Reproduce Moore 2021 & Abascal 2021 donor concentration + Wang 2023 donor overlaps."""
    meta = p3c.parse_somamutdb_meta(p3c.SOMAMUTDB_META)
    moore = _donor_conc_from_tar(p3c.SOMAMUTDB_35_TGZ, "35", meta, excl_tissues=("Small intestine",))
    abascal = _donor_conc_from_tar(p3c.SOMAMUTDB_33_TGZ, "33", meta)
    lawson_samps, _ = p3c.parse_somamutdb_tar(p3c.SOMAMUTDB_16_TGZ, "16", meta, allowed_chroms=p3c.VALID_CHROMS_X)
    lawson_donors = {s["donor"] for s in lawson_samps}

    wang_donors = set()
    with tarfile.open(p3c.SMALL_BOWEL_TGZ, "r:gz") as tf:
        csv_m = [m for m in tf.getmembers() if m.name.endswith("Supplementary_Table4_crypt_summary.csv")][0]
        for r in csv.DictReader(io_txt := __import__("io").TextIOWrapper(tf.extractfile(csv_m), encoding="utf-8")):
            if r["condition"] == "Normal":
                wang_donors.add(r["patient"])

    moore_atomic = set()
    moore_raw_to_atomic = {}
    for did in moore["donor_ids_raw"]:
        parts = [p.strip() for p in did.split("/") if p.strip()]
        moore_raw_to_atomic[did] = parts
        moore_atomic.update(parts)

    abascal_atomic = set()
    for did in abascal["donor_ids_raw"]:
        abascal_atomic.update([p.strip() for p in did.split("/") if p.strip()])

    return {
        "moore2021_excl_small_intestine": {k: v for k, v in moore.items() if k != "donor_ids_raw"},
        "abascal2021_nanoseq": {k: v for k, v in abascal.items() if k != "donor_ids_raw"},
        "donor_overlaps_atomic": {
            "wang_vs_lawson": sorted(wang_donors & lawson_donors),
            "wang_vs_moore": sorted(wang_donors & moore_atomic),
            "wang_vs_abascal": sorted(wang_donors & abascal_atomic),
            "moore_composite_matches_for_wang": {
                did: parts for did, parts in moore_raw_to_atomic.items() if any(p in wang_donors for p in parts)
            },
        },
    }


def _eval_h1_min_h(
    arr20: np.ndarray,
    tri_arr: np.ndarray,
    donor_arr: np.ndarray,
    m_a: np.ndarray,
    m_b: np.ndarray,
    b_23: np.ndarray,
) -> dict:
    """Compute per-cluster Fisher info (h_k) summary + CR1 result using patched `inference`."""
    m = m_a | m_b
    y = m_b[m].astype(np.int64)
    dn = donor_arr[m]
    tr = tri_arr[m].astype(np.int64)
    i2, i3 = p3c.OFF_IDX_20[2], p3c.OFF_IDX_20[3]
    cell = arr20[m, i2].astype(np.int64) * 4 + arr20[m, i3].astype(np.int64)
    uniq_d, inv_d = np.unique(dn, return_inverse=True)
    K_all = len(uniq_d)
    flat = ((inv_d * 16 + tr) * 2 + y) * 16 + cell
    tens = np.bincount(flat, minlength=K_all * 512).reshape(K_all, 16, 2, 16)
    u_list, h_list = [], []
    for k in range(K_all):
        if not np.any((tens[k, :, 0, :].sum(axis=1) > 0) & (tens[k, :, 1, :].sum(axis=1) > 0)):
            continue
        rk = wp.score_and_fisher_2sample(
            [tens[k, s, 0].reshape(4, 4) for s in range(16)],
            [tens[k, s, 1].reshape(4, 4) for s in range(16)],
        )
        u_list.append(float(b_23 @ rk["U"]))
        h_list.append(float(b_23 @ rk["I"] @ b_23))
    h_arr = np.array(h_list, dtype=np.float64)
    u_arr = np.array(u_list, dtype=np.float64)
    pos_h = h_arr[h_arr > 0.0]
    cr1 = wi.cr1_cluster_1df(u_arr, h_arr, exact_signflip_max_k=20, n_mc=2000, seed=2026120601)
    return {
        "K_all_with_both_stratum": int(len(h_arr)),
        "K_inf_after_floor": int(cr1["K_inf"]),
        "K_eff_after_floor": round(float(cr1["K_eff"]), 4),
        "min_h_pos": float(f"{np.min(pos_h):.4e}") if len(pos_h) else 0.0,
        "max_h_pos": float(f"{np.max(pos_h):.4e}") if len(pos_h) else 0.0,
        "n_h_lt_1e-6": int(np.sum((h_arr > 0.0) & (h_arr < 1e-6))),
        "gamma_hat": round(float(cr1["gamma_hat"]), 4),
        "p_1s_pos_t": float(f"{cr1['p_1s_pos']:.3e}"),
    }


def run_p3c_posthoc(b_23: np.ndarray, b_odd: np.ndarray) -> Tuple[dict, dict, dict]:
    """Run true YTCA/RTCA (P3C-1A/1B), primary min_h audit (P3C-1A/1B), and cross-chrom NanoSeq CR1."""
    bio_sigs, ch_to_idx, W_bio = p3c.load_cosmic_v3_bio(p3c.COSMIC_V3_TXT)
    idx_s2, idx_s13 = bio_sigs.index("SBS2"), bio_sigs.index("SBS13")
    somameta = p3c.parse_somamutdb_meta(p3c.SOMAMUTDB_META)
    luts = p3c.build_base_luts(ch_to_idx)

    wang_samps, wang_recs = p3c.parse_wang2023_normal()
    law_samps, law_recs = p3c.parse_somamutdb_tar(p3c.SOMAMUTDB_16_TGZ, "16", somameta, allowed_chroms=p3c.VALID_CHROMS_X)
    nano_samps, nano_recs = p3c.parse_somamutdb_tar(p3c.SOMAMUTDB_33_TGZ, "33", somameta, allowed_chroms=p3c.VALID_AUTOSOMES)

    cohorts_1 = {"P3C-1A": (wang_samps, wang_recs), "P3C-1B": (law_samps, law_recs)}
    dmaps_1: Dict[str, Tuple[List[str], np.ndarray]] = {}
    for cname, (samps, _) in cohorts_1.items():
        dn = sorted({s["donor"] for s in samps})
        dtoi = {d: i for i, d in enumerate(dn)}
        dmaps_1[cname] = (dn, np.array([dtoi[s["donor"]] for s in samps], dtype=np.int32))

    nano_donors = sorted({s["donor"] for s in nano_samps})
    nano_dtoi = {d: i for i, d in enumerate(nano_donors)}
    nano_stod = np.array([nano_dtoi[s["donor"]] for s in nano_samps], dtype=np.int32)

    law_c96 = np.zeros((len(law_samps), 96), dtype=np.float64)
    kept_ch = {"P3C-1A": {}, "P3C-1B": {}}

    # Cross-autosome NanoSeq (donor, tri, 2, 16) tensors
    K_nano = len(nano_donors)
    nano_tens = {k: np.zeros((K_nano, 16, 2, 16), dtype=np.int64) for k in ("h5a", "h5b", "tv_vs_ct")}
    i2_20, i3_20 = p3c.OFF_IDX_20[2], p3c.OFF_IDX_20[3]

    # Pass 1 over hg19: ref match + Lawson c96 + cross-chrom NanoSeq VCN
    for ch, arr in p3c.iter_hg19_chroms(p3c.VALID_CHROMS_X):
        is_auto = ch in p3c.VALID_AUTOSOMES
        v21, _ = p3c.compute_valid_half_and_gc51(arr, need_gc51=False)
        v51 = p3c.compute_valid_half_and_gc51(arr, need_gc51=True)[0] if is_auto else None
        L = len(arr)

        for cname, (_, recs_d) in cohorts_1.items():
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
            if cname == "P3C-1B":
                sm = p3c._sample_dedup_and_mindist(pos, sid, ai, min_dist=10)
                np.add.at(law_c96, (sid[sm], ch96[sm]), 1.0)
            kept_ch[cname][ch] = (pos, sid, ai, cls6, tri16, ric, tcw)

        if is_auto and ch in nano_recs:
            a = np.array(nano_recs[ch], dtype=np.int32)
            pos, sid, ri, ai = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
            in_b = (pos >= p3c.HALF_WIN + p3c.GC_HALF) & (pos < L - p3c.HALF_WIN - p3c.GC_HALF)
            pos, sid, ri, ai = pos[in_b], sid[in_b], ri[in_b], ai[in_b]
            if len(pos) > 0:
                b0 = arr[pos]
                ok_v = (b0 < 4) & v51[pos]
                pos, sid, ri, ai, b0 = pos[ok_v], sid[ok_v], ri[ok_v], ai[ok_v], b0[ok_v]
                rok = b0 == ri
                pos, sid, ri, ai = pos[rok], sid[rok], ri[rok], ai[rok]
                if len(pos) > 0:
                    bl, br = arr[pos - 1], arr[pos + 1]
                    cls6 = luts["cls6"][ri, ai, bl, br]
                    cpg = luts["cpg"][ri, ai, bl, br]
                    didx = nano_stod[sid]
                    m_nc = (~cpg) & (cls6 >= 0)
                    if np.any(m_nc):
                        sub_i = np.flatnonzero(m_nc)
                        kl = p3c._donor_dedup_arrays(pos[sub_i], didx[sub_i], ai[sub_i], score=None, min_dist=10)
                        sel = sub_i[kl]
                        pos_s, cls_s, did_s = pos[sel], cls6[sel], didx[sel]
                        rc_b = (arr[pos_s] == 0) | (arr[pos_s] == 2)
                        fg = arr[pos_s[:, None] + p3c.OFFS_REL[None, :]]
                        fg[rc_b] = p3c.COMP_LUT[fg[rc_b, ::-1]]
                        tri_fg = fg[:, 9].astype(np.int64) * 4 + fg[:, 10].astype(np.int64)
                        cell_fg = fg[:, i2_20].astype(np.int64) * 4 + fg[:, i3_20].astype(np.int64)
                        is_vcn = fg[:, 9] != 3
                        for key, mb_cond in (
                            ("h5a", cls_s == 1),
                            ("h5b", cls_s == 2),
                            ("tv_vs_ct", (cls_s == 1) | (cls_s == 2)),
                        ):
                            ma = is_vcn & (cls_s == 0)
                            mb = is_vcn & mb_cond
                            m = ma | mb
                            if np.any(m):
                                flat = ((did_s[m].astype(np.int64) * 16 + tri_fg[m]) * 2 + mb[m].astype(np.int64)) * 16 + cell_fg[m]
                                nano_tens[key] += np.bincount(flat, minlength=K_nano * 512).reshape(K_nano, 16, 2, 16)

    # Finalize cross-chrom NanoSeq CR1 with patched relative dust floor
    nano_cr1_out = {}
    for key, tens in nano_tens.items():
        u_vec, h_vec = [], []
        na_tot, nb_tot = 0, 0
        for k in range(K_nano):
            if not np.any((tens[k, :, 0, :].sum(axis=1) > 0) & (tens[k, :, 1, :].sum(axis=1) > 0)):
                continue
            rk = wp.score_and_fisher_2sample(
                [tens[k, s, 0].reshape(4, 4) for s in range(16)],
                [tens[k, s, 1].reshape(4, 4) for s in range(16)],
            )
            na_tot += int(rk["n0"])
            nb_tot += int(rk["n1"])
            u_vec.append(float(b_odd @ rk["U"]))
            h_vec.append(float(b_odd @ rk["I"] @ b_odd))
        cr1 = wi.cr1_cluster_1df(np.array(u_vec, dtype=np.float64), np.array(h_vec, dtype=np.float64))
        nano_cr1_out[key] = {
            "n_a_informative": na_tot,
            "n_b_informative": nb_tot,
            "K_inf_donors": int(cr1["K_inf"]),
            "K_eff_donors": round(float(cr1["K_eff"]), 4),
            "n_pos_donors": int(cr1["n_pos"]),
            "too_few_clusters": bool(cr1["too_few_clusters"]),
            "gamma_hat": round(float(cr1["gamma_hat"]), 4),
            "se_conservative": round(float(cr1["se_conservative"]), 4) if math.isfinite(float(cr1["se_conservative"])) else None,
            "t_stat": round(float(cr1["t_stat"]), 3),
            "p_1s_pos_t": float(f"{cr1['p_1s_pos']:.3e}"),
            "p_2s_t": float(f"{cr1['p_2s']:.3e}"),
            "p_signflip_1s_pos": float(f"{cr1['p_signflip_1s_pos']:.3e}"),
        }

    # Lawson active mask via exact Bio-NNLS rule
    ap_bio_ge50 = np.zeros(len(law_samps), dtype=bool)
    for si in range(len(law_samps)):
        c = law_c96[si]
        if c.sum() < 50:
            continue
        e, _ = nnls(W_bio, c)
        recon = W_bio @ e
        denom = float(np.linalg.norm(recon) * np.linalg.norm(c))
        acc = float((recon @ c) / denom) if denom > 0 else 0.0
        if acc >= 0.70 and float(e[idx_s2] + e[idx_s13]) >= 50.0:
            ap_bio_ge50[si] = True
    active_masks = {
        "P3C-1A": np.array([s["apobec_pos"] for s in wang_samps], dtype=bool),
        "P3C-1B": ap_bio_ge50,
    }

    # Pass 2: extract TCW w20 for P3C-1A/1B
    tcw_bkt = {k: {"donor": [], "mc": [], "tri": [], "w20": []} for k in cohorts_1}
    for ch, arr in p3c.iter_hg19_chroms(p3c.VALID_CHROMS_X):
        for cname in ("P3C-1A", "P3C-1B"):
            if ch not in kept_ch[cname]:
                continue
            pos, sid, ai, cls6, tri16, ric, tcw = kept_ch[cname][ch]
            d_names, s_to_d = dmaps_1[cname]
            didx = s_to_d[sid]
            m_act = active_masks[cname][sid] & tcw & (cls6 >= 0) & (cls6 < 3)
            if not np.any(m_act):
                continue
            sub_idx = np.flatnonzero(m_act)
            kl = p3c._donor_dedup_arrays(pos[sub_idx], didx[sub_idx], ai[sub_idx], score=None, min_dist=10)
            sel = sub_idx[kl]
            if len(sel) == 0:
                continue
            w20 = arr[pos[sel][:, None] + p3c.OFFS_REL[None, :]]
            neg = ~ric[sel]
            if np.any(neg):
                w20[neg] = p3c.COMP_LUT[w20[neg, ::-1]]
            b = tcw_bkt[cname]
            b["donor"].extend(d_names[d] for d in didx[sel])
            b["mc"].append(cls6[sel])
            b["tri"].append(tri16[sel].astype(np.int32))
            b["w20"].append(w20)

    ytca_out = {}
    min_h_out = {}
    for cname in ("P3C-1A", "P3C-1B"):
        b = tcw_bkt[cname]
        w20 = np.vstack(b["w20"])
        tri = np.concatenate(b["tri"])
        donor = np.array(b["donor"], dtype=object)
        mc = np.concatenate(b["mc"])

        # True YTCA / RTCA: -1 == T (3), +1 == A (0), -2 in {C(1), T(3)} vs {A(0), G(2)}
        bm2 = w20[:, p3c.OFF_IDX_20[-2]]
        bm1 = w20[:, p3c.OFF_IDX_20[-1]]
        bp1 = w20[:, p3c.OFF_IDX_20[1]]
        m_ytca = (bm1 == 3) & (bp1 == 0) & ((bm2 == 1) | (bm2 == 3))
        m_rtca = (bm1 == 3) & (bp1 == 0) & ((bm2 == 0) | (bm2 == 2))
        ytca_res = p3c._eval_h1_pair(w20, tri, donor, m_ytca & (mc == 0), m_ytca & (mc == 1), b_23)
        rtca_res = p3c._eval_h1_pair(w20, tri, donor, m_rtca & (mc == 0), m_rtca & (mc == 1), b_23)
        dd_res = p3c._eval_binary_dd(w20, tri, m_ytca, (m_ytca | m_rtca) & (mc == 0), (m_ytca | m_rtca) & (mc == 1), b_23, f"{cname}_true_YTCA_vs_RTCA")
        ytca_out[cname] = {"YTCA_CG_vs_CT": ytca_res, "RTCA_CG_vs_CT": rtca_res, "YTCA_vs_RTCA_dd": dd_res}

        min_h_out[cname] = {
            "H1a_CG_vs_CA": _eval_h1_min_h(w20, tri, donor, mc == 2, mc == 1, b_23),
            "H1b_CA_vs_CT": _eval_h1_min_h(w20, tri, donor, mc == 0, mc == 2, b_23),
        }

    return ytca_out, min_h_out, nano_cr1_out


def run_p3e_posthoc(b_23: np.ndarray, b_odd: np.ndarray) -> Tuple[dict, dict, dict]:
    """Run Puzon E1e 2-sample jackknife & min_h audit, plus Machado Non-AID VCN conditional & E3b fix."""
    # --- 1. Puzon 2026 ---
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
        if ref not in p3e.BASE_MAP or alt not in p3e.BASE_MAP or ref == alt or r[i_ch] not in sac:
            continue
        pos0 = int(float(r[i_st]))
        seq = sac[r[i_ch]]
        if pos0 < 10 or pos0 >= len(seq) - 10:
            continue
        samp = r[i_samp]
        sidx = samp_names.get(samp)
        if sidx is None:
            sidx = len(samp_list)
            samp_names[samp] = sidx
            samp_list.append({"sample": samp, "geno": samp.split("_")[0]})
        parsed_by_ch[r[i_ch]].append((pos0, sidx, p3e.BASE_MAP[ref], p3e.BASE_MAP[alt]))

    bkt = {"w20": [], "tri": [], "cls6": [], "clone": [], "geno": [], "tcn": []}
    for ch, lst in parsed_by_ch.items():
        seq = sac[ch]
        a = np.array(lst, dtype=np.int32)
        pos, sid, ri, ai = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
        w20_r, cls6_r, tri_r, _ = p3e.extract_oriented_windows(seq, pos, ri, ai)
        tcn_r = w20_r[:, p3e.OFF_IDX_20[-1]] == 3
        idx_f = p3e.dedup_and_mindist_mask(pos, sid, ai, min_dist=10)
        bkt["w20"].append(w20_r[idx_f])
        bkt["tri"].append(tri_r[idx_f])
        bkt["cls6"].append(cls6_r[idx_f])
        bkt["clone"].extend(samp_list[int(s)]["sample"] for s in sid[idx_f])
        bkt["geno"].extend(samp_list[int(s)]["geno"] for s in sid[idx_f])
        bkt["tcn"].append(tcn_r[idx_f])

    arr20 = np.vstack(bkt["w20"])
    tri = np.concatenate(bkt["tri"])
    cls6 = np.concatenate(bkt["cls6"])
    cln = np.array(bkt["clone"], dtype=object)
    geno = np.array(bkt["geno"], dtype=object)
    is_tcn = np.concatenate(bkt["tcn"])
    m_mph_tcn = (geno == "mph1") & is_tcn
    m_mcg = m_mph_tcn & (cls6 == 1)
    m_uct = (geno == "ung1") & is_tcn & (cls6 == 0)

    # E1e two-sample delete-1 clone jackknife (K_A = 17 ung1, K_B = 29 mph1)
    i1, i2 = p3e.OFF_IDX_20[2], p3e.OFF_IDX_20[3]
    def _arm_tens(mask_arm):
        a_sub = arr20[mask_arm]
        st_sub = tri[mask_arm].astype(np.int64)
        cl_sub = cln[mask_arm]
        cell_sub = a_sub[:, i1].astype(np.int64) * 4 + a_sub[:, i2].astype(np.int64)
        uniq_c, inv_c = np.unique(cl_sub, return_inverse=True)
        K = len(uniq_c)
        flat = (inv_c * 16 + st_sub) * 16 + cell_sub
        return K, np.bincount(flat, minlength=K * 256).reshape(K, 16, 16)

    K_a, tens_a = _arm_tens(m_uct)
    K_b, tens_b = _arm_tens(m_mcg)
    tot_a, tot_b = tens_a.sum(axis=0), tens_b.sum(axis=0)
    rk_full = wp.score_and_fisher_2sample([tot_a[s].reshape(4, 4) for s in range(16)], [tot_b[s].reshape(4, 4) for s in range(16)])
    p_full = wp.project_subspace_test(rk_full["U"], rk_full["I"], b_23[:, None])
    g_full = float(p_full["gamma"])
    se_model = float(p_full["se"])

    jk_a = np.empty(K_a, dtype=np.float64)
    for k in range(K_a):
        la = tot_a - tens_a[k]
        rl = wp.score_and_fisher_2sample([la[s].reshape(4, 4) for s in range(16)], [tot_b[s].reshape(4, 4) for s in range(16)])
        jk_a[k] = wp.project_subspace_test(rl["U"], rl["I"], b_23[:, None])["gamma"]
    jk_b = np.empty(K_b, dtype=np.float64)
    for k in range(K_b):
        lb = tot_b - tens_b[k]
        rl = wp.score_and_fisher_2sample([tot_a[s].reshape(4, 4) for s in range(16)], [lb[s].reshape(4, 4) for s in range(16)])
        jk_b[k] = wp.project_subspace_test(rl["U"], rl["I"], b_23[:, None])["gamma"]

    v_a = ((K_a - 1.0) / K_a) * float(np.sum((jk_a - float(np.mean(jk_a))) ** 2))
    v_b = ((K_b - 1.0) / K_b) * float(np.sum((jk_b - float(np.mean(jk_b))) ** 2))
    se_jk_2s = math.sqrt(v_a + v_b)
    se_cons_2s = max(se_model, se_jk_2s)
    df_ws = ((v_a + v_b) ** 2) / ((v_a ** 2) / (K_a - 1) + (v_b ** 2) / (K_b - 1))
    t_2s = g_full / se_cons_2s
    p_1s_ws = float(t_dist.sf(t_2s, df=df_ws))
    pooled_e1e = p3e.eval_cross_arm_jackknife(arr20[m_uct], tri[m_uct], cln[m_uct], arr20[m_mcg], tri[m_mcg], cln[m_mcg], b_23)

    puzon_out = {
        "E1e_pooled46_jackknife": {k: pooled_e1e[k] for k in ("gamma_hat", "se_cluster_jackknife_cr1", "se_conservative", "t_stat", "df_t", "p_1s_pos_t")},
        "E1e_two_sample_welch_jackknife": {
            "K_A_ung1": K_a,
            "K_B_mph1": K_b,
            "gamma_hat": round(g_full, 4),
            "se_model": round(se_model, 4),
            "se_jackknife_2sample": round(se_jk_2s, 4),
            "se_conservative": round(se_cons_2s, 4),
            "df_welch_satterthwaite": round(df_ws, 2),
            "t_stat": round(t_2s, 3),
            "p_1s_pos_t": float(f"{p_1s_ws:.3e}"),
        },
    }
    puzon_min_h = {
        "E1a_CG_vs_CT": _eval_h1_min_h(arr20, tri, cln, m_mph_tcn & (cls6 == 0), m_mph_tcn & (cls6 == 1), b_23),
        "E1b_CG_vs_CA": _eval_h1_min_h(arr20, tri, cln, m_mph_tcn & (cls6 == 2), m_mph_tcn & (cls6 == 1), b_23),
    }

    # --- 2. Machado 2022 ---
    s_info: Dict[str, Tuple[int, str]] = {}
    donors_list: List[str] = []
    d_map: Dict[str, int] = {}
    with p3e.MACHADO_COLONY.open("r", encoding="utf-8", errors="ignore") as f:
        hdr_m = {c: i for i, c in enumerate(f.readline().rstrip("\r\n").split("\t"))}
        ic, idn, ict = hdr_m["colony"], hdr_m["Donor"], hdr_m["Cell.type2"]
        for ln in f:
            ps = ln.rstrip("\r\n").split("\t")
            if len(ps) <= max(ic, idn, ict):
                continue
            col, don, ct = ps[ic], ps[idn], ps[ict]
            if don not in d_map:
                d_map[don] = len(donors_list)
                donors_list.append(don)
            s_info[col] = (d_map[don], ct)

    recs_mb: Dict[str, list] = defaultdict(list)
    recs_ctrl: Dict[str, list] = defaultdict(list)
    with gzip.open(p3e.MACHADO_MUTS, "rt", encoding="utf-8", errors="ignore") as f:
        hdr_s = {c: i for i, c in enumerate(f.readline().rstrip("\r\n").split("\t"))}
        ich, ipos, iref, ialt, isamp = hdr_s["chr"], hdr_s["pos"], hdr_s["ref"], hdr_s["mut"], hdr_s["sample"]
        for ln in f:
            ps = ln.rstrip("\r\n").split("\t")
            if len(ps) <= isamp:
                continue
            ref, alt = ps[iref], ps[ialt]
            if len(ref) != 1 or len(alt) != 1 or ref == alt:
                continue
            ri, ai = p3e.BASE_MAP.get(ref), p3e.BASE_MAP.get(alt)
            if ri is None or ai is None:
                continue
            ch = ps[ich] if ps[ich].startswith("chr") else f"chr{ps[ich]}"
            if ch not in p3e.VALID_HG19_CHROMS:
                continue
            info = s_info.get(ps[isamp])
            if info is None:
                continue
            didx, ctype = info
            pos0 = int(float(ps[ipos])) - 1
            rec = (pos0, didx, ri, ai)
            if ctype == "Memory B":
                recs_mb[ch].append(rec)
            elif ctype in p3e.NON_AID_TYPES:
                recs_ctrl[ch].append(rec)

    bkt_mb = {"w20": [], "tri": [], "cls6": [], "donor": [], "chr": [], "pos": []}
    bkt_vcn = {"w20": [], "tri": [], "cls6": [], "donor": [], "chr": [], "pos": []}
    for ch, arr, v21 in p3e.iter_hg19_chroms(p3e.VALID_HG19_CHROMS):
        L = len(arr)
        for recs_d, target, need_wrc in ((recs_mb, bkt_mb, True), (recs_ctrl, bkt_vcn, False)):
            if not need_wrc and ch == "chrX":
                continue
            lst = recs_d.get(ch)
            if not lst:
                continue
            a = np.array(lst, dtype=np.int32)
            pos, did, ri, ai = a[:, 0], a[:, 1], a[:, 2], a[:, 3]
            ok = (pos >= 10) & (pos < L - 10) & (arr[pos] < 4) & v21[pos]
            pos, did, ri, ai = pos[ok], did[ok], ri[ok], ai[ok]
            rok = arr[pos] == ri
            pos, did, ri, ai = pos[rok], did[rok], ri[rok], ai[rok]
            idx = p3e.dedup_and_mindist_mask(pos, did, ai, min_dist=10)
            if len(idx) == 0:
                continue
            w20, cls6, tri_m, _ = p3e.extract_oriented_windows(arr, pos[idx], ri[idx], ai[idx])
            bm2, bm1, bp1 = w20[:, p3e.OFF_IDX_20[-2]], w20[:, p3e.OFF_IDX_20[-1]], w20[:, p3e.OFF_IDX_20[1]]
            if need_wrc:
                sel_m = (cls6 >= 0) & (cls6 < 3) & ((bm2 == 0) | (bm2 == 3)) & ((bm1 == 0) | (bm1 == 2))
            else:
                sel_m = (cls6 >= 0) & (cls6 < 3) & (bm1 != 3) & (bp1 != 2)
            if np.any(sel_m):
                target["w20"].append(w20[sel_m])
                target["tri"].append(tri_m[sel_m])
                target["cls6"].append(cls6[sel_m])
                target["donor"].extend(donors_list[d] for d in did[idx][sel_m])
                target["chr"].extend([ch] * int(np.sum(sel_m)))
                target["pos"].append(pos[idx][sel_m].astype(np.int64))

    # (a) Machado Non-AID VCN conditional b_odd | RC_even6 vs marginal b_odd
    vw20 = np.vstack(bkt_vcn["w20"])
    vtri = np.concatenate(bkt_vcn["tri"])
    vcls = np.concatenate(bkt_vcn["cls6"])
    vdon = np.array(bkt_vcn["donor"], dtype=object)
    vchr = bkt_vcn["chr"]
    vpos = np.concatenate(bkt_vcn["pos"])
    subs = wp.build_named_subspaces()
    B_rce = subs["V4_rc_even_6df"]

    def _eval_vcn_cond_vs_marg(m_a, m_b):
        marg = p3e.eval_block_sandwich_b23(vw20, vtri, vdon, vchr, vpos, m_a, m_b, b_odd)
        m = m_a | m_b
        y = m_b[m].astype(np.int64)
        a_m = vw20[m]
        _, inv_d = np.unique(vdon[m], return_inverse=True)
        strata = inv_d * 16 + vtri[m].astype(np.int64)
        cell = a_m[:, i1].astype(np.int64) * 4 + a_m[:, i2].astype(np.int64)
        uniq_s, inv_s = np.unique(strata, return_inverse=True)
        t0_t, t1_t = wp.build_stratified_2sample_tables(a_m, y, strata, i1, i2)
        res = wp.score_and_fisher_2sample(t0_t, t1_t)
        p1_hat = np.zeros((len(uniq_s), 16), dtype=np.float64)
        n_onesided = 0
        for si in range(len(uniq_s)):
            n0s, n1s = t0_t[si].astype(np.float64), t1_t[si].astype(np.float64)
            if n0s.sum() <= 0 or n1s.sum() <= 0:
                n_onesided += 1
                if n1s.sum() > 0:
                    p1_hat[si] = 1.0
                continue
            mu0, mu1 = wp.ipf_2x4x4_null(n0s, n1s)
            den = mu0 + mu1
            p1_hat[si] = np.divide(mu1, den, out=np.zeros_like(den), where=den > 0).reshape(16)
        resid = y.astype(np.float64) - p1_hat[inv_s, cell]
        Qv = wp.Q_V4[cell]
        uniq_b_map: Dict[Tuple[str, int], int] = {}
        idx_m = np.flatnonzero(m)
        inv_b = np.empty(len(idx_m), dtype=np.int64)
        for ii, idx_val in enumerate(idx_m):
            bk = (vchr[idx_val], int(vpos[idx_val] // 50_000))
            bi = uniq_b_map.get(bk)
            if bi is None:
                bi = len(uniq_b_map)
                uniq_b_map[bk] = bi
            inv_b[ii] = bi
        U_blk = np.zeros((len(uniq_b_map), 9), dtype=np.float64)
        for q in range(9):
            U_blk[:, q] = np.bincount(inv_b, weights=resid * Qv[:, q], minlength=len(uniq_b_map))
        cond = wi.block_sandwich_conditional_z(U_blk, res["I"], b_odd, B_rce, U_tot=res["U"])
        return {
            "n_onesided_strata": n_onesided,
            "marginal_b_odd": marg,
            "conditional_b_odd_given_rc_even6": {
                "alpha": round(float(cond["alpha"]), 4),
                "se_sand": round(float(cond["se_sand"]), 4),
                "Z_sand": round(float(cond["Z_sand"]), 3),
                "p_2s_sand": float(f"{cond['p_2s_sand']:.3e}"),
            },
        }

    # (b) E3b one-sided stratum leak fix check
    mw20 = np.vstack(bkt_mb["w20"])
    mtri = np.concatenate(bkt_mb["tri"])
    mcls = np.concatenate(bkt_mb["cls6"])
    mdon = np.array(bkt_mb["donor"], dtype=object)
    mchr = bkt_mb["chr"]
    mpos = np.concatenate(bkt_mb["pos"])
    ma_e3b, mb_e3b = (mcls == 2), (mcls == 1)
    m_e3b = ma_e3b | mb_e3b
    y3b = mb_e3b[m_e3b].astype(np.int64)
    am3b = mw20[m_e3b]
    _, inv_d3b = np.unique(mdon[m_e3b], return_inverse=True)
    st3b = inv_d3b * 16 + mtri[m_e3b].astype(np.int64)
    cell3b = am3b[:, i1].astype(np.int64) * 4 + am3b[:, i2].astype(np.int64)
    us3b, is3b = np.unique(st3b, return_inverse=True)
    t0_3b, t1_3b = wp.build_stratified_2sample_tables(am3b, y3b, st3b, i1, i2)
    res3b = wp.score_and_fisher_2sample(t0_3b, t1_3b)
    p1_bug = np.zeros((len(us3b), 16), dtype=np.float64)
    p1_fix = np.zeros((len(us3b), 16), dtype=np.float64)
    n_1s_strata, n_1s_snvs = 0, 0
    for si in range(len(us3b)):
        n0s, n1s = t0_3b[si].astype(np.float64), t1_3b[si].astype(np.float64)
        if n0s.sum() <= 0 or n1s.sum() <= 0:
            n_1s_strata += 1
            n_1s_snvs += int(n0s.sum() + n1s.sum())
            if n1s.sum() > 0:
                p1_fix[si] = 1.0
            continue
        mu0, mu1 = wp.ipf_2x4x4_null(n0s, n1s)
        den = mu0 + mu1
        vals = np.divide(mu1, den, out=np.zeros_like(den), where=den > 0).reshape(16)
        p1_bug[si] = vals
        p1_fix[si] = vals

    Qv3b = wp.Q_V4[cell3b]
    idx3b = np.flatnonzero(m_e3b)
    ub3b: Dict[Tuple[str, int], int] = {}
    ib3b = np.empty(len(idx3b), dtype=np.int64)
    for ii, iv in enumerate(idx3b):
        bk = (mchr[iv], int(mpos[iv] // 50_000))
        bi = ub3b.get(bk)
        if bi is None:
            bi = len(ub3b)
            ub3b[bk] = bi
        ib3b[ii] = bi

    def _finish_3b(p1_mat):
        resd = y3b.astype(np.float64) - p1_mat[is3b, cell3b]
        Ublk = np.zeros((len(ub3b), 9), dtype=np.float64)
        for q in range(9):
            Ublk[:, q] = np.bincount(ib3b, weights=resd * Qv3b[:, q], minlength=len(ub3b))
        diff_norm = float(np.linalg.norm(Ublk.sum(axis=0) - res3b["U"]))
        Vs = 0.5 * (Ublk.T @ Ublk + (Ublk.T @ Ublk).T)
        ub = float(b_23 @ res3b["U"])
        ib = float(b_23 @ res3b["I"] @ b_23)
        vb = float(b_23 @ Vs @ b_23)
        z = ub / math.sqrt(vb)
        return {
            "score_sum_l2_diff": float(f"{diff_norm:.3e}"),
            "gamma_hat": round(ub / ib, 4),
            "se_sand": round(math.sqrt(vb) / ib, 4),
            "Z_sand": round(z, 4),
            "p_1s_pos_sand": float(f"{norm.sf(z):.3e}"),
            "p_2s_sand": float(f"{2.0 * norm.sf(abs(z)):.3e}"),
        }

    machado_out = {
        "NonAID_VCN_H5a_CG_vs_CT": _eval_vcn_cond_vs_marg(vcls == 0, vcls == 1),
        "NonAID_VCN_H5b_CA_vs_CT": _eval_vcn_cond_vs_marg(vcls == 0, vcls == 2),
        "E3b_onesided_stratum_audit": {
            "n_onesided_strata": n_1s_strata,
            "n_onesided_snvs": n_1s_snvs,
            "original_p1_hat_zero": _finish_3b(p1_bug),
            "fixed_p1_hat_one": _finish_3b(p1_fix),
        },
    }
    return puzon_out, puzon_min_h, machado_out


def main() -> int:
    t0 = time.time()
    b_23, b_odd = p3c.load_frozen_templates()

    print("[1/4] Computing P3-C donor concentration & overlap...", flush=True)
    donor_conc = compute_p3c_donor_concentration()

    print("[2/4] Running P3-C true YTCA/RTCA, min_h audit, & cross-chrom NanoSeq CR1...", flush=True)
    ytca_out, p3c_min_h, nano_cr1 = run_p3c_posthoc(b_23, b_odd)

    print("[3/4] Running P3-E Puzon & Machado post-hoc checks...", flush=True)
    puzon_out, p3e_min_h, machado_out = run_p3e_posthoc(b_23, b_odd)

    print("[4/4] Auditing P3-B v2 primary per_donor_gamma finiteness...", flush=True)
    p3b = json.loads((ROOT / "results" / "p3b_pog570_somatic_confirmatory_v2_strandfix.json").read_text())
    fb = p3b["family_p3b_1_confirmatory"]
    g_h1a = list(fb["H1a_causal_triangle_CG_vs_CA"]["per_donor_gamma"].values())
    g_h1b = list(fb["H1b_causal_triangle_CA_vs_CT_upper025"]["per_donor_gamma"].values())

    out = {
        "note": "POST-HOC, NON-CONFIRMATORY AUDIT 4 reproduction artifact closing steers A4-S2, A4-S3, and Dust-Floor Conditions 4-5.",
        "runtime_sec": round(time.time() - t0, 2),
        "p3c_donor_concentration": donor_conc,
        "p3c_true_ytca_vs_rtca": ytca_out,
        "p3e_machado_checks": machado_out,
        "p3e_puzon_checks": puzon_out,
        "primary_cr1_min_h_audit": {
            "P3C-1A": p3c_min_h["P3C-1A"],
            "P3C-1B": p3c_min_h["P3C-1B"],
            "P3E-1": p3e_min_h,
            "P3B_v2_finite_per_donor_gamma": {
                "n_donors_h1a": len(g_h1a),
                "all_finite_h1a": all(math.isfinite(x) for x in g_h1a),
                "max_abs_gamma_h1a": round(max(abs(x) for x in g_h1a), 4),
                "n_donors_h1b": len(g_h1b),
                "all_finite_h1b": all(math.isfinite(x) for x in g_h1b),
                "max_abs_gamma_h1b": round(max(abs(x) for x in g_h1b), 4),
            },
        },
        "p3c_nanoseq_cross_chrom_donor_cr1": nano_cr1,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print(f"[SAVED] {OUT_JSON} ({out['runtime_sec']}s)", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
