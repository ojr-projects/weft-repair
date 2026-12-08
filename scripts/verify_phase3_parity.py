#!/usr/bin/env python3
"""verify_phase3_parity.py — Standalone Phase 1 & Phase 3 Provenance, Holm, and Parity Verifier (AUDIT 4).

Verifies in `weft-repair`:
  1. Frozen AUDIT 1–3 immutability locks (`v03`, `v04`, `v01` template) and byte-exact
     parity between `scripts/weft_phys.py` and `src/weft_repair/phys.py`.
  2. Exact SHA256 match for all Phase 3 scripts across disk, committed pre-registration
     git blobs, and executed `results/p3*.json["script_sha256"]` (including `P3-B v1`).
  3. Exact SHA256 verification of all 32 `locked_input_sha256` entries on local disk when
     the external input files are present in `scratch/` or `results/` (fails on mismatch).
  4. Independent Holm-Bonferroni recomputation from raw p-values + directional/auxiliary
     gating across all 11 Phase 3 families (43 primary tests -> 27/43 PASS).
  5. Headline metric & forensic label parity across `STATUS.md`, `LAB_NOTEBOOK.md`, and
     `docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_4_PHASE3.md`.
"""
from __future__ import annotations

import hashlib
import json
import math
import subprocess
import sys
from pathlib import Path

from weft_repair.inference import holm_bonferroni

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "scripts"
RES = ROOT / "results"
DOCS = ROOT / "docs" / "audit"

FROZEN_SHA256 = {
    SCRIPTS / "v03_val_dev_confirmatory.py": "1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee",
    SCRIPTS / "v04_vault_final_confirmatory.py": "dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6",
    RES / "v01_frozen_dev_sbs2_sbs13_template.json": "9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe",
}

PHASE3_LOCKS = [
    (
        "P3-A",
        "df56b39",
        "scripts/p3a_germline_dnm_hgdp_confirmatory.py",
        "results/p3a_germline_dnm_hgdp_confirmatory.json",
        "ee8c00cb7146b891f82d16a619ed1bd0ffebee3444a3f11c908f595f4b3517aa",
        True,
    ),
    (
        "P3-B v1 (archived)",
        "2f88b66",
        "scripts/p3b_pog570_somatic_confirmatory.py",
        "results/p3b_pog570_somatic_confirmatory.json",
        "2f115a0da2e404d53225bf707f756d9c375fe3d8839cfbf61ad9c5448be26c02",
        False,
    ),
    (
        "P3-B v2_strandfix",
        "83c926b",
        "scripts/p3b_pog570_somatic_confirmatory.py",
        "results/p3b_pog570_somatic_confirmatory_v2_strandfix.json",
        "6ad44c09df92c61ddf306214c51f83eab7069499fb1aee3b75d1c93764f30918",
        True,
    ),
    (
        "P3-C",
        "36bae39",
        "scripts/p3c_normal_tissue_confirmatory.py",
        "results/p3c_normal_tissue_confirmatory.json",
        "e73cdfe63d1312fc82f43477c1d42dbe0685f07a78f3563743fcd8b9205a3a74",
        True,
    ),
    (
        "P3-E",
        "bc8e8b0",
        "scripts/p3e_causal_yeast_aid_confirmatory.py",
        "results/p3e_causal_yeast_aid_confirmatory.json",
        "3f68bcef260e81551bc670cb7cbb7115efcbbf56220da8e4019882c746c4258c",
        True,
    ),
]


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def holm_round(p_raw: dict[str, float]) -> dict[str, float]:
    return {k: float(f"{v:.3e}") for k, v in holm_bonferroni(p_raw).items()}


def main() -> int:
    n_pass = 0
    n_fail = 0

    def chk(label: str, cond: bool, detail: str = "") -> None:
        nonlocal n_pass, n_fail
        if cond:
            n_pass += 1
        else:
            n_fail += 1
            print(f"[FAIL] {label} {detail}")

    # 1. Frozen AUDIT 1-3 immutability + weft_phys.py parity
    for p, expected in FROZEN_SHA256.items():
        got = sha256_file(p)
        chk(f"Frozen SHA256 {p.name}", got == expected, f"got={got} expected={expected}")

    chk(
        "weft_phys.py == src/weft_repair/phys.py",
        sha256_file(SCRIPTS / "weft_phys.py") == sha256_file(ROOT / "src" / "weft_repair" / "phys.py"),
    )

    # 2. Phase 3 script SHA256 provenance (git show prereg_commit == json == expected == disk)
    has_git = (ROOT / ".git").exists()
    loaded_json: dict[str, dict] = {}
    for label, commit, spath, jpath, exp_sha, check_disk in PHASE3_LOCKS:
        jobj = json.loads((ROOT / jpath).read_text())
        loaded_json[jpath] = jobj
        chk(f"{label} JSON script_sha256", jobj.get("script_sha256") == exp_sha)
        if check_disk:
            chk(f"{label} disk script_sha256", sha256_file(ROOT / spath) == exp_sha)
        if has_git:
            blob = subprocess.check_output(["git", "-C", str(ROOT), "show", f"{commit}:{spath}"])
            chk(f"{label} git:{commit} script_sha256", sha256_bytes(blob) == exp_sha)

    # 3. Verify locked_input_sha256 files on disk (reporting hashed vs skipped counts; A4-S11)
    fmap: dict[str, Path] = {}
    for base in (RES, ROOT / "scratch"):
        if base.exists():
            for fp in base.rglob("*"):
                if fp.is_file():
                    fmap[fp.name] = fp
    n_hashed = 0
    n_skipped = 0
    unique_hashed: set[str] = set()
    for jpath, jobj in loaded_json.items():
        if jpath.endswith("p3b_pog570_somatic_confirmatory.json"):
            continue
        for fname, exp in jobj.get("locked_input_sha256", {}).items():
            fp = fmap.get(fname)
            if fp is not None:
                n_hashed += 1
                unique_hashed.add(fname)
                chk(f"Input SHA256 {Path(jpath).name}:{fname}", sha256_file(fp) == exp)
            else:
                n_skipped += 1
    print(f"[INPUT HASHES] {n_hashed} per-track entries verified ({len(unique_hashed)} unique files; {n_skipped} skipped; reference FASTAs hg19/hg38 not hash-locked)")

    # 4. Independent Holm-Bonferroni & decision parity across all 11 families (43 primary tests -> 27 PASS)
    total_pass = 0
    total_tests = 0

    # P3-A (12 tests -> 8 PASS)
    p3a = loaded_json["results/p3a_germline_dnm_hgdp_confirmatory.json"]
    p3a_expected = {
        "family_p3a_1_decode_2025": {"H4a": True, "H4b": True, "H5a": True, "H5b": True},
        "family_p3a_2_ceph_2019": {"H4a": False, "H4b": False, "H5a": False, "H5b": False},
        "family_p3a_3_hgdp_929_chr21": {"H4a": True, "H4b": True, "H5a": True, "H5b": True},
    }
    for fam, exp_dec in p3a_expected.items():
        d = p3a[fam]
        h4a, h4b = d["H4a_m5m4_biophys"], d["H4b_m5m3_palindromic"]
        h5a, h5b = d["H5a_VCN_CG_vs_CT"], d["H5b_VCN_CA_vs_CT"]
        p_raw = {
            "H4a_m5m4_dG_Roll_Twist_3df_sand": h4a["p_dG_Roll_Twist_3df_sand"],
            "H4b_m5m3_T9_sand": h4b["p_T9_sand"],
            "H5a_VCN_CG_vs_CT_Zodd_sand_2s": h5a["p_2s_sand"],
            "H5b_VCN_CA_vs_CT_Zodd_sand_2s": h5b["p_2s_sand"],
        }
        ph = holm_round(p_raw)
        dec = {
            "H4a": bool(ph["H4a_m5m4_dG_Roll_Twist_3df_sand"] < 0.05 and h4a["rc_even_dominates"]),
            "H4b": bool(ph["H4b_m5m3_T9_sand"] < 0.05 and h4b["rc_even_dominates"]),
            "H5a": bool(ph["H5a_VCN_CG_vs_CT_Zodd_sand_2s"] < 0.05 and h5a["Z_odd_cond_rc_even6_sand"] > 0),
            "H5b": bool(ph["H5b_VCN_CA_vs_CT_Zodd_sand_2s"] < 0.05 and h5b["Z_odd_cond_rc_even6_sand"] > 0),
        }
        chk(f"P3-A {fam} holm", ph == d["family_holm_p"])
        chk(f"P3-A {fam} pass", dec == d["family_pass_at_005"] == exp_dec)
        total_tests += len(dec)
        total_pass += sum(dec.values())

    # P3-B v2_strandfix (5 tests -> 5 PASS)
    p3b = loaded_json["results/p3b_pog570_somatic_confirmatory_v2_strandfix.json"]
    fb = p3b["family_p3b_1_confirmatory"]
    h1a = fb["H1a_causal_triangle_CG_vs_CA"]
    h1b = fb["H1b_causal_triangle_CA_vs_CT_upper025"]
    h2a = fb["H2a_cond_RC_odd_given_even"]
    h2b = fb["H2b_cond_off_given_diag"]
    h3 = fb["H3_constitutive_RFD_TOST"]
    ph_b = holm_round({
        "H1a_CG_vs_CA_1s_t": h1a["p_1s_pos_t"],
        "H1b_CA_vs_CT_lt025_t": h1b["p_upper_lt_025_t"],
        "H2a_cond_RC_odd_3df": h2a["p_cond_RC_odd"],
        "H2b_cond_off_6df": h2b["p_cond_off"],
        "H3_constitutive_RFD_TOST_030": h3["p_tost"],
    })
    dec_b = {
        "H1a": bool(h1a["K_inf_donors"] >= 10 and ph_b["H1a_CG_vs_CA_1s_t"] < 0.05 and h1a["gamma_hat"] > 0),
        "H1b": bool(h1b["K_inf_donors"] >= 10 and ph_b["H1b_CA_vs_CT_lt025_t"] < 0.05),
        "H2a": bool(ph_b["H2a_cond_RC_odd_3df"] < 0.05),
        "H2b": bool(ph_b["H2b_cond_off_6df"] < 0.05),
        "H3_constitutive": bool(ph_b["H3_constitutive_RFD_TOST_030"] < 0.05),
    }
    exp_b = {"H1a": True, "H1b": True, "H2a": True, "H2b": True, "H3_constitutive": True}
    chk("P3-B v2 holm", ph_b == fb["family_holm_p"])
    chk("P3-B v2 pass 5/5", dec_b == fb["family_pass_at_005"] == exp_b)
    chk("P3-B v2 lag/lead", abs(h3["lag_over_lead_ratio"] - 1.952) < 1e-3 if "lag_over_lead_ratio" in h3 else abs(h3["lag_to_lead_ratio"] - 1.952) < 1e-3)
    total_tests += len(dec_b)
    total_pass += sum(dec_b.values())

    # P3-C (16 tests -> 9 PASS)
    p3c = loaded_json["results/p3c_normal_tissue_confirmatory.json"]
    chk("P3-C 1A/1B donor overlap == 0", p3c["family_p3c_1_normal_apobec"]["donor_overlap_check"] == 0)
    for k, exp_dec in [
        ("P3C-1A_Wang2023_Normal_SmallIntestine", {"H1a": True, "H1b": False, "H2a": True, "H2b": True}),
        ("P3C-1B_Lawson2020_Normal_Bladder_WGS", {"H1a": True, "H1b": False, "H2a": True, "H2b": True}),
    ]:
        d = p3c["family_p3c_1_normal_apobec"][k]["confirmatory"]
        ph = holm_round({
            "H1a_CG_vs_CA_1s_t": d["H1a_CG_vs_CA"]["p_1s_pos_t"],
            "H1b_CA_vs_CT_lt025_t": d["H1b_CA_vs_CT_lt025"]["p_upper_lt_025_t"],
            "H2a_cond_RC_odd_3df": d["H2a_cond_RC_odd"]["p_cond_RC_odd"],
            "H2b_cond_off_6df": d["H2b_cond_off"]["p_cond_off"],
        })
        dec = {
            "H1a": bool(d["H1a_CG_vs_CA"]["K_inf_donors"] >= 10 and ph["H1a_CG_vs_CA_1s_t"] < 0.05 and d["H1a_CG_vs_CA"]["gamma_hat"] > 0),
            "H1b": bool(d["H1b_CA_vs_CT_lt025"]["K_inf_donors"] >= 10 and ph["H1b_CA_vs_CT_lt025_t"] < 0.05),
            "H2a": bool(ph["H2a_cond_RC_odd_3df"] < 0.05),
            "H2b": bool(ph["H2b_cond_off_6df"] < 0.05),
        }
        chk(f"P3-C {k} holm", ph == d["family_holm_p"])
        chk(f"P3-C {k} pass", dec == d["family_pass_at_005"] == exp_dec)
        total_tests += len(dec)
        total_pass += sum(dec.values())

    for k, exp_dec in [
        ("P3C-2A_Abascal2021_NanoSeq", {"H4a": False, "H4b": False, "H5a": False, "H5b": False}),
        ("P3C-2B_Moore2021_PanBody_exclSB", {"H4a": False, "H4b": True, "H5a": True, "H5b": True}),
    ]:
        d = p3c["family_p3c_2_duplex_and_panbody"][k]["confirmatory"]
        h4a, h4b = d["H4a_m5m4_biophys"], d["H4b_m5m3_palindromic"]
        h5a, h5b = d["H5a_VCN_CG_vs_CT"], d["H5b_VCN_CA_vs_CT"]
        ph = holm_round({
            "H4a_m5m4_dG_Roll_Twist_3df_sand": h4a["p_dG_Roll_Twist_3df_sand"],
            "H4b_m5m3_T9_sand": h4b["p_T9_sand"],
            "H5a_VCN_CG_vs_CT_Zodd_sand_2s": h5a["p_2s_sand"],
            "H5b_VCN_CA_vs_CT_Zodd_sand_2s": h5b["p_2s_sand"],
        })
        dec = {
            "H4a": bool(ph["H4a_m5m4_dG_Roll_Twist_3df_sand"] < 0.05 and h4a["rc_even_dominates"]),
            "H4b": bool(ph["H4b_m5m3_T9_sand"] < 0.05 and h4b["rc_even_dominates"]),
            "H5a": bool(ph["H5a_VCN_CG_vs_CT_Zodd_sand_2s"] < 0.05 and h5a["Z_odd_cond_rc_even6_sand"] > 0),
            "H5b": bool(ph["H5b_VCN_CA_vs_CT_Zodd_sand_2s"] < 0.05 and h5b["Z_odd_cond_rc_even6_sand"] > 0),
        }
        chk(f"P3-C {k} holm", ph == d["family_holm_p"])
        chk(f"P3-C {k} pass", dec == d["family_pass_at_005"] == exp_dec)
        total_tests += len(dec)
        total_pass += sum(dec.values())

    # P3-E (10 tests -> 5 PASS)
    p3e = loaded_json["results/p3e_causal_yeast_aid_confirmatory.json"]
    c1 = p3e["family_p3e_1_puzon_yeast"]["confirmatory"]
    ph1 = holm_round({
        "E1a_mph1_TCN_CG_vs_CT": c1["E1a_mph1_TCN_CG_vs_CT"]["p_1s_pos_t"],
        "E1b_mph1_TCN_CG_vs_CA": c1["E1b_mph1_TCN_CG_vs_CA"]["p_1s_pos_t"],
        "E1c_mph1_TCN_cond_RC_odd": c1["E1c_mph1_TCN_cond_RC_odd"]["p_cond_RC_odd"],
        "E1d_mph1_TCN_cond_off": c1["E1d_mph1_TCN_cond_off"]["p_cond_off"],
        "E1e_mph1_CG_vs_ung1_CT": c1["E1e_mph1_CG_vs_ung1_CT"]["p_1s_pos_t"],
    })
    dec1 = {
        "E1a": bool(ph1["E1a_mph1_TCN_CG_vs_CT"] < 0.05 and c1["E1a_mph1_TCN_CG_vs_CT"]["gamma_hat"] > 0),
        "E1b": bool(ph1["E1b_mph1_TCN_CG_vs_CA"] < 0.05 and c1["E1b_mph1_TCN_CG_vs_CA"]["gamma_hat"] > 0),
        "E1c": bool(ph1["E1c_mph1_TCN_cond_RC_odd"] < 0.05),
        "E1d": bool(ph1["E1d_mph1_TCN_cond_off"] < 0.05),
        "E1e": bool(ph1["E1e_mph1_CG_vs_ung1_CT"] < 0.05 and c1["E1e_mph1_CG_vs_ung1_CT"]["gamma_hat"] > 0),
    }
    chk("P3-E1 holm", ph1 == c1["family_holm_p"])
    chk("P3-E1 pass 5/5", dec1 == c1["family_pass_at_005"] == {"E1a": True, "E1b": True, "E1c": True, "E1d": True, "E1e": True})
    total_tests += len(dec1)
    total_pass += sum(dec1.values())

    c2 = p3e["family_p3e_2_taylor_yeast_deaminases"]["confirmatory"]
    ph2 = holm_round({
        "E2a_BY4741_AIDs_plus_A3Gs_CG_vs_CT": c2["E2a_BY4741_AIDs_plus_A3Gs_CG_vs_CT"]["p_1s_pos_t"],
        "E2b_BY4741_AIDs_alone_CG_vs_CT": c2["E2b_BY4741_AIDs_alone_CG_vs_CT"]["p_1s_pos_t"],
    })
    dec2 = {
        "E2a": bool(ph2["E2a_BY4741_AIDs_plus_A3Gs_CG_vs_CT"] < 0.05 and c2["E2a_BY4741_AIDs_plus_A3Gs_CG_vs_CT"]["gamma_hat"] > 0),
        "E2b": bool(ph2["E2b_BY4741_AIDs_alone_CG_vs_CT"] < 0.05 and c2["E2b_BY4741_AIDs_alone_CG_vs_CT"]["gamma_hat"] > 0),
    }
    chk("P3-E2 holm", ph2 == c2["family_holm_p"])
    chk("P3-E2 pass 0/2", dec2 == c2["family_pass_at_005"] == {"E2a": False, "E2b": False})
    total_tests += len(dec2)
    total_pass += sum(dec2.values())

    c3 = p3e["family_p3e_3_machado_bcell_aid"]["confirmatory"]
    ph3 = holm_round({
        "E3a_MemB_IG_WRC_CG_vs_CT": c3["E3a_MemB_IG_WRC_CG_vs_CT"]["p_1s_pos_t"],
        "E3b_MemB_GW_WRC_CG_vs_CA_sand": c3["E3b_MemB_GW_WRC_CG_vs_CA"]["p_1s_pos_sand"],
        "E3c_MemB_vs_NonAID_dd_CG_vs_CT": c3["E3c_MemB_vs_NonAID_WRC_dd"]["p_1s_pos_t"],
    })
    dec3 = {
        "E3a": bool(ph3["E3a_MemB_IG_WRC_CG_vs_CT"] < 0.05 and c3["E3a_MemB_IG_WRC_CG_vs_CT"]["gamma_hat"] > 0),
        "E3b": bool(ph3["E3b_MemB_GW_WRC_CG_vs_CA_sand"] < 0.05 and c3["E3b_MemB_GW_WRC_CG_vs_CA"]["Z_sand"] > 0),
        "E3c": bool(ph3["E3c_MemB_vs_NonAID_dd_CG_vs_CT"] < 0.05 and c3["E3c_MemB_vs_NonAID_WRC_dd"]["gamma_dd"] > 0),
    }
    chk("P3-E3 holm", ph3 == c3["family_holm_p"])
    chk("P3-E3 pass 0/3", dec3 == c3["family_pass_at_005"] == {"E3a": False, "E3b": False, "E3c": False})
    total_tests += len(dec3)
    total_pass += sum(dec3.values())

    chk("Total Phase 3 tests == 43 and PASS == 27", total_tests == 43 and total_pass == 27, f"got {total_pass}/{total_tests}")

    # 5. Validate post-hoc AUDIT 4 reproduction artifact (strict finite-only JSON; A4-S2, A4-S3)
    repro_path = RES / "p3_posthoc_audit4_repro.json"
    chk("p3_posthoc_audit4_repro.json exists", repro_path.exists())
    if repro_path.exists():
        def _reject_nonfinite(tok: str) -> None:
            raise ValueError(f"Non-finite JSON constant: {tok}")

        repro = json.loads(repro_path.read_text(), parse_constant=_reject_nonfinite)
        expected_sections = (
            "p3c_donor_concentration",
            "p3c_true_ytca_vs_rtca",
            "p3e_machado_checks",
            "p3e_puzon_checks",
            "primary_cr1_min_h_audit",
            "p3c_nanoseq_cross_chrom_donor_cr1",
        )
        for sec_k in expected_sections:
            chk(f"posthoc section {sec_k}", sec_k in repro)

        def _all_finite(obj: object) -> bool:
            if isinstance(obj, float):
                return math.isfinite(obj)
            if isinstance(obj, dict):
                return all(_all_finite(v) for v in obj.values())
            if isinstance(obj, list):
                return all(_all_finite(v) for v in obj)
            return True

        chk("posthoc JSON strictly finite", _all_finite(repro))

    # 6. Document token, steer-closure, & banned-phrase parity across STATUS.md, LAB_NOTEBOOK.md, HANDOFF_03_WEFT_REPAIR_AUDIT_4_PHASE3.md
    shared_tokens = [
        "34.64", "43.30", "27.07", "59.34",
        "0.6529", "1.793e-21", "815.86", "1211.12", "1.952",
        "0.4152", "0.5334", "33.23",
        "0.2452", "0.8099", "0.1577",
        "YTCN", "YTCW", "marginal",
        "89.5%", "2.77", "not evaluable", "inconclusive at this", "26/43", "p3_posthoc_audit4_repro",
    ]
    banned_phrases = [
        "sharp specificity boundary",
        "sharp deaminase/pathway specificity boundary",
        "genuine biological boundaries",
        "do not share the `b_23` switch",
        "null despite built-in positive controls",
        "proving `(+2,+3)` acts downstream",
        "20f12dae",
    ]
    docs_to_check = [
        ROOT / "STATUS.md",
        ROOT / "LAB_NOTEBOOK.md",
        DOCS / "HANDOFF_03_WEFT_REPAIR_AUDIT_4_PHASE3.md",
    ]
    for dp in docs_to_check:
        txt = dp.read_text()
        txt_lower = txt.lower()
        for tok in shared_tokens:
            chk(f"{dp.name} contains {tok}", tok in txt)
        chk(f"{dp.name} has p_2s=0.134", ("p_2s=0.134" in txt) or ("p_2s = 0.134" in txt))
        for bp in banned_phrases:
            chk(f"{dp.name} excludes '{bp}'", bp.lower() not in txt_lower)

    print(f"[PHASE 3 PARITY VERIFIER] {n_pass}/{n_pass + n_fail} checks PASSED.")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
