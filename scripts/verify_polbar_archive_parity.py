#!/usr/bin/env python3
"""verify_polbar_archive_parity.py — Standalone PolBar (Track 11) Frozen Archive Parity Verifier.

Verifies the absorbed Track 11 (`11_weft_polbar` / `WEFT-PolBar`) archive in `polbar/` and `docs/audit/`:
  1. All 14 SHA256 digests in `polbar/results/vault_final_audit3_prerun_digests.txt` match verbatim.
  2. `polbar/results/vault_final_audit3_prerun_digests.txt` matches its PRE_MERGE_DETAILS lock.
  3. Runtime SHA256 consistency inside `val_dev_audit2_results.json` and `vault_final_audit3_results.json`.
  4. Intentional separation of `polbar/scripts/weft_phys_ref.py` from `scripts/weft_phys.py`.
  5. Zero NaN/Inf values across all JSON files in `polbar/results/`.
  6. Exact VAL_DEV and VAULT_FINAL confirmatory decision counts and headline metrics.
  7. Complete Track 11 audit handoffs, archived `AUDIT_LOG`, and archived `LAB_NOTEBOOK`.
"""
from __future__ import annotations

import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
POLBAR = ROOT / "polbar"
AUDIT = ROOT / "docs" / "audit"

DIGESTS_FILE_SHA256 = "c3e5dfbf1a6072fbb26991aa5f010c8ed7ba4a9ac34fb4160849506863cdc04f"
EXPECTED_WEFT_PHYS_REF_SHA256 = "1fa3e4d3fd4af1b9e6b8c8f43c272e8c00956710c09a9ef39c5ec08502cb85f1"
EXPECTED_WEFT_PHYS_REPAIR_SHA256 = "d061fdb4bcfe5747093fe1bae02e0678df0bfbc29d74265680253fed541da3f4"

HANDOFF_FILES = [
    "HANDOFF_11_WEFT_POLBAR_AUDIT_1.md",
    "HANDOFF_11_WEFT_POLBAR_AUDIT_1_PASS2.md",
    "HANDOFF_11_WEFT_POLBAR_AUDIT_1_PASS3.md",
    "HANDOFF_11_WEFT_POLBAR_AUDIT_2.md",
    "HANDOFF_11_WEFT_POLBAR_VAULT_PREUNSEAL.md",
    "HANDOFF_11_WEFT_POLBAR_AUDIT_3.md",
]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def find_nonfinite(obj: object, prefix: str = "") -> list[str]:
    bad: list[str] = []
    if isinstance(obj, float):
        if not math.isfinite(obj):
            bad.append(f"{prefix}={obj}")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            bad.extend(find_nonfinite(v, f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(obj, list):
        for idx, v in enumerate(obj):
            bad.extend(find_nonfinite(v, f"{prefix}[{idx}]"))
    return bad


def map_digest_path(rel_in_hillclimb: str) -> Path:
    prefix_track = "workspaces/tier2_lab/11_weft_polbar/"
    if rel_in_hillclimb.startswith(prefix_track):
        return POLBAR / rel_in_hillclimb[len(prefix_track) :]
    if rel_in_hillclimb == "scratch/tier2_lab/11_weft_polbar/hg19_bilateral_opp_cache.npz":
        return POLBAR / "cache" / "hg19_bilateral_opp_cache.npz"
    raise ValueError(f"Unexpected path in PolBar digests manifest: {rel_in_hillclimb}")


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

    # 1. Digests manifest lock + all 14 SHA256 digests
    digests_path = POLBAR / "results" / "vault_final_audit3_prerun_digests.txt"
    chk("Digests file exists", digests_path.is_file())
    if digests_path.is_file():
        chk(
            "Digests file SHA256 lock",
            sha256_file(digests_path) == DIGESTS_FILE_SHA256,
            sha256_file(digests_path),
        )
        entries = []
        for raw in digests_path.read_text().splitlines():
            line = raw.strip()
            if not line or line.startswith("#") or "  " not in line:
                continue
            expected_sha, rel_path = line.split("  ", 1)
            entries.append((expected_sha.strip(), rel_path.strip()))
        chk("14 entries in prerun digests", len(entries) == 14, f"got={len(entries)}")
        for expected_sha, rel_path in entries:
            local_path = map_digest_path(rel_path)
            exists = local_path.is_file()
            chk(f"Exists {local_path.relative_to(ROOT)}", exists)
            if exists:
                got_sha = sha256_file(local_path)
                chk(
                    f"SHA256 {local_path.relative_to(ROOT)}",
                    got_sha == expected_sha,
                    f"got={got_sha} expected={expected_sha}",
                )

    # 2. Intentional separation of weft_phys_ref.py vs scripts/weft_phys.py
    ref_phys = POLBAR / "scripts" / "weft_phys_ref.py"
    repair_phys = ROOT / "scripts" / "weft_phys.py"
    chk("weft_phys_ref SHA256", sha256_file(ref_phys) == EXPECTED_WEFT_PHYS_REF_SHA256)
    chk("scripts/weft_phys SHA256", sha256_file(repair_phys) == EXPECTED_WEFT_PHYS_REPAIR_SHA256)
    chk("weft_phys_ref != scripts/weft_phys", sha256_file(ref_phys) != sha256_file(repair_phys))

    # 3. Runtime SHA256 consistency + finite floats across all polbar/results/*.json
    json_files = sorted((POLBAR / "results").glob("*.json"))
    chk("At least 13 PolBar JSON files", len(json_files) >= 13, f"got={len(json_files)}")
    for jp in json_files:
        data = json.loads(jp.read_text())
        bad = find_nonfinite(data)
        chk(f"Zero NaN/Inf in {jp.name}", len(bad) == 0, str(bad[:3]))

    # 4. VAL_DEV & VAULT_FINAL confirmatory parity
    vd = json.loads((POLBAR / "results" / "val_dev_audit2_results.json").read_text())
    vf = json.loads((POLBAR / "results" / "vault_final_audit3_results.json").read_text())

    frozen_v03b_sha = sha256_file(POLBAR / "results" / "frozen_dev_params_v03b.json")
    chk(
        "VAL_DEV frozen_dev_params_sha256 matches v03b",
        vd["frozen_dev_params_sha256"] == frozen_v03b_sha,
    )
    rt = vf["runtime_input_sha256"]
    chk(
        "VAULT_FINAL runtime run_vault_final_audit3.py SHA256",
        rt["run_vault_final_audit3.py"] == sha256_file(POLBAR / "scripts" / "run_vault_final_audit3.py"),
    )
    chk(
        "VAULT_FINAL runtime frozen_dev_params_v03b.json SHA256",
        rt["frozen_dev_params_v03b.json"] == frozen_v03b_sha,
    )
    chk(
        "VAULT_FINAL runtime hg19_bilateral_opp_cache.npz SHA256",
        rt["hg19_bilateral_opp_cache.npz"] == sha256_file(POLBAR / "cache" / "hg19_bilateral_opp_cache.npz"),
    )

    chk("VAL_DEV nestedness n_checks == 89", vd["nestedness_audit"]["n_checks"] == 89)
    chk("VAL_DEV nestedness failures == 0", vd["nestedness_audit"]["failures"] == 0)
    chk("VAL_DEV H1a == 7/7", (vd["pcawg"]["H1a_class_arms"]["pass_count"], vd["pcawg"]["H1a_class_arms"]["total"]) == (7, 7))
    chk("VAL_DEV H1b == 3/4", (vd["pcawg"]["H1b_purity_arms"]["pass_count"], vd["pcawg"]["H1b_purity_arms"]["total"]) == (3, 4))
    chk("VAL_DEV H1c == 5/5", (vd["pcawg"]["H1c_single_trinuc_arms"]["pass_count"], vd["pcawg"]["H1c_single_trinuc_arms"]["total"]) == (5, 5))
    chk("VAL_DEV H2 == 4/4", (vd["pcawg"]["H2_unseen_donor_gamma_te"]["pass_count"], vd["pcawg"]["H2_unseen_donor_gamma_te"]["total"]) == (4, 4))
    chk("VAL_DEV H3 rho == 0.325 (PASS=False)", vd["pcawg"]["H3_polarity_correlation"]["spearman_rho"] == 0.325 and vd["pcawg"]["H3_polarity_correlation"]["pass"] is False)
    chk("VAL_DEV H4 == 5/5 PASS", (vd["H4_1000g_sbs5_transfer"]["pass_count"], vd["H4_1000g_sbs5_transfer"]["total"], vd["H4_1000g_sbs5_transfer"]["pass"]) == (5, 5, True))

    chk("VAULT_FINAL nestedness n_checks == 90", vf["nestedness_audit"]["n_checks"] == 90)
    chk("VAULT_FINAL nestedness failures == 0", vf["nestedness_audit"]["failures"] == 0)
    chk("VAULT_FINAL H1a == 6/7 PASS", (vf["nonpcawg"]["H1a_class_arms"]["pass_count"], vf["nonpcawg"]["H1a_class_arms"]["total"], vf["nonpcawg"]["H1a_class_arms"]["pass"]) == (6, 7, True))
    chk("VAULT_FINAL H1b == 3/3 PASS", (vf["nonpcawg"]["H1b_purity_arms"]["pass_count"], vf["nonpcawg"]["H1b_purity_arms"]["total"], vf["nonpcawg"]["H1b_purity_arms"]["pass"]) == (3, 3, True))

    claim_arms = vf["nonpcawg"]["H1b_purity_arms"]["claim_arms"]
    expected_h1b = {
        "SBS17b T>G__p23": (1.0473, 0.6825),
        "SBS13 C>G__p23": (1.0399, 0.73),
        "SBS2 C>T__p23": (0.9577, 0.6514),
    }
    for arm, (exp_r, exp_mix) in expected_h1b.items():
        d = claim_arms[arm]
        chk(
            f"VAULT_FINAL H1b {arm} obs_R/mix_exp_R/pass",
            d["matched_D95_purity"]["R_proj_matched"] == exp_r
            and d["runtime_calibrated_mixture_oracle"]["max_expected_R_proj"] == exp_mix
            and d["pass"] is True,
        )

    chk("VAULT_FINAL H1c == 5/5 PASS", (vf["nonpcawg"]["H1c_single_trinuc_arms"]["pass_count"], vf["nonpcawg"]["H1c_single_trinuc_arms"]["total"], vf["nonpcawg"]["H1c_single_trinuc_arms"]["pass"]) == (5, 5, True))
    chk("VAULT_FINAL H2 == 4/4 PASS", (vf["nonpcawg"]["H2_unseen_sample_gamma_te"]["pass_count"], vf["nonpcawg"]["H2_unseen_sample_gamma_te"]["total"], vf["nonpcawg"]["H2_unseen_sample_gamma_te"]["pass"]) == (4, 4, True))
    chk("VAULT_FINAL H3 withdrawn", vf["nonpcawg"]["H3_polarity_correlation"]["status"] == "OMITTED_WITHDRAWN_POST_VAL_DEV")
    chk("VAULT_FINAL H4 == 5/5 PASS", (vf["H4_1000g_chr20_sbs5_transfer"]["pass_count"], vf["H4_1000g_chr20_sbs5_transfer"]["total"], vf["H4_1000g_chr20_sbs5_transfer"]["pass"]) == (5, 5, True))

    # 5. Track 11 audit provenance files
    for hf in HANDOFF_FILES:
        chk(f"Audit handoff {hf}", (AUDIT / hf).is_file())
    audit_archive = AUDIT / "AUDIT_LOG_TRACK11_ARCHIVE.md"
    chk("AUDIT_LOG_TRACK11_ARCHIVE.md exists", audit_archive.is_file())
    if audit_archive.is_file():
        txt = audit_archive.read_text()
        for tok in ("T11-S30", "T11-S31", "T11-S32", "AUDIT 3"):
            chk(f"AUDIT_LOG_TRACK11_ARCHIVE contains {tok}", tok in txt)

    chk("polbar/PRE_MERGE_DETAILS.md exists", (POLBAR / "PRE_MERGE_DETAILS.md").is_file())
    chk("polbar/LAB_NOTEBOOK_TRACK11_ARCHIVE.md exists", (POLBAR / "LAB_NOTEBOOK_TRACK11_ARCHIVE.md").is_file())

    print(f"Summary: {n_pass}/{n_pass + n_fail} checks PASSED")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
