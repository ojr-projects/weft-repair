#!/usr/bin/env python3
"""verify_vault_final_parity.py — Standalone SHA256 & VAULT_FINAL Parity Verifier (T03-S32(6)).

Verifies in the standalone `weft-repair` repository:
  1. Exact SHA256 locks on frozen scripts (`v03`, `v04`) and frozen template (`v01`).
  2. All 9/9 `VAL_DEV` and 9/9 `VAULT_FINAL` primary decisions and headline metrics in JSON.
  3. Exact substring presence of key `VAULT_FINAL` numbers in `README.md`, `STATUS.md`, and `LAB_NOTEBOOK.md`.
"""
from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"

LOCKED_SHA256 = {
    ROOT / "scripts" / "v03_val_dev_confirmatory.py": "1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee",
    ROOT / "scripts" / "v04_vault_final_confirmatory.py": "dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6",
    RES / "v01_frozen_dev_sbs2_sbs13_template.json": "9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe",
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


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

    # 1. Frozen SHA256 locks
    for p, expected in LOCKED_SHA256.items():
        got = sha256_file(p)
        chk(f"SHA256 {p.name}", got == expected, f"got={got} expected={expected}")

    # 2. VAL_DEV 9/9 PASS
    v03 = json.loads((RES / "v03_val_dev_confirmatory.json").read_text())
    chk("VAL_DEV F1 5/5", all(v03["family1_pcawg_somatic"]["family1_pass_at_005"].values()))
    chk("VAL_DEV F2 4/4", all(v03["family2_1000g_germline"]["family2_pass_at_005"].values()))

    # 3. VAULT_FINAL 9/9 PASS + exact key metrics
    v04 = json.loads((RES / "v04_vault_final_confirmatory.json").read_text())
    f1 = v04["family1_nonpcawg_wgs"]
    f2 = v04["family2_1000g_chr20"]
    chk("VAULT_FINAL F1 5/5", all(f1["family1_pass_at_005"].values()))
    chk("VAULT_FINAL F2 4/4", all(f2["family2_pass_at_005"].values()))
    chk("VAULT_FINAL n_snvs", f1["n_snvs"] == 367933)
    chk("VAULT_FINAL n_samples", f1["n_donors"] == 307)
    chk("VAULT_FINAL H1a gamma", abs(f1["H1a_causal_triangle_CG_vs_CA"]["gamma_hat"] - 0.6375) < 1e-4)
    chk("VAULT_FINAL H1a K_inf", f1["H1a_causal_triangle_CG_vs_CA"]["K_inf_donors"] == 78)
    chk("VAULT_FINAL H1a K_eff", abs(f1["H1a_causal_triangle_CG_vs_CA"]["K_eff_donors"] - 19.18) < 1e-2)
    chk("VAULT_FINAL H1b gamma", abs(f1["H1b_causal_triangle_CA_vs_CT_upper025"]["gamma_hat"] - 0.1052) < 1e-4)
    chk("VAULT_FINAL H2a T", abs(f1["H2a_cond_RC_odd_given_even"]["T_cond_RC_odd_3df_given_even"] - 798.25) < 1e-2)
    chk("VAULT_FINAL H2b T", abs(f1["H2b_cond_off_given_diag"]["T_cond_off_6df_given_diag"] - 1399.65) < 1e-2)
    chk("VAULT_FINAL H3 dg", abs(f1["H3_RFD_TOST_equivalence"]["gamma_lag_minus_lead"] - (-0.0356)) < 1e-4)
    chk("VAULT_FINAL chr20 N", f2["n_pass_noncpg_snvs"] == 785829)
    chk("VAULT_FINAL H4a T3", abs(f2["H4a_m5m4_biophys"]["T_dG_Roll_Twist_3df_sand"] - 22.66) < 1e-2)
    chk("VAULT_FINAL H4b T9", abs(f2["H4b_m5m3_palindromic"]["T9_sand"] - 105.98) < 1e-2)
    chk("VAULT_FINAL H5a Z", abs(f2["H5a_VCN_CG_vs_CT"]["Z_odd_cond_rc_even6_sand"] - 7.05) < 1e-2)
    chk("VAULT_FINAL H5b Z", abs(f2["H5b_VCN_CA_vs_CT"]["Z_odd_cond_rc_even6_sand"] - 6.95) < 1e-2)

    # 4. Document token parity across README.md, STATUS.md, LAB_NOTEBOOK.md
    tokens = [
        "0.6375", "5.058e-36", "0.1052", "1.681e-7", "798.25", "1399.65",
        "-0.0356", "5.046e-13", "22.66", "105.98", "+7.05", "+6.95",
    ]
    for doc_name in ("README.md", "STATUS.md", "LAB_NOTEBOOK.md"):
        txt = (ROOT / doc_name).read_text()
        for tok in tokens:
            chk(f"{doc_name} contains {tok}", tok in txt)

    print(f"[WEFT-REPAIR VERIFIER] {n_pass}/{n_pass + n_fail} checks PASSED.")
    return 0 if n_fail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
