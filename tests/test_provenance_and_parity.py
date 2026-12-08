"""Provenance, SHA256 lock, and parity verifier tests."""
from __future__ import annotations

import subprocess
import sys
import unittest
from pathlib import Path

from weft_repair.paths import get_repo_root, get_scratch_dir, verify_sha256

SCRATCH_EXPECTED_SHA = {
    Path("petljak2022/41586_2022_4972_MOESM10_ESM/Table_S8_SBS.txt"): (
        "2fb5d95894edb9eb5fc3fdc56d36107fbf88929076e7b7dbf7ad5ee9e0744bca"
    ),
    Path("petljak2022/41586_2022_4972_MOESM3_ESM.xlsx"): (
        "f9e50e8987478ccff83557ab4815b20bb0108cdc159f98eeb6cb8daa2f674f01"
    ),
    Path("zou2021/ymn3ykkmyx-3/MutationData/denovo_subs_43genes.txt"): (
        "6531b537b8043baf037b7f3f6877858a583544838b667b566cbd788f51619039"
    ),
    Path("okseq_rfd/HeLa_S3_RFD.bw"): (
        "573ea12e703df874840c606b90a766a7b5e4efa5037a28065be41aa2b6fe653c"
    ),
    Path("okseq_rfd/GM06990_RFD.bw"): (
        "0667f01947619063409a61f34157299a639034aa43772ab6e3994c92edde0ec2"
    ),
}


class TestProvenanceAndParity(unittest.TestCase):
    def test_verify_vault_final_parity(self) -> None:
        root = get_repo_root()
        proc = subprocess.run(
            [sys.executable, str(root / "scripts" / "verify_vault_final_parity.py")],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stdout + "\n" + proc.stderr)
        self.assertIn("57/57 checks PASSED", proc.stdout)

    def test_verify_audit1_pass2_parity(self) -> None:
        root = get_repo_root()
        proc = subprocess.run(
            [sys.executable, str(root / "scripts" / "verify_audit1_pass2_parity.py")],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stdout + "\n" + proc.stderr)
        self.assertIn("105/105 checks PASSED", proc.stdout)

    def test_verify_phase3_parity(self) -> None:
        root = get_repo_root()
        proc = subprocess.run(
            [sys.executable, str(root / "scripts" / "verify_phase3_parity.py")],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stdout + "\n" + proc.stderr)
        self.assertIn("checks PASSED", proc.stdout)

    def test_verify_polbar_archive_parity(self) -> None:
        root = get_repo_root()
        proc = subprocess.run(
            [sys.executable, str(root / "scripts" / "verify_polbar_archive_parity.py")],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stdout + "\n" + proc.stderr)
        self.assertIn("checks PASSED", proc.stdout)

    def test_local_scratch_sha256_locks(self) -> None:
        scratch = get_scratch_dir()
        for rel_path, expected_sha in SCRATCH_EXPECTED_SHA.items():
            full_path = scratch / rel_path
            if full_path.exists():
                with self.subTest(file=str(rel_path)):
                    got = verify_sha256(full_path, expected_sha)
                    self.assertEqual(got, expected_sha)


if __name__ == "__main__":
    unittest.main()
