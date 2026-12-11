"""Unit test for the one-command germline projection example."""
from __future__ import annotations

import json
import subprocess
import sys
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]


class TestGermlineExample(unittest.TestCase):
    def test_synthetic_demo_reproduces_vcn_projection(self) -> None:
        script = REPO_ROOT / "examples" / "run_germline_projection.py"
        proc = subprocess.run(
            [sys.executable, str(script), "--synthetic-demo"],
            capture_output=True,
            text=True,
            check=True,
        )
        res = json.loads(proc.stdout)
        self.assertEqual(res["cohort"], "synthetic_vcn_demo")
        self.assertGreater(res["VCN_CG_vs_CT"]["Z_odd_cond_rc_even6_sand"], 3.0)
        self.assertGreater(res["VCN_CA_vs_CT"]["Z_odd_cond_rc_even6_sand"], 3.0)
        self.assertLess(abs(res["VCN_CG_vs_CA_secondary"]["Z_odd_cond_rc_even6_sand"]), 2.5)


if __name__ == "__main__":
    unittest.main()
