"""Unit tests for weft_repair.inference and Kirchhoff Order-1 invariance."""
from __future__ import annotations

import math
import unittest

import numpy as np

from weft_repair import inference as inf
from weft_repair import phys


class TestInference(unittest.TestCase):
    def test_holm_bonferroni(self) -> None:
        raw = {"a": 0.01, "b": 0.04, "c": 0.03, "d": 0.60}
        adj = inf.holm_bonferroni(raw)
        # Sorted order: a (0.01*4=0.04), c (0.03*3=0.09), b (0.04*2=0.08 -> monotone 0.09), d (0.60*1=0.60)
        self.assertAlmostEqual(adj["a"], 0.04, places=12)
        self.assertAlmostEqual(adj["c"], 0.09, places=12)
        self.assertAlmostEqual(adj["b"], 0.09, places=12)
        self.assertAlmostEqual(adj["d"], 0.60, places=12)
        self.assertEqual(inf.holm_bonferroni({"x": 0.9})["x"], 0.9)
        self.assertEqual(inf.holm_bonferroni({}), {})

    def test_cr1_cluster_1df_small_and_mc(self) -> None:
        # K_inf < 2 safe fallback
        res_small = inf.cr1_cluster_1df(np.array([2.0, 1.0]), np.array([4.0, 0.0]))
        self.assertTrue(res_small["too_few_clusters"])
        self.assertEqual(res_small["K_inf"], 1)
        self.assertEqual(res_small["p_1s_pos"], 1.0)

        # Exact 2^6 sign-flip: all positive -> p == 1/64
        u6 = np.array([3.0, 4.0, 2.5, 5.0, 3.5, 4.5])
        h6 = np.array([4.0, 5.0, 3.0, 6.0, 4.0, 5.0])
        res6 = inf.cr1_cluster_1df(u6, h6, exact_signflip_max_k=20)
        self.assertFalse(res6["too_few_clusters"])
        self.assertEqual(res6["K_inf"], 6)
        self.assertEqual(res6["n_pos"], 6)
        self.assertEqual(res6["signflip_mode"], "exact_2^6")
        self.assertAlmostEqual(res6["p_signflip_1s_pos"], 1.0 / 64.0, places=12)
        self.assertGreaterEqual(res6["se_conservative"], res6["se_model"])
        expected_keff = (h6.sum() ** 2) / np.sum(h6 ** 2)
        self.assertAlmostEqual(res6["K_eff"], expected_keff, places=12)

        # MC mode for K=25
        u25 = np.full(25, 4.0)
        h25 = np.full(25, 5.0)
        res25 = inf.cr1_cluster_1df(u25, h25, exact_signflip_max_k=20, n_mc=500, seed=42)
        self.assertEqual(res25["signflip_mode"], "mc_B500")
        self.assertAlmostEqual(res25["p_signflip_1s_pos"], 1.0 / 501.0, places=12)

    def test_cr1_cluster_1df_relative_dust_floor(self) -> None:
        # 1 real cluster + 14 floating-point dust clusters -> too_few_clusters=True, K_inf=1
        u_one = np.concatenate([[2.0], np.full(14, 1e-16)])
        h_one = np.concatenate([[1.0], np.full(14, 1e-16)])
        r_one = inf.cr1_cluster_1df(u_one, h_one)
        self.assertTrue(r_one["too_few_clusters"])
        self.assertEqual(r_one["K_inf"], 1)

        # 6 real clusters + 10 relative-dust clusters (1e-15 * max_h) -> K_inf=6, identical gamma_hat
        u_real = np.array([1.2, 1.5, 0.9, 1.8, 1.1, 1.4])
        h_real = np.array([2.0, 2.5, 1.5, 3.0, 2.0, 2.5])
        r_clean = inf.cr1_cluster_1df(u_real, h_real)
        u_mix = np.concatenate([u_real, np.full(10, 1e-14)])
        h_mix = np.concatenate([h_real, np.full(10, 3.0 * 1e-15)])
        r_mix = inf.cr1_cluster_1df(u_mix, h_mix)
        self.assertFalse(r_mix["too_few_clusters"])
        self.assertEqual(r_mix["K_inf"], 6)
        self.assertAlmostEqual(r_mix["gamma_hat"], r_clean["gamma_hat"], places=12)
        self.assertAlmostEqual(r_mix["se_conservative"], r_clean["se_conservative"], places=12)

        # All-dust array -> too_few_clusters=True, K_inf=0
        r_dust = inf.cr1_cluster_1df(np.full(10, 1e-16), np.full(10, 1e-16))
        self.assertTrue(r_dust["too_few_clusters"])
        self.assertEqual(r_dust["K_inf"], 0)

        # Legitimate small-scale cohort (h_k ~ 1e-8 > abs_h_floor=1e-14) -> all 6 retained
        r_small_scale = inf.cr1_cluster_1df(u_real * 1e-8, h_real * 1e-8)
        self.assertFalse(r_small_scale["too_few_clusters"])
        self.assertEqual(r_small_scale["K_inf"], 6)
        self.assertAlmostEqual(r_small_scale["gamma_hat"], r_clean["gamma_hat"], places=12)

    def test_tost_equivalence(self) -> None:
        # Centered inside margin -> passes
        r_pass = inf.tost_equivalence(0.01, 0.05, margin=0.30)
        self.assertLess(r_pass["p_tost"], 1e-6)
        self.assertLess(r_pass["ci95"][0], 0.01)
        self.assertGreater(r_pass["ci95"][1], 0.01)

        # At the margin boundary -> p_tost ~ 0.5
        r_edge = inf.tost_equivalence(0.30, 0.05, margin=0.30)
        self.assertAlmostEqual(r_edge["p_upper"], 0.5, places=6)
        self.assertAlmostEqual(r_edge["p_tost"], 0.5, places=6)

        # Student-t reference mode
        r_t = inf.tost_equivalence(0.0, 0.05, margin=0.30, df=15)
        self.assertAlmostEqual(r_t["p_lower"], r_t["p_upper"], places=12)
        self.assertEqual(r_t["secondary_2s_p_zero"], 1.0)

    def test_block_sandwich_subspace_and_conditional_z(self) -> None:
        rng = np.random.default_rng(999)
        subs = phys.build_named_subspaces()
        B_phys3 = phys.build_biophys_subspaces()["phys_dG_Roll_Twist_3df"]
        B_even = subs["V4_rc_even_6df"]
        b_odd = subs["V4_rc_odd_3df"][:, 0]

        # Build positive-definite Fisher I_tot and block scores U_blocks
        I_tot = np.diag([100.0] * 9)
        U_blocks = rng.normal(0.0, 1.0, size=(50, 9))
        U_blocks[:, 0] += 0.5  # signal in RC-even
        U_blocks[:, 5] += 0.6
        U_blocks[:, 6] -= 0.6  # signal in b_odd = (RK - KR)/sqrt2

        s_res = inf.block_sandwich_subspace_test(U_blocks, I_tot, B_phys3)
        self.assertEqual(s_res["df"], 3)
        self.assertGreater(s_res["T_sand"], 0.0)

        z_res = inf.block_sandwich_conditional_z(U_blocks, I_tot, b_odd, B_even)
        # Doubling block correlation (clustering blocks in pairs) should inflate se_sand and shrink |Z_sand|
        U_paired = U_blocks[0::2] + U_blocks[1::2]
        z_paired = inf.block_sandwich_conditional_z(U_paired, I_tot, b_odd, B_even)
        self.assertAlmostEqual(z_res["alpha"], z_paired["alpha"], places=12)
        self.assertGreater(abs(z_paired["Z_sand"]), 0.0)
        # With positive intra-pair correlation from constant mean shift, paired SE >= unpaired SE
        self.assertGreaterEqual(z_paired["se_sand"], z_res["se_sand"])
        self.assertLessEqual(abs(z_paired["Z_sand"]), abs(z_res["Z_sand"]) + 1e-12)

    def test_kirchhoff_multistep_order1_null_calibration(self) -> None:
        rng = np.random.default_rng(2026)
        N = 4000
        # Strong marginal Order-1 position bias, zero Order-2 interaction
        probs = np.array([
            [0.45, 0.15, 0.25, 0.15],
            [0.10, 0.40, 0.20, 0.30],
            [0.35, 0.15, 0.35, 0.15],
            [0.20, 0.30, 0.10, 0.40],
            [0.40, 0.20, 0.20, 0.20],
        ])
        seqs = np.column_stack([rng.choice(4, size=N, p=probs[p]) for p in range(5)]).astype(np.uint8)
        # Group depends strongly on Order-1 bases at positions 1 and 3, zero Order-2
        logit_g = 0.8 * (seqs[:, 1] == 0) - 0.9 * (seqs[:, 3] == 2)
        p_g = 1.0 / (1.0 + np.exp(-logit_g))
        grp = rng.binomial(1, p_g).astype(np.int64)
        strata = np.zeros(N, dtype=np.int64)
        steps = [(0, 1), (1, 2), (2, 3), (3, 4)]

        res = phys.kirchhoff_multistep_test(seqs, grp, strata, steps, template_4x4=phys.SANTALUCIA_DG37)
        self.assertEqual(res["df_joint"], 4)
        self.assertTrue(math.isfinite(res["T_joint"]))
        self.assertLess(res["T_joint"], 25.0)
        self.assertLess(abs(res["Z_pooled_1df"]), 4.0)


if __name__ == "__main__":
    unittest.main()
