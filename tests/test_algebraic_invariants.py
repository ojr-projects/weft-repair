"""Algebraic invariants and scripts/weft_phys.py parity tests."""
from __future__ import annotations

import importlib.util
import math
import sys
import unittest
from pathlib import Path

import numpy as np

from weft_repair import phys

REPO_ROOT = Path(__file__).resolve().parents[1]


def _load_script_weft_phys():
    path = REPO_ROOT / "scripts" / "weft_phys.py"
    spec = importlib.util.spec_from_file_location("script_weft_phys", path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["script_weft_phys"] = mod
    spec.loader.exec_module(mod)
    return mod


class TestAlgebraicInvariants(unittest.TestCase):
    def test_v4_basis_and_marginal_orthogonality(self) -> None:
        Q = phys.Q_V4
        M = phys.M_MARG
        self.assertLess(float(np.max(np.abs(Q.T @ Q - np.eye(9)))), 1e-15)
        self.assertLess(float(np.max(np.abs(Q.T @ M))), 1e-15)

    def test_subspace_completeness(self) -> None:
        subs = phys.build_named_subspaces()
        P_diag = subs["V4_diag_3df"] @ subs["V4_diag_3df"].T
        P_off = subs["V4_off_6df"] @ subs["V4_off_6df"].T
        P_sym = subs["V4_off_sym_3df"] @ subs["V4_off_sym_3df"].T
        P_anti = subs["V4_off_anti_3df"] @ subs["V4_off_anti_3df"].T
        P_even = subs["V4_rc_even_6df"] @ subs["V4_rc_even_6df"].T
        P_odd = subs["V4_rc_odd_3df"] @ subs["V4_rc_odd_3df"].T

        self.assertLess(float(np.max(np.abs((P_diag + P_off) - np.eye(9)))), 1e-15)
        self.assertLess(float(np.max(np.abs((P_sym + P_anti) - P_off))), 1e-15)
        self.assertLess(float(np.max(np.abs((P_even + P_odd) - np.eye(9)))), 1e-15)

    def test_cos_id_wc_is_minus_one_third(self) -> None:
        subs = phys.build_named_subspaces()
        cos_val = float(subs["V4_id_1df"][:, 0] @ subs["V4_wc_1df"][:, 0])
        self.assertLess(abs(cos_val + 1.0 / 3.0), 1e-15)

    def test_rc_operator_eigenvalues_and_biophys_orthogonality(self) -> None:
        subs = phys.build_named_subspaces()
        Q = phys.Q_V4
        perm_rc = np.array([(3 - b) * 4 + (3 - a) for a in range(4) for b in range(4)], dtype=np.int64)
        R_op = Q.T @ Q[perm_rc, :]

        B_even = subs["V4_rc_even_6df"]
        B_odd = subs["V4_rc_odd_3df"]
        self.assertLess(float(np.max(np.abs(R_op @ B_even - B_even))), 1e-15)
        self.assertLess(float(np.max(np.abs(R_op @ B_odd + B_odd))), 1e-15)

        for name, mat in phys.BIOPHYS_TABLES.items():
            v = phys.project_table_to_v4(mat, normalize=True)
            odd_norm = float(np.linalg.norm(B_odd.T @ v))
            self.assertLess(odd_norm, 1e-14, msg=f"{name} leaked into RC-odd: {odd_norm}")

    def test_conditional_identity_on_nonuniform_table(self) -> None:
        rng = np.random.default_rng(12345)
        # Non-uniform stratum tables with nonzero off-diagonal Fisher structure
        p0 = np.array([
            [180, 90, 60, 120],
            [75, 210, 45, 95],
            [50, 80, 190, 110],
            [130, 65, 85, 220],
        ], dtype=np.float64)
        delta = rng.normal(0.0, 0.25, size=(4, 4))
        p1 = p0 * np.exp(delta)
        n0 = np.round(p0 * 3.0)
        n1 = np.round(p1 * 2.5)

        res = phys.score_and_fisher_2sample([n0, n0 * 0.7], [n1, n1 * 1.1])
        U, I_mat = res["U"], res["I"]
        subs = phys.build_named_subspaces()
        B_odd = subs["V4_rc_odd_3df"]
        B_even = subs["V4_rc_even_6df"]

        t9 = float(res["T9_score"])
        t_cond_odd = phys.conditional_subspace_test(U, I_mat, B_odd)["T"]
        t_marg_even = phys.project_subspace_test(U, I_mat, B_even)["T"]
        self.assertLess(abs((t_cond_odd + t_marg_even) - t9), 1e-11)

    def test_factorial_dd_matches_64x64_schur_complement(self) -> None:
        rng = np.random.default_rng(20261204)
        alpha = rng.normal(0, 0.4, (4, 4))
        beta = rng.normal(0, 0.3, (2, 4, 4))
        gamma = rng.normal(0, 0.3, (2, 4, 4))
        delta = rng.normal(0, 0.3, (2, 2, 4))
        eps = rng.normal(0, 0.3, (2, 2, 4))
        mu = np.zeros((2, 2, 4, 4), dtype=np.float64)
        for c in range(2):
            for g in range(2):
                for a in range(4):
                    for b in range(4):
                        mu[c, g, a, b] = 50.0 * math.exp(
                            alpha[a, b] + beta[c, a, b] + gamma[g, a, b] + delta[c, g, a] + eps[c, g, b]
                        )

        Z_target = np.zeros((64, 9), dtype=np.float64)
        Z_target[48:64, :] = phys.Q_V4
        nuis_cols = []
        for c in range(2):
            for ab in range(16):
                col = np.zeros((2, 2, 16))
                col[c, :, ab] = 1.0
                nuis_cols.append(col.reshape(64))
        for g in range(2):
            for ab in range(16):
                col = np.zeros((2, 2, 16))
                col[:, g, ab] = 1.0
                nuis_cols.append(col.reshape(64))
        for c in range(2):
            for g in range(2):
                for k in range(7):
                    col = np.zeros((2, 2, 16))
                    col[c, g, :] = phys.M_MARG[:, k]
                    nuis_cols.append(col.reshape(64))
        U_svd, s_svd, _ = np.linalg.svd(np.column_stack(nuis_cols), full_matrices=False)
        X_nuis = U_svd[:, : int(np.sum(s_svd > 1e-10))]

        w64 = mu.reshape(64)
        I_tt = (Z_target.T * w64) @ Z_target
        I_tn = (Z_target.T * w64) @ X_nuis
        I_nn = (X_nuis.T * w64) @ X_nuis
        I_schur = I_tt - I_tn @ np.linalg.solve(I_nn, I_tn.T)
        I_schur = 0.5 * (I_schur + I_schur.T)

        dd = phys.score_and_fisher_factorial_dd([mu[0, 0]], [mu[0, 1]], [mu[1, 0]], [mu[1, 1]])
        self.assertLess(float(np.max(np.abs(dd["I"] - I_schur))), 1e-11)

    def test_rank_zero_tables_safe_fallback(self) -> None:
        z4 = np.zeros((4, 4), dtype=np.float64)
        res2 = phys.score_and_fisher_2sample([z4], [z4])
        self.assertEqual(res2["df_eff"], 0)
        self.assertEqual(res2["T9_score"], 0.0)
        self.assertEqual(res2["p_T9"], 1.0)

        res_dd = phys.score_and_fisher_factorial_dd([z4], [z4], [z4], [z4])
        self.assertEqual(res_dd["df_eff"], 0)
        self.assertEqual(res_dd["T9_score"], 0.0)
        self.assertEqual(res_dd["p_T9"], 1.0)

        subs = phys.build_named_subspaces()
        p_res = phys.project_subspace_test(res2["U"], res2["I"], subs["V4_rc_odd_3df"])
        c_res = phys.conditional_subspace_test(res2["U"], res2["I"], subs["V4_rc_odd_3df"])
        self.assertEqual(p_res["T"], 0.0)
        self.assertEqual(p_res["p"], 1.0)
        self.assertEqual(c_res["T"], 0.0)
        self.assertEqual(c_res["p"], 1.0)

    def test_parity_with_scripts_weft_phys(self) -> None:
        swp = _load_script_weft_phys()
        rng = np.random.default_rng(777)
        seqs = rng.integers(0, 4, size=(400, 6), dtype=np.uint8)
        grp = rng.integers(0, 2, size=400, dtype=np.int64)
        cond = rng.integers(0, 2, size=400, dtype=np.int64)
        strata = rng.integers(0, 3, size=400, dtype=np.int64)

        t0_a, t1_a = phys.build_stratified_2sample_tables(seqs, grp, strata, 1, 2)
        t0_b, t1_b = swp.build_stratified_2sample_tables(seqs, grp, strata, 1, 2)
        r_a = phys.score_and_fisher_2sample(t0_a, t1_a)
        r_b = swp.score_and_fisher_2sample(t0_b, t1_b)
        self.assertLess(float(np.max(np.abs(r_a["U"] - r_b["U"]))), 1e-13)
        self.assertLess(float(np.max(np.abs(r_a["I"] - r_b["I"]))), 1e-13)
        self.assertLess(abs(r_a["T9_score"] - r_b["T9_score"]), 1e-13)

        f_a = phys.build_stratified_factorial_tables(seqs, cond, grp, strata, 1, 2)
        f_b = swp.build_stratified_factorial_tables(seqs, cond, grp, strata, 1, 2)
        dd_a = phys.score_and_fisher_factorial_dd(*f_a)
        dd_b = swp.score_and_fisher_factorial_dd(*f_b)
        self.assertLess(float(np.max(np.abs(dd_a["U"] - dd_b["U"]))), 1e-13)
        self.assertLess(float(np.max(np.abs(dd_a["I"] - dd_b["I"]))), 1e-13)

        subs = phys.build_named_subspaces()
        B_odd = subs["V4_rc_odd_3df"]
        self.assertLess(
            abs(
                phys.project_subspace_test(r_a["U"], r_a["I"], B_odd)["T"]
                - swp.project_subspace_test(r_b["U"], r_b["I"], B_odd)["T"]
            ),
            1e-13,
        )
        self.assertLess(
            abs(
                phys.conditional_subspace_test(r_a["U"], r_a["I"], B_odd)["T"]
                - swp.conditional_subspace_test(r_b["U"], r_b["I"], B_odd)["T"]
            ),
            1e-13,
        )

        steps = [(0, 1), (1, 2), (2, 3), (3, 4)]
        k_a = phys.kirchhoff_multistep_test(seqs, grp, strata, steps, template_4x4=phys.SANTALUCIA_DG37)
        k_b = swp.kirchhoff_multistep_test(seqs, grp, strata, steps, template_4x4=swp.SANTALUCIA_DG37)
        self.assertLess(abs(k_a["T_joint"] - k_b["T_joint"]), 1e-13)
        self.assertLess(abs(k_a["Z_pooled_1df"] - k_b["Z_pooled_1df"]), 1e-13)


if __name__ == "__main__":
    unittest.main()
