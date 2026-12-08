# Independent M4 Big-Picture Sense Check (`review_m4_neon.md`)

**Reviewer Role:** Clean-context independent Neon scientific reviewer (Mode C Stage M4, `docs/MANUSCRIPT_PROTOCOL.md`)  
**Documents Audited:** `manuscript/draft.md`, `manuscript/FIGURE_SPEC.md` (§2 & 20 discrepancies), `manuscript/outline.md`

---

## Executive Verdict

**Verdict: REVISE PRIOR TO M5 (Scientifically Strong, Needs Narrative Unification, Enclosure Hygiene, and Discrepancy Reconciliation)**

The core science of this manuscript is compelling and unusually rigorous: uniting fast genome-wide $4^k$ scanning (`weft`) with the parameter-free $V_4$ `RC-even`/`RC-odd` decomposition and formal mixture falsification delivers a coherent, memorable mechanistic story across cancer, germline/DNM, normal epithelium, and yeast genetics. The honesty around negative results, power boundaries, shared cohorts, and the `POG570 v1 -> v2_strandfix` bug is exemplary.

However, as a first-pass draft (`draft.md`), the paper does **not yet read fully like one seamless flagship paper**. Internal track/audit nomenclature (`AUDIT 1–4`, `Track P3-C/E`, `T03-S32`, `T11-S27`, `Fable E28–E29`, `26/43 -> 27/43`) leaks out of Methods §4.1 into the Introduction and Results; hypothesis IDs (`H1a`, `H1b`, `H3`, `H4`) collide across §2.2 and §§2.3–2.4 with completely different meanings; Results paragraphs suffer from heavy "statistics soup" (long inline parenthetical dumps and internal sample prefixes like `pfg...T`/`PD...a`); and several specific mismatches against `FIGURE_SPEC.md` §2 (notably the withdrawn `3.80×` `A2` stem value, the unsourced `426`/`32` parity/unit-test counts, `920/911` in Table §4.6, and calling `H2b` `off|diag` `"RC-odd enrichment"`) must be reconciled before M5.

---

## 1. Unified Narrative Arc

### What Works
- The three-problem framing in the **Introduction** (long-range discovery + falsifying additive mixtures + separating duplex mechanics from strand-directional repair) cleanly motivates the progression **Fig. 1 → Fig. 2 → Fig. 3 → Fig. 4 → Fig. 5**.
- The **Methods §4.1** historical consolidation account explains clearly *why* these components belong together.

### Structural Seams & Jarring Transitions
1. **Three-Project Stitching via Internal Track & Audit Codes:**
   - **Intro** explicitly introduces `"WEFT-PolBar (AUDIT 1–3) and WEFT-Repair (27/27 core AUDIT 1–3 + 27/43 Phase 3 AUDIT 4)"`. Mentioning `27/43 Phase 3` in the Introduction without context sounds as if 16 core biological predictions failed—when in reality most misses are deliberate low-$N$ detection-boundary cohorts (`CEPH`, `NanoSeq`, `Taylor`, `Machado`).
   - **Results (§§2.2–2.4)** repeatedly cite internal workflow labels (`AUDIT 1–3`, `AUDIT 2–3`, `Track P3-C`, `Track P3-E`, `P3C-1A`, `P3C-2`, `P3E-1`, `T03-S32`, `T11-S27`, `T11-S32`, `A4-S2`, `Fable E28–E29`, `v2_strandfix`). To a geneticist, this reads like three merged audit reports rather than one biological narrative.
2. **Hypothesis Label Collisions Across §2.2 vs §§2.3–2.4:**
   - `H1a`, `H1b`, `H3`, and `H4` mean **completely different tests** in §2.2 (`WEFT-PolBar`) versus §§2.3–2.4 (`WEFT-Repair`).
   - **Fix:** Refer to hypotheses primarily by their **scientific names** in prose, and disambiguate figure-matched codes with prefixes where needed (`PolBar-H1b` vs `APOBEC-H1b`, `PolBar-H3` vs `RFD-H3`, `PolBar-H4` vs `Mech-H4a/b`).
3. **Awkward §2.1 → §2.2 Bridge (`POLE` Orphan Sentence):**
   - Replace the abrupt single-sentence WES `POLE` aside at the end of §2.1 with a direct bridge from **Fig. 1b's own observation** that `(+2,+3)` arcs appear across `SBS1`/`SBS5`/`SBS40` as well as APOBEC—raising whether `(+2,+3)`/`(-3,-2)` epistasis generalizes across mutational processes or reflects signature mixing (`Fig. 2`).

---

## 2. Scientific Payoff & Biological Meaning

1. **Reduce Dense "Statistics Soup" & Internal Sample Prefixes:** Keep headline estimates, `95% CI`, and `p_holm` in prose; move exhaustive per-signature `dLL` lists, `alpha95`/`share95`, `t_df`/`K_eff`, and raw sample prefixes (`pfg...T`, `PD...a`) into clean Summary Tables inside Results/Supplement.
2. **Define Undefined Terms:** Explicitly define `VCN` (`[A/C/G]CN` trinucleotides, non-CpG non-TCN) and `non-oNCO` (deCODE *de novo* mutations outside oocyte non-crossover clusters) on first use.
3. **Biological Payoff:** Explicitly highlight why **`SBS17b T>G`** (stomach/oesophagus) serving as the primary non-APOBEC anti-mixture anchor proves downstream `(+2,+3)` epistasis is a general lesion-bypass phenomenon across distinct mutagenic etiologies, and expand Discussion slightly on how `RC-even` vs `RC-odd` separates pre-lesion duplex mechanics from post-lesion repair where 96-channel NMF saturates.

---

## 3. Methods §4.1 Framing Enclosure (AI Hillclimbing + Antagonistic Audits)

Methods §4.1 is **remarkably strong** and handles AI-assisted mathematical hillclimbing + adversarial auditing transparently and persuasively. Clean up all remaining leakage of audit/track codes (`AUDIT 1–4`, `T03-S*`, `T11-S*`, `A4-S*`, `Fable E*`) from Intro, Results, and §§4.5–4.6 so those sections read like a standard paper while §4.1 houses the full procedural/audit enclosure cleanly. Also align §4.1/§4.7 parity & unit test counts with verified scripts.

---

## 4. Figure–Prose Alignment & Discrepancy Audit (`draft.md` vs `FIGURE_SPEC.md` §2)

1. **[CRITICAL] Discrepancy #19 — Withdrawn `3.80×` `A2` Stem Series:** Reconcile `draft.md` §2.1 with `Fig. 1d` and `WEFT v1` Steer 8 (`second_pass_closure`).
2. **[CRITICAL] Mathematical Error on `H2b` (`off | diag`):** Separate `H2a` (`RC_odd | RC_even`) from `H2b` (`off | diag`) accurately so `H2b` is not called `"RC-odd enrichment"`.
3. **[HIGH] Discrepancy #11 (`426` / `32` counts):** Verify exact script check counts cleanly and cite the exact verifier scripts (`57 + 105 + 179 + 85 = 426`, `13 Rust + 19 Python = 32`).
4. **[MODERATE] Discrepancy #9 (`920/911`):** Harmonize Table §4.6 with `splits/pcawg_v1/pcawg_split_v1_summary.json` / `Fig. 1`.
5. **[MODERATE] Discrepancy #6 (`3-nt loop`):** Clarify `"3-nt unpaired loops (-2..0, closed by base pair -3:+1)"` matching `Fig. 1f`.
6. **[MODERATE] `Fig. 2c` `H2` control label:** Verify whether `PolBar H2` `M2_ctrl` zeros `RC-odd` or uses `M2` marginals, and align `draft.md` with `Fig. 2c`.
7. **[MODERATE] `Fig. 3d` `chr22` `C>G vs C>A`:** Verify `+1.39` (`v03_dev_dryrun`) vs `Fig. 3d` cleanly.
8. **[MINOR] `Moore` donor IDs (`PD42565/PD43851`), `Fig. 1e` `r = 0.9467` sentence split, `Fig. 4` `"outcome triangle"` (reserve `"causal"` for yeast), and `ED Fig. 1` sibling-repo / `P3-D`/`P3-F` triage notes.**
