# Track 11 (`11_weft_polbar` / `WEFT-PolBar`) Audit Log Archive

> Verbatim archive extracted from `/home/oliver/code/weft-hillclimb/docs/audit/AUDIT_LOG.md` (source handoff `PRE_MERGE_DETAILS.md` at `a940fe7`; lines `2187–2329`, `2496–2644`, `2645–2742`, `2893–3003`, `3431–3568`, `3920–4013`).

---

## Track 11 (`11_weft_polbar`) — `AUDIT 1`, Pass 1 — 2026-12-06 — Verdict: **NO-GO on unsealing `VAL_DEV`**

- **Audited:** frozen `1a42b366` (`v0.2b`). `git diff 1a42b36 HEAD` touches only the handoff. Handoff: `HANDOFF_11_WEFT_POLBAR_AUDIT_1.md`. Prior steers: none (first pass). Waivers in `AUDIT_STATE.md`: none (the board has no Track 11 row).
- **Read-only.** No pipeline file was edited. Auditor scripts lived outside the repo, ran with `PYTHONDONTWRITEBYTECODE=1`, imported the committed functions unchanged, and wrote nothing into the repo.
- **No sealed content was opened.** Auditor simulations used only the hg19 opportunity caches (reference genome) and synthetic counts. `chr18`/`chr20` VCFs were `stat`-ed only.

### Summary

The linear algebra is sound and every handoff number I checked regenerates from the committed JSONs. The `PCAWG` and `1000G` vaults are sealed. The case for unsealing fails on interpretation and on the replication design:

1. **The pipeline's headline statistics fire with zero pair interaction.** A mixture of two strictly log-additive processes gives `T_odd` of 250–460, `‖θ_odd‖` of 0.16–0.19 and held-out `dLL(M3-M2)` of +31 to +60. No null in the packet contains a mixture.
2. **The "RC-odd LLR" AUC does not measure the test donor's RC-odd content.** Donors simulated with no interaction of any kind are separated perfectly, with the sign inverted. The same inverted AUCs are in the committed JSON.
3. **The pre-registered `VAL_DEV` hypotheses would pass under either explanation,** so spending the holdout now discriminates nothing.
4. **The seal attestation for the experimental cohorts is wrong as written.**

### Auditor Checks Run (All Read-Only)

| ID | What | Result |
|---|---|---|
| E1 | SHA256 of the 4 scripts, 3 JSONs and `SPLIT_PROTOCOL.md` | All 8 match the handoff |
| E2 | Additive null with strong stratum-specific `+2`/`+3` main effects (`N(0, 0.6)` log-rates), 300 reps × 50k, `p23_full` | `df = 3`; rejection 0.050 at α = 0.05, 0.007 at α = 0.01 |
| E3 | Same null on `p23_nohd` | `df = 1` in every rep; rejection 0.040 / 0.003 |
| E4 | Rank structure under `no_homodimer` (one draw) | `rank(I) = 5`, `rank(I_ee) = 4`, `I_cond` eigenvalues `(±5e-13, 4100)`: rank 1 |
| E5 | `df` and blow-up sweep over every `T_odd_cond` block in all 3 JSONs | Model `df` (recovered from `T` and `p`) equals `df_odd_cr1` wherever `p > 0` allows the comparison: 69 `nohd` blocks at 1, one block at 2, the rest at 3. No `|θ| > 50` |
| E6 | Mixture of two log-additive processes over real `Opp`, 10 reps, 200k train / 50k test | See `T11-S1` |
| E7 | Committed AUC score on donors drawn with zero interaction | See `T11-S2` |
| E8 | Polarity correlation robustness from the 24 JSON rows | See `T11-S8` |
| E9 | Cross-check of the two independent hg19 `Opp` caches | `p23_full`, `m32_full`, `p23_nohp` identical; `nohd` diagonal cells are exactly 0 |

E6 and E7 are existence demonstrations with stated parameters. They are not estimates of how much of any real arm is mixture.

### Vault Seal

- **`PCAWG`: PASS.** In both parsers the `discovery` filter is the first test after `line.split` (`v01_steps1to3:578`, `v02:1359`). The probabilities CSV is filtered to `DEV` specimens before any value is parsed (`v01:527`, `v02:1313`). Dedup sets are built after the guard. `SPLIT_TSV` is SHA-verified at load.
- **`1000G`: PASS.** Only the `chr22` VCF path exists in the code. The hg38 FASTA reader stops at the end of `chr22`. The `chr18` and `chr20` VCFs have access times of 2026-12-04, before this track's split was locked, so nothing in Track 11 read them (subject to `relatime`).
- **`nonPCAWG`: PASS.** No path to it in any of the four scripts.
- **Experimental clones: FAIL against the locked protocol** (see `T11-S4`).
- **`Robinson 2021` has no holdout at all.** All 14 patients are `DEV`. Nothing in Pillar 1 can be confirmed by `AUDIT 2` as designed.

### Mathematical Verification (No Steer)

- **`B_RC_ODD` / `B_RC_EVEN`:** the sign rules under `(a,b) → (comp b, comp a)` are right (`RR, SS, KK` even; `RK ↔ KR`; `RS ↔ −SR`; `SK ↔ −KS`). The split is 6 + 3 and orthonormal.
- **Rank 1 under `no_homodimer` is a theorem, not a numerical accident.** Off the diagonal there are 12 cells and 7 margin parameters, leaving 5 interaction df. The RC involution fixes `AT, TA, CG, GC` and pairs the other 8, giving 8 even and 4 odd cell functions. Margins take 4 even and 3 odd. That leaves 4 even and 1 odd. E4 confirms it.
- **The null space of `I` splits cleanly.** It depends only on the support, which is RC-invariant, so it is 2 even + 2 odd. The generalized Schur complement with `pinv(I_ee)` is therefore exact, and the earlier "straddling" leak cannot recur.
- **`pinv_schur`:** the threshold `max(1e-9, 1e-6·eigmax(I_oo))` sits about nine orders of magnitude above the rounding noise in E4 and three below the real eigenvalue. Fine.
- **Three different rank thresholds are in play** (`1e-3` relative in `conditional_subspace_test`, `1e-6` in `pinv_schur`, `1e-6` in the CR1 `pinv`). They agree on every block in the JSONs (E5). An eigenvalue ratio between `1e-6` and `1e-3` would make them disagree. Not a steer today.
- **CR1:** per-mutation scores are projected off the nuisance margins, centred by cluster share, scaled by `K/(K−1)`, and `V_cons` takes the larger of model and sandwich in the PSD order. Conservative by construction.
- **`fit_stratified_nested_models`:** margins are re-profiled exactly for `M2` and `M3`, so `dLL(M3-M2)` within one population carries no margin leakage. The `M2`-null mean of about −0.5 matches the expected `−(3/2)(n_test/n_train) = −0.375`.
- **`_transfer_odd_preserving_marginals`** re-profiles margins on the target cohort. This is the correct design, and it is exactly what the AUC score lacks (`T11-S2`).
- **OK-Seq orientation:** a forward-strand pyrimidine with `RFD ≤ −0.20` is labelled `lead`, i.e. pyrimidine on the leading-strand template. `POLE` enriched there and `POLD1` on the other side is the expected direction (literature recalled from memory = **inference**).

### Steers

**[T11-S1] [BLOCKING] — No null covers a mixture of additive processes, and the method cannot tell one from an interaction.**
- Each component in E6 has rate `∝ Opp · r(b₊₂) · c(b₊₃)`: no pair interaction. Component A has log main effects `(0, −0.5, −0.5, +1.2)` at `+2`; component B is flat.
- With A's `+3` effects favouring the same base (`T`): at 70% A, `T_odd = 317`, `T_even = 370`, `‖θ_odd‖ = 0.161`, held-out `dLL(M3-M2) = +32.5` (min +8.9 over 10 reps). At 50% A: `T_odd = 463`, `dLL = +60.2`. Under `no_homodimer` it vanishes (`T ≈ 0.5–0.9`).
- With A's `+3` effects favouring a different base (`G`): at 70% A, `T_odd = 251`, `dLL = +31.0`, and it **survives** `no_homodimer` (`T = 38.7` on 1 df, `dLL = +7.6`). At 50% A: `nohd T = 85.8`, `dLL = +13.0`.
- At 100% A every statistic is null (`T_odd ≈ 1.8`, `dLL ≈ −0.3`), so the effect is the mixture, not the main effects.
- The reason is second-order: mixing induces an interaction close to `π(1−π) · Δlog r ⊗ Δlog c`, which is RC-even only when the `+2` difference is the complement mirror of the `+3` difference.
- The real arms are exposed to this. Labels are assigned at posterior `≥ 0.70`, so up to 30% of an arm is other signatures by construction. `M1-vs-M0` is hundreds of times larger than `M3-vs-M2` (`POLE C>A p23`: 107,843 vs 247 nats; `SBS7a C>T p23`: 164,751 vs 629), so the raw material for the product term is plentiful.
- Nothing in the packet separates the two readings. Opportunity normalisation, CR1, patient permutation, donor-held-out `dLL`, caller strata and lag/lead cosines all replicate a mixture as faithfully as an interaction. The `M2`-null is single-component and i.i.d.; the Step-2 null has no main effects at all.
- **Required on `DEV` before any unseal:** (a) add the mixture-of-additive panel as a committed oracle, showing the current pipeline fails on it; (b) add a competing baseline that can absorb it, for example a two-component latent-class additive model per arm, and report `dLL(M3 − mixture)`; (c) report purity strata (posterior `≥ 0.95`, and single dominant trinucleotide strata such as `POLE` `TCT>TAT`).

**[T11-S2] [BLOCKING] — The LOPO and unseen-donor AUCs are not "strictly RC-odd", and cannot support any claim as scored.**
- The score is `Σ n · [log(M3_A/M2_A) − log(M3_B/M2_B)]`. `log(M3/M2)` is an odd tilt plus margin re-normalisation fitted to the *training* class. Evaluated on a donor with different `+2`/`+3` margins, it picks up a term of order `Δmargin₊₂ · Δmargin₊₃ · η`, against a genuine signal of order `η²`.
- E7: class A is the 70% mixture above; class B is one additive process with different main effects and zero interaction. Test donors drawn from class A's own **log-additive** fit (no interaction at all) versus B donors give AUC 0.083 at 300 SNVs per donor, 0.023 at 1,000 and 0.000 at 5,000. Perfect separation, wrong sign. Mean score per mutation: B `+0.0050`, true A `+0.0012`, A with zero interaction `−0.0001`.
- The committed JSON shows the same signature. `Robinson` LOPO `T>G`: `p23` per-mutation AUC 0.2292, total-LLR 0.0625; bilateral `no_homodimer` per-mutation **0.0000**, total-LLR 0.0625. An AUC of 0.000 on 8 vs 6 is as extreme as 1.000. A score that measured RC-odd content would sit near 0.5 where there is no signal.
- An AUC near 0 or near 1 therefore says only that the classes differ in something the score can see, and main effects are enough. `SBS17b` vs `SBS5` differ enormously in main effects.
- **Required:** replace the score with one orthogonalised to the *test* donor's own margins (for example the donor's conditional score `U_cond` projected on `θ_A − θ_B`), and add the zero-odd control (each test donor resampled from its own `M2` fit; AUC must return to 0.5). Until then the AUC rows come out of the claims ledger and out of the `VAL_DEV` pre-registration.

**[T11-S3] [BLOCKING] — The `VAL_DEV` pre-registration is under-specified and, as written, cannot fail informatively.**
- "`≥ 10` arms clearing `dLL(M3-M2) > 0` across 5/5 folds" names no arm list. `DEV` has 96 arm × offset × mask entries, 26 of them at 5/5. It also passes under the mixture reading (`T11-S1`).
- "`per_mut_AUC ≥ 0.85`" rests on a score that separates on main effects (`T11-S2`).
- "`Spearman rho > 0, p < 0.05`" does not say whether the 24 arms are frozen from `DEV` or re-selected on `VAL_DEV` by the `T ≥ 20` and `N ≥ 10,000` filters, nor whether the test is one-sided.
- "`chr18` `dLL > 0`" on five class × offset cells gives no pass rule (all five? four?) and no uncertainty statement.
- The frozen `SBS5` `eta_m3` vectors exist only in memory during the run. Nothing hashable is frozen.
- **Required:** a committed, SHA-locked pre-registration file naming the exact arm list, statistic, sidedness and pass rule for each hypothesis, with frozen `DEV` parameters written to disk, and with at least one hypothesis that the mixture reading predicts will fail.

**[T11-S4] [BLOCKING] — The seal attestation for experimental cohorts does not match the code or the locked protocol.**
- `SPLIT_PROTOCOL.md` §1C requires a SHA256 clone-hash holdout (`DEV` `h < 60`) "when fitting or screening across KO clones in Stage B". `v01_polbar_gate_step4_tk6_kucab.py` contains no hash split (no `hashlib`, no `% 100`). Stage B screened every `Hwang`, `Kucab` and `Zou` clone.
- The handoff states that for `Kucab 2019` "sealed exploratory cohort treatments (`ENUs`, `Cisplatin`, `Melphalan`, etc.) remain excluded". `run_kucab_part` (L988–1096) applies no treatment exclusion: every `Sample.Name` is registered as an arm.
- The handoff's "`STRICTLY SEALED` across all cohorts" is therefore false for the experimental clones. The damage is small because Stage B is reported as null, but the attestation must be true.
- **Required:** correct the handoff; record in `SPLIT_PROTOCOL.md` that the clone-level `VAL_DEV`/`VAULT_FINAL` partitions for `Hwang`/`Kucab`/`Zou` are burned and that no confirmatory claim may rest on those cohorts.

**[T11-S5] [WORDING] — "`POLE` vs `POLD1`" is eight patients against, effectively, one.**
- `POLD1` patient concentration in the JSON: `C>A` top-patient share 0.838 (`K_eff = 1.4`); `T>G` 0.747 (1.7); `T>A` 0.676 (2.1); `T>C` 0.670 (2.1); `C>T` 0.467 (3.6). `POLE` is 0.33–0.41 (`K_eff` 4.2–4.9).
- The patient permutation is still a valid test of exchangeability. What it establishes is that this group of patients differs, not that a `POLD1` barcode exists: the one cross-allele test fails (`S478N → D316N/L474P`: `C>T` `cos_p23 = −0.85`, `dLL` −10.35 and −5.53; `C>A` `dLL` −9.15 and −1.49).
- The handoff never states the concentration. State it beside every `POLD1` number, drop "causal" in favour of "germline-genotype contrast", and say that Pillar 1 has no sealed replication.

**[T11-S6] [WORDING] — The LOPO ledger omits the inverted results.**
- The handoff reports `T>G = 0.9167 (m32 0.9375)` and omits `p23 = 0.2292` and `no_homodimer = 0.0000`. §3.2 describes the latter as a signal that "drops near zero". An AUC of 0.000 is perfect anti-classification, not a null. Report all eight AUC cells per class.

**[T11-S7] [WORDING] — "Orthogonal to all dsDNA shape", "pure ssDNA/strand-polar contact" and "active-site barcode" claim more than the algebra gives.**
- RC-evenness holds for a property *of the `(+2,+3)` step itself*. A duplex property centred elsewhere (groove width at `+2`, a next-neighbour-dependent `(+1,+2)` step) has its mirror axis elsewhere and can load on RC-odd. (Pentamer dependence of shape features is recalled from memory = **inference**.)
- RC-odd therefore means "strand-oriented, non-additive `(+2,+3)` dependence, or a mixture of strand-oriented additive processes" (`T11-S1`). It does not identify a polymerase contact.
- The `Robinson` alleles are exonuclease-domain proofreading variants (**inference** from memory), so what differs is which polymerase's errors escape correction, with mismatch repair still acting. "Active-site barcode" is not shown.
- Also disclose that RC-even is usually the larger component (`POLE C>A p23`: `T_even = 4,652` vs `T_odd = 422`; `SBS40 C>A p23`: 544 vs 115), with `SBS17b T>G`, `SBS13 C>G` and `SBS2 C>T` the exceptions.

**[T11-S8] [WORDING] — "Polarity Theorem" is an exploratory correlation.**
- Nothing is proved. It is `rho = +0.50` across 24 arms that share donors and signatures, with one metric and two thresholds chosen on `DEV`.
- Credit: it is more robust than I expected (E8). Leave-one-arm-out `rho` stays in 0.44–0.56. Dropping any one signature leaves 0.44–0.57. Averaged to 15 signatures, `rho = +0.62` (`p = 0.013`). Dropping all three UV arms gives `+0.42` (`p = 0.058`).
- Rename it, and report the signature-level figure as the headline since arms are not independent.

**[T11-S9] [WORDING] — Twenty-replicate nulls cannot support "`FWER = 0.00`", and rank-1 cosines are sign tests.**
- 0/20 has a 95% upper bound of about 0.14. My 300-rep runs under a harder null give 0.050 (`full`) and 0.040 (`nohd`), so the test is calibrated; cite a properly sized committed run.
- Under `no_homodimer` the estimate lives on one fixed axis, so every cosine is ±1 (the JSON shows `cos_a_b = ±1.0` on all 12 `nohd` rows). `cos_full_nohd` and any `nohd` cosine threshold carry one bit. Report the sign and drop the cosine.

**[T11-S10] [WORDING] — Two of the "22 arms at `p < 1e-3`" are single-donor arms, and the two PCAWG parsers count differently.**
- `SBS36 C>A` has top-donor share 0.869 (`K_eff = 1.3`) and `SBS22 T>A` 0.538 (`K_eff = 2.5`). Their CR1 inflation is 1.000 because the sandwich cannot exceed the model with one effective cluster. Flag any arm with `K_eff < 5`.
- Stage A dedups sites across donors (`(chr, pos, alt)`: 919 donors, 3,082,872 SNVs). `v0.2` dedups within donor (920 donors, 3,237,312 SNVs). Pick one and say which.

**[T11-S11] [WORDING] — The integrity verifier and the caches the results depend on are outside the frozen commit.**
- `verify_v02_integrity.py` ("all 5 suites passed", "0 blowups") lives in git-ignored `scratch/`. So do the `Opp` caches, which are loaded without a version or hash check.
- My own sweep (E5, E9) agrees with what the verifier is said to show. Commit the verifier and record cache SHA256s so the claim is reproducible from the commit.

### Verified OK — Credit

- Every handoff ledger number I checked against the JSONs matched: Stage A summary, both null panels, `1000G` and `Petljak` `T` values, all `POLE`-vs-`POLD1` rows, cross-allele, RFD, patient CV, LOPO, polarity, 5-fold `dLL`, donor AUC, `M2`-null and `chr22` transfer.
- The three JSONs were written before the freeze commit and the working tree is clean for the track.
- The conditional Schur test is calibrated at `df = 3` and at `df = 1` under a harder null than the builder's own (E2, E3).
- The `3daf9f3c` and `pinv_schur` fixes are real: no blow-ups and no `df` mismatches remain (E5).
- Honest negatives were disclosed unprompted: Stage B nulls, the `SBS7a`-vs-`SBS5` burden collapse (0.9985 → 0.5973), `SBS1 C>T` sign flip under `nohp`, and the `POLD1` cross-allele failures.
- The RFD control is a real positive control with the expected sign, and the marginal-preserving `chr22` transfer is well designed.
- No scope drift: no model auditing, no nucleosome phasing. `Hwang` and `Zou` are mutation-accumulation WGS from knockout lines, not CRISPR editing-outcome analysis, consistent with the Track 03 precedent.

### Scope

- **Read in full:** the handoff; `splits/SPLIT_PROTOCOL.md`; `LAB_NOTEBOOK.md` Entries 007–008; `weft_phys_ref.py`; `v01_polbar_gate_steps1to3.py`; `v02_polbar_pole_pold1_and_bilateral.py`.
- **Read in part:** `v01_polbar_gate_step4_tk6_kucab.py` (docstring L1–40, `run_kucab_part` L988–1096, and a search for hash-split and exclusion logic); `v01_polbar_gate_steps1to3.json` and `v02_polbar_pole_pold1_and_bilateral.json` (every block the handoff cites; not the per-stratum caller tables or the compass cosine matrix); `v01_polbar_gate_step4_tk6_kucab.json` (automated `df`/blow-up sweep only); `AUDIT_STATE.md` status board; the tail of `AUDIT_LOG.md`.
- **Not read:** the rest of the Stage B script (`Hwang` and `Zou` parts, `compare_two_arms_causal`); `verify_v02_integrity.py` beyond two matched lines; the other `scratch/` inspection scripts; `IDEATION_INTAKE_2026-12-05_FABLE.md`; `docs/META_PLAN.md`; `docs/DEV_INSIGHTS.md`; `AGENTS.md`; `TRIAGE.md`; `STATUS.md`; Notebook Entries 000–006; any raw `PCAWG`, `Robinson`, `Hwang`, `Kucab`, `Zou`, GENCODE or OK-Seq file.
- **Not done:** no end-to-end rerun of any of the three scripts; no real-data test of the mixture hypothesis (E6 is synthetic); no check of the Stage B handoff numbers by hand; no verification of the `Robinson` sample-to-patient mapping against the source table.
- **Literature recalled from memory = inference:** `POLE` leading-strand and `POLD1` lagging-strand asymmetry; exonuclease-domain location of `L424V`, `S478N`, `D316N`, `L474P`; pentamer dependence of DNA shape features.

### Go / No-Go

**NO-GO on unsealing `VAL_DEV` for `AUDIT 2`.** Gating items: `T11-S1`–`T11-S4`.

The phenomenon is statistically real on `DEV`: a strand-oriented, non-additive `(+2,+3)` dependence that differs between signatures and transfers to held-out donors. What is not established is that it is an interaction rather than a mixture, and the planned replication cannot tell those apart. All four gating items are `DEV`-only work and cost no holdout.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

---

---

## Track 11 (`11_weft_polbar`) — `AUDIT 1`, Pass 2 — 2026-12-06 — Verdict: **NO-GO on unsealing `PCAWG VAL_DEV` + `1000G chr18`** (narrow; gating `T11-S12`, `T11-S14`)

- **Audited:** frozen `e4f34f85` (`v0.3`). `git diff e4f34f8 HEAD` over the track, `LAB_NOTEBOOK.md` and `STATUS.md` is empty; `HEAD` (`f70ea55`) adds only the handoff. Handoff: `HANDOFF_11_WEFT_POLBAR_AUDIT_1_PASS2.md`. All 10 SHA256 digests in handoff §2 and both Opp-cache digests match the files on disk.
- **Prior steers:** `T11-S1`–`T11-S11` (Pass 1). Waivers in `AUDIT_STATE.md`: none (the board still has no Track 11 row).
- **Read-only.** No pipeline file was edited. Auditor scripts lived outside the repo, ran with `PYTHONDONTWRITEBYTECODE=1`, imported the committed `v03` functions unchanged, and wrote nothing into the repo. `git status` for the track is unchanged after the run.
- **No sealed content was opened.** Auditor simulations used the hg19 opportunity cache and synthetic counts only. `chr18`/`chr20` VCFs were `stat`-ed only.

### Summary

`v0.3` is a substantial, honest remediation. Seven of the eleven Pass-1 steers are closed outright, the AUC leak is fixed, and the purity stratification is real evidence against the mixture reading that I did not have at Pass 1. Two things still stop the unseal, and both are `DEV`-only work:

1. **The "double barrier" does not do what it is labelled as doing.** `M_mix2_global` is a submodel of `M3`, and it has no RC-even term. Mixtures in which no component has any RC-odd interaction pass the pre-registered `H1` rule 6/6. The committed oracle that appears to show the barrier failing a mixture is produced by an under-converged `M3` fit, not by identification.
2. **The pre-registration would pass under outcomes that should fail it.** `H1a`/`H1c` pass under the mixtures above; `H1`/`H2` refit inside `VAL_DEV` and never use the frozen `DEV` vectors, so a sign-flipped barcode passes; several clauses are undefined; no `VAL_DEV` runner is committed.

What carries the anti-mixture case is the purity analysis (`H1b`), not `M_mix2`. On `DEV` it holds up for four arms, and I accept it as the answer to `T11-S1` within the scope stated in `T11-S13`.

### Prior-steer verification

| Steer | Status | Basis |
|---|---|---|
| `T11-S1` `[BLOCKING]` | **PARTIALLY RESOLVED → `S12`, `S13`** | Purity strata and single-trinucleotide arms were added and are informative. The `M_mix2` barrier is not a mixture discriminator (E10–E12). |
| `T11-S2` `[BLOCKING]` | **RESOLVED for `gamma_te`** → `S15` for `Z_te` | `donor_m2_cond_score` fits `M2` on the test donor's own margins and scores only the conditional RC-odd direction. My adversarial zero-odd donors (different margins **and** different RC-even) give AUC ≈ 0.5 (E13). `Z_te` is burden-dependent. |
| `T11-S3` `[BLOCKING]` | **NOT RESOLVED → `S14`** | Arm lists, thresholds and a hash-locked parameter file now exist. The rules are not failure-discriminating and are incomplete. |
| `T11-S4` `[BLOCKING]` | **RESOLVED** | `SPLIT_PROTOCOL.md` §6 states plainly that the §1C hash split and `Kucab` exclusions were never implemented and marks `Hwang`/`Kucab`/`Zou` `BURNED`, exploratory-null only. `STATUS.md` and the handoff header agree. |
| `T11-S5` `[WORDING]` | **RESOLVED** | `K_eff` and top-patient share sit beside the `POLD1` numbers (JSON: `C>A` 1.41 / 0.838; `T>G` 1.75; `T>C` 2.11; `C>T` 3.56). "Germline-genotype contrast" replaces "causal". `DEV`-only status is stated in §6, the pre-registration and the JSON note. |
| `T11-S6` `[WORDING]` | **RESOLVED for `Robinson`**; recurs elsewhere → `S16` | All 8 LOPO cells per class are in the JSON and the handoff, with `M2`-resampled controls 0.472–0.523. |
| `T11-S7` `[WORDING]` | **RESOLVED**, residue → `S16` | Scope wording replaced; `T_even_cond` is reported beside `T_odd`. "Crush", "ZERO cross-trinuc mixture" and "burden-invariant `Z_te`" remain. |
| `T11-S8` `[WORDING]` | **RESOLVED** | Renamed "Exploratory Polarity Correlation"; leads with 15 signatures (`rho = +0.6214`, permutation `p = 0.0154`, LOO 0.534–0.758; non-UV `+0.6434`). Matches the JSON and my Pass-1 figures. |
| `T11-S9` `[WORDING]` | **RESOLVED** | 300-rep null committed: 0.0333 at `df = 3`, 0.0533 at `df = 1`, agreeing with my Pass-1 0.050 / 0.040. Rank-1 `no_homodimer` cosines replaced by a signed scalar. |
| `T11-S10` `[WORDING]` | **RESOLVED** | `K_eff < 5` flags are in the JSON; canonical dedup `(donor, chrom, pos1, alt)` is locked in §6 with the Stage A difference explained. |
| `T11-S11` `[WORDING]` | **RESOLVED**, residue → `S17` | `verify_polbar_integrity.py` is committed; I ran it and all 6 suites pass. Cache SHA256s are checked on load. |

### Vault seal — holds

- **`PCAWG`: PASS.** `v03` L934 keeps only `split == "discovery"` rows, L951 drops non-`DEV` specimens from the posterior table, and L984–986 is the first-statement aliquot guard on the MAF stream. 920 donors, 3,237,312 SNVs, as stated.
- **`1000G`: PASS.** `v03` reads only the `chr22` VCF and stops the hg38 FASTA at the end of `chr22`. `chr18`/`chr20` access times are still 2026-12-04 19:20 / 20:02, before the track existed (subject to `relatime`).
- **Experimental clones and `Robinson`:** attested honestly as `BURNED` and `DEV`-only. No confirmatory claim rests on them.

### Auditor experiments (read-only; committed `v03` functions, hg19 `p23_full` opportunity, T-centre block)

- **E10 — `M3` convergence.** `M_mix2_global` has the form `Opp · u_s(a) · v_s(b) · W(a,b)` with one global `W`, so it is a submodel of `M3`. `M3`'s training log-likelihood can never be below it. With `fit_nested_flex` it is: on the builder's E6 data, train `LL(M3) − LL(mixG)` is −29 to −35 nats (70% same-base) and −9 to −11 (50% cross-base). Refitting `M3` by L-BFGS from the builder's own estimate restores +1.7 to +2.3 on train and gives held-out `M3 − mixG` of −1.69, −0.26, −0.90, −1.08, −2.15, +0.27 (mean ≈ −1.0), against the builder's −2.5 to −8.3 on the same draws. `M2` is under-converged too (6–21 nats).
- **E11 — zero-RC-odd mixtures through the actual `H1` rule** (`run_5fold_mix_cv`, 40 donors × 5,000 SNVs, 6 replicates, pass = both `dLL > 0` with `≥ 4/5` folds):

| Scenario (no component has RC-odd interaction) | `T_odd` | `M3−M2` | `M3−mixG` | `M3−mixStrat` | Rule passes |
|---|---|---|---|---|---|
| Single additive process (control) | 2.3 | −1.4 | −0.4 | −0.4 | 0/6 |
| Single additive + RC-even process (control) | 4.0 | −3.3 | +68.6 | +74.9 | 0/6 |
| Builder's E6: 70% additive + 30% flat | 657 | +325.7 | −20.0 | −14.0 | 0/6 |
| 70% (additive + RC-even) + 30% flat | 475 | +227.7 | +30.1 | +35.9 | **6/6** |
| 90% (additive + RC-even) + 10% flat | 92 | +38.1 | +114.0 | +117.5 | **6/6** |
| 95% (additive + RC-even) + 5% flat | 30 | +9.3 | +97.6 | +104.8 | **5/6** |
| Three additive processes, 60/25/15 | 1,565 | +799.8 | +125.5 | +134.4 | **6/6** |
| Two additive processes, stratum-specific margins, 70/30 | 764 | +372.0 | −6.2 | −500.2 | 0/6 |
| Single trinucleotide `CTT`: 70% (additive + RC-even) + 30% flat | 533 | +253.9 | +36.9 | n/a | **6/6** |
| Single trinucleotide `CTT`: three additive processes | 1,826 | +908.7 | +122.3 | n/a | **6/6** |

- **E12 — the `no_homodimer` oracle panel is malformed.** E6 draws counts from the full opportunity table, zeroes the diagonal, and then fits against `opp["p23_nohd"]`. That table has 21 further structural-zero off-diagonal cells (all in the four `NTT` strata, where a further `T` completes a homopolymer). 18.4% of the panel's off-diagonal mass sits in cells with zero opportunity. The reported `nohd` values (`M3−M2` +278 / +576, `M3−mixG` −401 / −836) are artefacts of that: a 1-df `T_odd` of 113 on the training set implies a held-out gain of roughly 14 nats, not 576.
- **E13 — `gamma_te` leak test.** Two donor classes with different margins and opposite-signed RC-even interaction, no RC-odd anywhere, scored against 6 random `delta` directions, 80 donors per class: AUC 0.459–0.570 at 200 SNVs, 0.374–0.555 at 1,000, 0.386–0.505 at 20,000 (mean 0.45).
- **E14 — `Z_te` burden test.** One identical process (same `theta_odd`) in both classes, burdens differing: `Z_te` AUC = **1.000** at 20,000 vs 300 SNVs and 0.991 at 5,000 vs 1,000; `gamma_te` AUC = 0.459 and 0.478. Equal burdens: both ≈ 0.47.
- **E15 — purity scaling.** At 100,000 SNVs, `T_odd` for a mixture mirage falls 138 → 38 → 7 → 0 as the target fraction goes 0.85 → 0.93 → 0.975 → 0.995 (additive target), and 76 → 36 → 4 → 1 (additive + RC-even target). For a genuine RC-odd interaction diluted by the same contaminant it is 304 → 286 → 267 → 260.

### Steers

**[T11-S12] [BLOCKING] — `M_mix2` is not a mixture discriminator, and its oracle test passes for the wrong reason.**
- **Nesting.** `M_mix2_global ⊂ M3` (E10). Held-out `M3 − mixG` under a stratum-homogeneous two-component mirage is therefore centred near −1 nat once `M3` is fitted properly. The −2.9 to −9.9 the handoff reports comes from `fit_nested_flex` stopping short (4 outer × 8 Newton steps with 10-sweep IPF), which no real-data arm is guaranteed to reproduce. A pre-registered rule of "`> 0`" has no calibrated margin against that null.
- **No RC-even term.** The builder found that mixture + RC-even spans all 9 df and dropped RC-even from the competitor. The consequence is that any RC-even interaction in the target breaks the `mixG` form, so `M3 − mixG > 0` is nearly automatic on real arms, where `T_even_cond` runs into the thousands (up to 23,072 on `SBS7a C>T m32`). E11 shows the rule passing 6/6 with no RC-odd interaction in any component. Three additive components also pass 6/6, so the claim cannot be worded as covering additive mixtures in general.
- **Single trinucleotides do not escape this.** They remove cross-stratum mixing only. Signatures still mix within a trinucleotide, and E11 passes 6/6 at `S = 1`.
- **What the real-data numbers say.** `M2 − mixG = (M3 − mixG) − (M3 − M2)`. For `SBS17b T>G p23` that is −2,338: a 7-parameter additive mixture with no interaction terms recovers 83% of everything `M3` gains over `M2`. For `SBS13 C>G p23` it is 89%, for `SBS17a T>C p23` 94%, and there `mixStrat` beats `M3` outright (−90.9, 0/5 folds). For `SBS7a C>T m32` the sign reverses (`M2` beats `mixG` by 2,249), i.e. the +2,661 is RC-even structure that `mixG` cannot represent. Under `no_homodimer`, `M3 − mixG` lies between −2.0 and +4.8 on every arm but one (`POLD1 C>A`, +11.5, `K_eff` 1.55), including `POLE C>T` where `M3 − M2 = +199.9`. A 7-parameter mixture facing 5 interaction df can essentially always match `M3` there (my inference from the parameter count).
- **The `nohd` oracle numbers are artefacts** (E12) and should be withdrawn.
- **Required:**
  1. Converge `M2`/`M3` and assert train `LL(M3) ≥ LL(mixG)` on every fit. Refreeze `frozen_dev_params_v03.json`, whose `eta_odd` vectors come from the same routine.
  2. Add the E11 scenarios to the committed oracle panel and run every oracle through `run_5fold_mix_cv` with donor structure and the pre-registered fold rule, reporting pass rates.
  3. Repair or remove the `nohd` panel (draw from `p23_nohd`).
  4. Either replace `mixG` with a competitor that contains RC-even and fails the E11 scenarios, or stop describing `M3 − mixG` as an anti-mixture barrier. Its honest reading is "the global `(+2,+3)` interaction is not of two-component rank-one-mixture form".
- An identifiable parametric competitor is **not** required. Purity stratification is an acceptable discriminator (`S13`).

**[T11-S13] [WORDING] — Purity stratification is the evidence that answers `T11-S1`; state it as such, with its scope.**
- E15 shows the criterion has teeth: a mirage loses most of its `T_odd` between 0.93 and 0.975 target fraction; a genuine interaction does not.
- On `DEV`, four arms keep or gain signal while `N` roughly halves: `SBS17b T>G p23` (`T_odd_cr1` 2,573 → 2,896, norm 0.657 → 0.698), `SBS7a C>T m32` (398 → 392, 0.129 → 0.180), `SBS13 C>G p23` (184 → 150, 0.371 → 0.411), `SBS2 C>T p23` (109 → 71, 0.168 → 0.188). I accept this as substantive evidence against contamination by other labelled signatures for these four arms.
- Limits to state wherever the result is cited:
  - It addresses contamination between **labelled** signatures only, and rests on the SigProfiler posterior being calibrated per donor × 96-channel (inference). A signature that is itself several sub-processes is untouched.
  - `P ≥ 0.95` strata are few-donor: `K_eff` 2.85 (`SBS2`, 6 donors), 4.05 (`SBS13`, 10 donors), 5.94 (`SBS7a`). `P ≥ 0.99` is unusable (`K` = 1, 2, 3 on `SBS17b`, `SBS2`, `SBS13`) and should not appear in a monotonicity claim.
  - `‖theta_odd‖` is biased upward at small `N`. Arms with `T_odd` of 1–3 at `P ≥ 0.99` still show norms of 0.10–0.16, so that is the noise floor at 2,500–6,500 SNVs.
  - A 39% rise (`SBS7a m32`) is more than dilution by a 5–10% contaminant can explain, so donor or trinucleotide composition is shifting between strata as well.
- Report all arms, not the four that rise. Of 14 arms with a non-structural `P ≥ 0.95` stratum, 11 have ratio ≥ 1.0 and 3 fall: `SBS7a C>T p23` 0.79, `SBS5 T>A m32` 0.72, `SBS40 C>A p23_nohd` 0.57. `SBS7a C>T p23` is the second-largest headline arm and fails the track's own 0.90 criterion.
- `SBS17a` has no `P ≥ 0.95` stratum at all, loses to `mixStrat` 0/5, and always co-occurs with `SBS17b`. It is the arm most exposed to the mirage and has no purity defence. Do not carry it in an anti-mixture claim.

**[T11-S14] [BLOCKING] — `VAL_DEV_PREREG.md` is not yet failure-discriminating or complete.**
- **(a) `H1a` and `H1c` pass under a mirage** (`S12`, E11). Only `H1b`'s purity ratio discriminates. Designate it the mixture discriminator and re-describe the `mixG` leg, or replace the leg per `S12`.
- **(b) Nothing tests the frozen `DEV` estimate.** `H1` and `H2` refit `eta_odd` and `delta` by cross-validation inside `VAL_DEV`. A `VAL_DEV` barcode pointing the opposite way to `DEV` passes both. `pcawg_prereg_arm_eta_odd` is hash-locked and then unused. Add a zero-parameter transfer statistic per `H1a` arm (frozen `DEV` `eta_odd` on `VAL_DEV`-fitted `M2`, as `H4` already does for `SBS5`), and a `gamma_te` AUC with frozen `DEV` `delta` for `H2`. The frozen file lacks `SBS40 T>G`, which pair 2 needs. If existence-only replication is what is intended, say so in the claim.
- **(c) Undefined clauses.**
  - `≥ 4/5 folds` when a stratum has fewer than 5 donors (`run_5fold_mix_cv` silently drops to `K` folds; `DEV` already has 2- and 3-fold arms).
  - `H1c`'s "provided `K_eff ≥ 2` and `N ≥ 1,500`": state whether a failing arm is dropped from the denominator or counted as a fail.
  - `H2`'s "DeLong/bootstrap": name one, with the resampling unit.
  - `H4`'s "`> 0` (`> +5.0` nats)": state one threshold.
  - `H1b`'s norm ratio has no interval and no small-`N` correction. Computing both strata on the donors present at `P ≥ 0.95` would remove the composition shift noted in `S13`.
- **(d) `Z_te` in the `H2` pass rule is burden-confounded** (`S15`). Remove it from the rule or pre-register it as descriptive.
- **(e) No decision map.** State which claim is withdrawn if each of `H1a`, `H1b`, `H1c`, `H2`, `H3`, `H4` fails, and that no arm, pair or threshold changes after unsealing.
- **(f) No frozen runner** (cf. `T03-S20`, `T04-S14`). The committed scripts refuse `validation` and `chr18` paths, so the `VAL_DEV` code does not exist yet. Commit it, hash-lock it with its imports, and dry-run it on `discovery` to reproduce the `v0.3` numbers before unsealing.

**[T11-S15] [WORDING] — `Z_te` is not burden-invariant.**
- `Z_te = gamma_te · sqrt(delta' I delta)` and `I` scales with the donor's SNV count. Two classes with the same barcode and different burdens separate perfectly (E14). The zero-odd control cannot see this because under it `Z_te` is centred at zero for any burden.
- The `DEV` numbers show it: `SBS7a vs SBS5` has `gamma_te` 0.809 and `Z_te` 0.9998; `SBS7a vs SBS2` 0.853 and 0.991. Melanoma burdens are orders of magnitude above `SBS5` donors.
- Headline `gamma_te` only. Delete "burden-invariant … `Z_te`" from the handoff and the docstring.
- `gamma_te` at high burden sits slightly under 0.5 in both my E13 (mean 0.45 at 20,000) and the builder's E7 (0.461 at 4,800). It is small against real AUCs of 0.81–0.99, but 60–80 donors per class cannot resolve it. Add replicates at high burden and report the interval.

**[T11-S16] [WORDING] — Selective reporting has moved from the LOPO table to three new places.**
- **Unseen-donor AUC.** The handoff says "real pairs stay at 0.852–0.986". The JSON has nine `P ≥ 0.70` pairs; four are 0.619–0.722 (`SBS40 vs SBS5` 0.619, `SBS22 vs SBS5` 0.627, `SBS2 vs SBS5` 0.660, `SBS18 vs SBS40` 0.722), and at `P ≥ 0.95` `SBS40 vs SBS5` is 0.598 and `SBS7a vs SBS5` 0.773.
- **`mixStrat`.** Reported for the four arms where it is positive; omitted for `SBS17a T>C p23` (−90.9, 0/5) and `SBS13 C>G p23` (+2.2, 3/5).
- **Purity.** "Increases monotonically" names four arms and omits the three that fall (`S13`).
- **Language.** "Crush BOTH barriers", "ZERO cross-trinuc mixture", "clean double barrier" are not supported after `S12`.
- Every table the handoff summarises should carry all rows or state the selection rule.

**[T11-S17] [WORDING] — Verifier and small code defects.**
- Suite 6 asserts thresholds on numbers stored in `v03_polbar_audit1_pass2.json`. That is a regression check on an artefact, not a recomputation, and E10 passes through it untouched. Add the nestedness assertion from `S12`.
- The handoff's "`‖u_ex‖ = 9.4e-4` under `theta_even = 1.2`" is in no artefact. The verifier uses 1.1 and asserts only `< 1e-2`. Print and store the value.
- `single_tris_rob` lists `POLD1 T>C TCT m32`; `TCT` has a `C` centre, so the arm has 0 mutations and is skipped silently.
- `eval_chr22_mix_transfer` verifies the hg38 cache hash and then rebuilds the table from the FASTA without using the cache.
- Suite 5 counts a "blow-up" only when a list contains a value above 1,000; scalar fields are not checked.

### Verified OK — Credit

- Every ledger number I checked matches the JSON: 300-rep nulls, all E6 / `PURE_M3` / `M2`-null rows, `Robinson` concentration, patient CV and all 32 LOPO cells, purity triples, arm and single-trinucleotide CV, E7, the listed AUC pairs, polarity, and the `chr22` transfer.
- `donor_m2_cond_score` is correctly built: test-donor margins with no pseudocount, RC-even profiled out by Schur complement, score evaluated at the donor's own `M2` fit. The Pass-1 inversion (`T>G` `nohd` 0.000) is gone, and the builder reports the old score's failure beside the new one.
- The builder found and disclosed the `M_mix2_even` over-spanning problem rather than reporting a competitor that could not lose. `S12` is the other half of the same identifiability fact.
- Honest negatives are in the JSON: `SBS36`, `SBS22`, `POLD1 C>T` (`M3 − mixG` 0/6), `T>G p23` on `chr22` (−1.0), and the structural 0 df on `SBS17b p23_nohd` at `P ≥ 0.95`.
- The seal attestation is now accurate, and the verifier's AST scan for forbidden tokens across all five scripts is a good control.
- No scope drift.

### Scope

- **Read in full:** the Pass-2 handoff; `VAL_DEV_PREREG.md`; `SPLIT_PROTOCOL.md` §5 tail and §6; `LAB_NOTEBOOK.md` Entry 009; `v03_polbar_audit1_pass2.py`; `verify_polbar_integrity.py`; `frozen_dev_params_v03.json` (all keys; the `SBS5` and `Robinson` vectors by key only); `v03_polbar_audit1_pass2.json` (every block).
- **Read in part:** `STATUS.md` (the Track 11 diff between `1a42b36` and `e4f34f8`); `AUDIT_LOG.md` (my Pass-1 entry and precedent steers on frozen runners).
- **Not re-read this pass:** `weft_phys_ref.py`, the two `v01` scripts and `v02` (unchanged since Pass 1; SHA256s match); `SPLIT_PROTOCOL.md` §1–§4; the three earlier results JSONs.
- **Not read:** `docs/META_PLAN.md`, `docs/DEV_INSIGHTS.md`, `AGENTS.md`, `TRIAGE.md`; Notebook Entries 000–008; the builder's internal review `de9dcb41`; any raw cohort file.
- **Run:** `verify_polbar_integrity.py` (6/6 pass); auditor experiments E10–E15.
- **Not done:** no rerun of `v03_polbar_audit1_pass2.py` (it would overwrite the frozen JSONs), so the real-data numbers are verified against the artefact, not regenerated; no measurement of the `M3` convergence gap on real arms (E10 is synthetic; on E6 the gap is conservative for `M3 − M2`); no check of SigProfiler posterior calibration; E11 uses one parameter setting per scenario and 6 replicates, so it is an existence demonstration, not a rate estimate.
- **Literature recalled from memory = inference:** SigProfiler per-channel posterior semantics; co-occurrence of `SBS17a` with `SBS17b`; melanoma burden relative to `SBS5`-dominated tumours.

### Go / No-Go

**NO-GO on unsealing `PCAWG VAL_DEV` + `1000G chr18` for `AUDIT 2`.** Gating items: `T11-S12` and `T11-S14`. `T11-S1` is closed as a blocker subject to `S12`/`S13`; `T11-S2` and `T11-S4` are closed.

The remaining distance is short. Nothing here asks for new biology or a new cohort: fix the `M2`/`M3` convergence and refreeze, extend the oracle panel and run it through the real rule, rewrite `H1` so that the purity contrast is the named mixture discriminator, add a frozen-direction test, close the undefined clauses, and commit a dry-run-verified `VAL_DEV` runner. With those in place the `DEV` evidence for `SBS17b`, `SBS7a m32`, `SBS13` and `SBS2` supports going to `VAL_DEV`.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

---

---

## Track 11 (`11_weft_polbar`) — `AUDIT 1`, Pass 3 — 2026-12-06 — Verdict: **GO on unsealing `PCAWG VAL_DEV` (`split == "validation"`) + `1000G chr18` for `AUDIT 2`** (conditions in `T11-S21`; `VAULT_FINAL` stays sealed)

- **Audited:** frozen `e408585f` (`v0.3b`). `HEAD` is `afb9e6e`; `git status` shows no change to any Track 11 file since the freeze (`acb9e99` adds only the handoff, `afb9e6e` is Track 05). Handoff: `HANDOFF_11_WEFT_POLBAR_AUDIT_1_PASS3.md`. All 13 file digests in handoff §2 and both Opp-cache digests match the files on disk. `SPLIT_PROTOCOL.md`, `weft_phys_ref.py`, `v01_*` and `v02_*` are byte-identical to the versions audited in Passes 1–2.
- **Prior steers:** `T11-S12`–`T11-S17` (Pass 2). Waivers in `AUDIT_STATE.md`: none (the board still has no Track 11 row).
- **Read-only.** No pipeline file was edited and no committed script that writes results was rerun. Auditor scripts lived outside the repo, ran with `PYTHONDONTWRITEBYTECODE=1`, imported the committed `v03b`/`v02` functions unchanged, and wrote nothing into the repo. Result-JSON digests are unchanged after the audit.
- **No sealed content was opened.** One auditor script (E19) parsed the PCAWG MAF and the `SigProfiler` probability file with the builder's own first-line `split == "discovery"` guards and reproduced the builder's `DEV` totals exactly (3,237,312 SNVs, 920 donors, 987,263 at `P ≥ 0.95`). Everything else used the hg19 opportunity cache and synthetic counts. The `chr18`/`chr20` VCFs were `stat`-ed only: access times are still `2026-12-04 19:20:23` and `20:02:26`. No `val_dev_audit2_results.json` exists.
- **`verify_polbar_integrity.py`:** run by the auditor, 6/6 suites pass (4.2 s).

### Summary

`v0.3b` closes both blocking steers. The fits now converge, the oracle panel is complete and reported honestly (including the rows where the old barrier passes a mixture), `M_mix2` is withdrawn as a discriminator, the pre-registration tests frozen `DEV` directions, its undefined clauses are closed, and a hash-locked runner reproduces the `DEV` numbers.

The one question that could still have stopped the unseal was whether the new mixture discriminator can fail. The committed E15 oracle does not answer it, because E15 compares independent pools at different purities, whereas `H1b` compares nested sets on the same donors: for `SBS13` and `SBS2`, 93–94% of the `P ≥ 0.70` mutations are the `P ≥ 0.95` mutations. I therefore measured the real contamination in each bin on `DEV` and ran a zero-RC-odd mixture, calibrated to each arm's measured contamination and observed effect size, through the committed `paired_donor_bootstrap_purity` and the `H1b` rule (E19–E20). The mixture fails: 0/64 for the `SBS17b` and `SBS7a` arms, 5/64 for the two APOBEC arms. A genuine interaction passes 12/12 in every configuration. `H1b` is a check that can fail, with a thinner margin on the APOBEC arms.

The remaining issues are about what may be claimed afterwards and how the single run is conducted. None changes a locked file, so none blocks.

### Prior-steer verification

| Steer | Tag | Status | Evidence |
|---|---|---|---|
| `T11-S12` | BLOCKING | **Resolved** | E16: auditor refit of the same objective from two starts agrees with `fit_nested_flex` to ≤ 1.6e-7 nats and ≤ 3e-6 in `eta`, on four panels including a 1.4M-SNV strong-effect case. 961 + 90 nestedness checks, 0 failures, minimum +0.0007 (on a `nohd` panel whose truth lies in `mixG`). The 14-scenario panel runs through `run_5fold_mix_cv`; its E11 rows reproduce my Pass-2 result (zero-odd mixtures pass the old rule 6/6) and are reported. The `nohd` panel is drawn from `p23_nohd`; +576/−836 withdrawn. `M3 − mixG` is descriptive only in the pre-registration and the runner. |
| `T11-S13` | WORDING | **Resolved, with residue** | Purity is the named discriminator, scoped to labelled-signature contamination; `P ≥ 0.99` excluded; `SBS17a` withdrawn; all 14 non-structural arms reported, the three that fall included. Residue: the benchmark quoted for a mixture (`R_proj` 0.06–0.08) is not the `H1b` statistic → `T11-S18`. |
| `T11-S14` | BLOCKING | **Resolved** | (a) `H1b` is the discriminator and can fail (E20). (b) `H1a`/`H1b`/`H1c` require a positive held-out gain from the frozen `DEV` `eta_odd`; `H2` scores with frozen `delta_dev`; `SBS40 T>G` is exported. (c) Fold rule, `K ≥ 3`, fixed `H1c` denominator, single CI method, single `H4` threshold: all defined and all implemented as written (runner L219–224, L261–266, L293–298, L347, L389, L518). (d) `Z_te` is in no pass rule. (e) Decision map present. (f) Runner committed, hash-locked, guarded; dry-run parity checked by suite 6 and by me against the `v03b` JSON. Degenerate inputs (empty arm, zero donors, one class) return a FAIL, not a crash (E17). |
| `T11-S15` | WORDING | **Resolved, with residue** | `gamma_te` only in headlines and in `H2`. E18: my replication of the fixed-direction E13 gives 0.502 ± 0.009 at 20,000 SNVs and 0.504 ± 0.008 at 4,800 (5 cohorts of 240 + 240 each). Residue → `T11-S20`. |
| `T11-S16` | WORDING | **Largely resolved, residue** | Tables A–D match the JSON row for row. "Zero omission" is overstated → `T11-S20`. |
| `T11-S17` | WORDING | **Resolved** | Suite 6 recomputes nestedness and `‖u_ex‖` live (9.895e-08, matching the JSON); `POLD1 T>C` arms are `CTT`/`TTT` and match the JSON (−7.06, 4/6; +11.72, 3/6); the chr22 cache is loaded and asserted equal to the FASTA scan. |

### Auditor evidence (E16–E20)

- **E16 — convergence.** As in the table. Caveat: my refit used the committed `ipf_profile_exact` for the inner profile step, with a tighter tolerance; it tests the outer optimiser, not IPF itself.
- **E17 — degenerate inputs.** `paired_donor_bootstrap_purity` with 0 donors or an empty `P ≥ 0.95` set returns `R_proj = 0`; `run_5fold_mix_cv` on an empty arm returns `skipped`; `_eval_obs_mask` on empty input returns `T = 0`; one-class AUC returns 0.5 with CI [0, 1]. All of these fail the corresponding rule.
- **E18 — E13 replication.** As in the table.
- **E19 — measured contamination on `DEV` (mutation-weighted mean of `1 − P`, donors in `D_95`).**

| Arm | `P ≥ 0.95` | `0.70 ≤ P < 0.95` | share of matched set at `P ≥ 0.95` |
|---|---|---|---|
| `SBS17b T>G` | 0.025 | 0.140 | 0.63 |
| `SBS7a C>T` | 0.023 | 0.172 | 0.37 |
| `SBS13 C>G` | 0.011 | 0.107 | 0.93 |
| `SBS2 C>T` | 0.017 | 0.140 | 0.94 |

- **E20 — calibrated oracle-fail test of the `H1b` rule.** Two zero-RC-odd mixture families (additive + RC-even target with a flat contaminant; additive target with an oppositely-signed additive contaminant). Component contrast was scaled until the mixture reproduces each arm's observed `‖theta_odd‖` at `P ≥ 0.95` under the E19 contamination. 16 replicates per cell at the arm's donor count and burden, scored with clauses (ii) + (iii) of the rule.

| Arm | Mixture: expected `R_proj` | Mixture passes | `DEV` observed `R_proj` [95% CI] |
|---|---|---|---|
| `SBS17b T>G p23` | 0.62–0.66 | 0/32 | 1.052 [1.021, 1.076] |
| `SBS7a C>T m32` | 0.32–0.36 | 0/32 | 1.168 [0.830, 1.368] |
| `SBS13 C>G p23` | 0.70–0.72 | 4/32 | 0.984 [0.867, 1.012] |
| `SBS2 C>T p23` | 0.73–0.74 | 1/32 | 0.973 [0.923, 1.033] |

  A genuine RC-odd interaction with the same contamination structure gives `R_proj` 1.00–1.09 and passes 12/12 in all 32 uncalibrated configurations I ran. Limits: one seed; two mixture families; 16 replicates per cell; it assumes `SigProfiler` posteriors are calibrated, so that `1 − P` is the contamination; and it assumes `VAL_DEV` has a bin structure like `DEV`. In an uncalibrated run with 4% contamination at `P ≥ 0.95` against 7–10% below it, a strong mixture passed in up to 12/12 replicates, so the rule's power depends on the contamination contrast, which is measured here on `DEV` only.

### Steers

**[T11-S18] [WORDING] — State the `H1b` benchmark and power correctly.**
- Do not cite E15's `R_proj = 0.06–0.08` as what a mixture would give under `H1b` (`VAL_DEV_PREREG.md` H1b, handoff §3A, `LAB_NOTEBOOK.md` Entry 010, `STATUS.md`). E15 compares independent pools; `H1b` compares nested sets on matched donors. The calibrated expectation is 0.32–0.74 by arm (E20).
- In the `AUDIT 2` handoff, report for each `H1b` arm the share `n_mut_p95_matched / n_mut_p70_matched` (already in the runner output). Describe any arm above 0.90 as lower-power: on `DEV` that is `SBS13 C>G p23` and `SBS2 C>T p23`.
- Commit a synthetic oracle-fail test of the `H1b` rule that calls `paired_donor_bootstrap_purity` (no real data, no change to any locked file) with the `AUDIT 2` handoff. The committed package has none; E20 is the auditor's.
- Keep the scope sentence already in the pre-registration: labelled-signature contamination only, resting on `SigProfiler` posterior calibration.

**[T11-S19] [WORDING] — What each hypothesis licenses after `VAL_DEV`.**
- `H1a` and `H1c` establish replication of a frozen direction above `M2`. They do not establish a genuine RC-odd interaction: the builder's own panel passes zero-odd mixtures 6/6 on class arms and on a single trinucleotide. In the decision map, "cross-trinucleotide mixture-free claim" means free of mixing across trinucleotide strata, and must be worded that way.
- The anti-mixture claim extends to the four `H1b` arms that pass, and to no other arm.
- `SBS7a C>T p23` is in `H1a`, in `H1c` (`TCC>T p23`) and in the `H2` `SBS7a_vs_SBS2` direction, and it loses signal with purity on `DEV` (`R_proj` 0.731 [0.576, 0.823]). Wherever it is reported it carries that label. `SBS40 C>A p23` and `SBS1 C>T p23` are in `H1a` with no `H1b` arm; say so.
- `H2` licenses "frozen directions separate labelled classes in unseen donors". It is not evidence against mixtures.

**[T11-S20] [WORDING] — Residual selective reporting.**
- The handoff says every row of every table is listed. `single_trinuc_mix2_cv` has 27 rows; the handoff shows the five `H1c` arms. Six of the omitted rows are null or negative (for example `SBS2_TCT>T m32 p95` −4.89, 0/5; `SBS1_TCG>T p23` −1.65; `SBS40_CCA>A p23` −3.35; `SBS17b_CTT>G p23_nohd` 0.0).
- The frozen `v03b` JSON holds a single-cohort E13 whose CI excludes 0.50 at 20,000 SNVs (0.556 [0.503, 0.607]; 0.540 at 4,800) and an E14 of 0.371 [0.311, 0.433]. The handoff reports only the companion script's more favourable recomputation. E18 says the 0.556 is chance, so the conclusion stands, but both numbers belong in the table.
- E14's low-burden shift is called conservative. It is conservative only when the higher-burden class is the positive class; with labels reversed the same shift reads as an AUC of about 0.57–0.63. The `H2` thresholds (0.80, lower CI above 0.70) leave margin. State the direction dependence.
- In the `AUDIT 2` handoff, list every arm, pair and cell the runner emits, passing or not.

**[T11-S21] [WORDING] — Conditions on the single `VAL_DEV` run.**
- Before the run, record `sha256sum` of the six locked files, of `verify_polbar_integrity.py`, and of both Opp caches in the handoff. The runner checks only the frozen parameter file and the caches; it does not check itself or its imports.
- Run `run_val_dev_audit2.py --split validation --confirm-audit1-go` once, at a commit where those digests equal the Pass-3 values. Capture stdout. Commit `val_dev_audit2_results.json` unmodified.
- If the run raises (including the nestedness assertion), do not edit a locked file. Record the traceback, count the affected arm as FAIL, and submit the proposed diff for audit before any rerun. The runner writes its JSON only at the end, so a crash leaves no partial result to select from.
- `nonPCAWG` and `chr20` stay sealed. Record the `chr20` access time after the run.
- `verify_sha` in the runner still accepts a `TBD_UPDATE_AFTER_V03B` placeholder. No expected digest equals it today; remove it at the next unlocked revision.
- `AUDIT_STATE.md` still has no Track 11 row.

### Scope

**Read in full:** `HANDOFF_11_WEFT_POLBAR_AUDIT_1_PASS3.md`; `splits/VAL_DEV_PREREG.md`; `scripts/run_val_dev_audit2.py`; `scripts/verify_polbar_integrity.py`; `scripts/v03b_e13_e14_gamma_calibration.py`; `results/v03b_e13_e14_gamma_calibration.json`; `results/val_dev_runner_discovery_dryrun.json`; `LAB_NOTEBOOK.md` Entry 010 and the `STATUS.md` Track 11 line (as the commit diff).

**Read in part:** `scripts/v03b_polbar_audit1_pass3.py` L80–849 and L1057–1873 (the fitters, CV, scores, bootstraps, Modules 1, 2 and 4, the chr22 transfer and `main`); `results/v03b_polbar_audit1_pass3.json` (nestedness, Modules 1, 2 and 4 in full; Module 3 concentration, the five `POLD1 T>C` rows and the LOPO table); `results/frozen_dev_params_v03b.json` (the `H1a`/`H1b`/`H1c`/`H2` blocks and the frozen lists).

**Not read:** `v03b_polbar_audit1_pass3.py` L1–79 (imports and constants, apart from the two cache digests) and L850–1056 (Module 3, Robinson, `DEV`-only and in no `VAL_DEV` hypothesis); the `pcawg_sbs5_transfer_params` and Robinson blocks of the frozen parameter file; `SPLIT_PROTOCOL.md`, `weft_phys_ref.py`, `v01_*`, `v02_*` (digests unchanged since Passes 1–2, not re-read); the `v03` Pass-2 script and JSONs; the internal review `8ee57e02`; every sealed file.

**Not run:** `v03b_polbar_audit1_pass3.py`, `v03b_e13_e14_gamma_calibration.py` and `run_val_dev_audit2.py` (each overwrites a frozen JSON). Real-data numbers are verified against the committed artefacts, not regenerated. The runner's dry-run parity rests on suite 6 and on my comparison of the two JSONs.

**Literature:** none relied on. That `1 − P` measures contamination is an assumption about `SigProfiler` calibration, not a verified fact.

**Scope drift:** none.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

---

---

## Track 11 (`11_weft_polbar`) — `AUDIT 2` (`VAL_DEV` replication) — 2026-12-06 — Verdict: **GO (`VAL_DEV` replication confirmed as pre-registered: `H1a`, `H1b`, `H1c`, `H2`, `H4` pass; `H3` fails and is withdrawn)**; **NO-GO on opening `VAULT_FINAL` today** — it stays sealed pending a pre-unseal check of a locked vault pre-registration and runner (`T11-S22`)

- **Audited:** `f1a53dd6` (results, oracle, track logs) and handoff `HANDOFF_11_WEFT_POLBAR_AUDIT_2.md` (`994a86f`, which is `HEAD`). Between `e408585f` and `HEAD` the only Track 11 changes are three new files (`val_dev_audit2_results.json`, `v03b_h1b_nested_oracle_fail.py`, `v03b_h1b_nested_oracle_fail.json`), `LAB_NOTEBOOK.md` Entry 011 and the `STATUS.md` line. All eight Pass-3 locked files, both Opp caches and the three new files match the handoff §1 digests on disk.
- **Prior steers:** `T11-S18`–`T11-S21` (Pass 3, all `[WORDING]`). Waivers in `AUDIT_STATE.md`: none (the board still has no Track 11 row).
- **Read-only.** No repo file was edited except this log. Auditor scripts lived outside the repo and ran with `PYTHONDONTWRITEBYTECODE=1`. Digests of every Track 11 result JSON, the runner and the pre-registration are unchanged after the audit.
- **What was opened.** `PCAWG` `split == "validation"` and `1000G chr18`, both unsealed by the Pass-3 GO, were read by two auditor scripts (E21, E22). `nonPCAWG` and `chr20` were not opened, listed or hashed; `chr20` was `stat`-ed only.
- **`verify_polbar_integrity.py`:** run by the auditor, 6/6 suites pass.

### Summary

The single `VAL_DEV` run is what the handoff says it is. I re-executed the locked runner with its output path redirected outside the repo, and the result is identical to the committed `val_dev_audit2_results.json` in every field except `elapsed_sec` (E21). An independent parse of the validation split reproduces the cohort totals and the `H1b` matched-set counts exactly (E22). Every pass/fail in the JSON follows from the locked rule, and every handoff table matches the JSON.

The outcome is a real replication, and it is not uniform. `SBS17b T>G p23` is the one arm where a labelled-signature mixture is excluded with margin on both splits. `SBS13 C>G p23` and `SBS2 C>T p23` pass the rule, but on 7 and 4 matched donors with one donor holding 66% and 74% of the mutations, and a calibrated mixture passes the same rule 4–13% of the time at that geometry (E24). `SBS7a C>T m32` fails, and the builder has withdrawn it. `H3` fails and is withdrawn as the decision map requires.

`VAULT_FINAL` cannot be opened on this packet, because nothing in it can run on the vault. The locked runner refuses `nonpcawg` and `chr20` by design, there is no vault pre-registration, and `nonPCAWG` does not have the per-mutation inputs the `PCAWG` hypotheses use. That is a missing artefact, not a defect in the work audited here. Track 03 went through the same step (`VAULT_FINAL` Pre-Unseal Check, this log L1699). `T11-S22` lists what the pre-unseal packet needs.

### Prior-steer verification

| Steer | Tag | Status | Evidence |
|---|---|---|---|
| `T11-S18` | WORDING | **Resolved, with residue** | Matched share reported per arm; the `DEV` arms above 0.90 are flagged; a synthetic oracle-fail test that calls `paired_donor_bootstrap_purity` is committed and its JSON matches the handoff table value for value; the E15 benchmark is superseded. Residue: the handoff's description of the oracle does not match the committed script, and the oracle was run at `DEV` geometry only → `T11-S24`. |
| `T11-S19` | WORDING | **Resolved, with residue** | `SBS7a C>T m32` withdrawn after failing; `SBS7a C>T p23` carries its purity-loss label in `H1a`, `H1c` and `H2`; `SBS40`/`SBS1` marked as having no `H1b` arm. Residue: `H2` rows are labelled "double-validated (`H1b` PASS)", two `H1c` arms are listed as anti-mixture evidence, and the strength of the two APOBEC passes is overstated → `T11-S23`. |
| `T11-S20` | WORDING | **Resolved** | All 27 `single_trinuc_mix2_cv` rows are in the handoff and match the `v03b` JSON (auditor script: 0 mismatches over `N`, `K`, `K_eff`, top share, both `dLL` values and both fold counts). The single-cohort E13 (0.556 [0.503, 0.607]) and E14 (0.371) are reported beside the six-cohort values, and the direction dependence is stated. Every arm, pair and cell the runner emits is listed. |
| `T11-S21` | WORDING | **Resolved, with residue** | Locked files byte-identical (git and digests; file modification times all precede the run). `chr20` access time unchanged. The JSON is the unmodified runner output (E21). Residue: stdout and the pre-run digests are quoted in the handoff, not committed as a log; `AUDIT_STATE.md` still has no Track 11 row → `T11-S25`. |

### Auditor evidence (E21–E24)

- **E21 — reproduction of the locked run.** A wrapper imported `run_val_dev_audit2`, pointed `RESULTS_DIR` at a directory outside the repo and called `main()` with `--split validation --confirm-audit1-go`. The output equals the committed JSON after removing `elapsed_sec` (178.0 s here, 165.1 s there). The committed file is therefore the deterministic output of the locked code on the locked inputs, and whether the builder ran it once or more than once cannot change it.
- **E22 — independent parse of the validation split** (my Pass-3 script with the split filter changed; it shares the builder's loaders' filters but none of the runner's code). Totals: 2,545,548 SNVs at `P ≥ 0.70`, 910 donors, 610,568 at `P ≥ 0.95`, all equal to the JSON. `H1b` matched sets equal the JSON for all four arms (`n_p95`, share, donor count). Mutation-weighted contamination (`1 − P`) on matched donors:

| Arm | `P ≥ 0.95` | `0.70 ≤ P < 0.95` | matched share at `P ≥ 0.95` | matched donors |
|---|---|---|---|---|
| `SBS17b T>G` | 0.025 | 0.145 | 0.640 | 27 |
| `SBS7a C>T` | 0.017 | 0.184 | 0.272 | 23 |
| `SBS13 C>G` | 0.012 | 0.101 | 0.863 | 7 |
| `SBS2 C>T` | 0.021 | 0.104 | 0.840 | 4 |

  The contamination contrast between bins is the same as on `DEV` (E19), so the Pass-3 assumption that `VAL_DEV` would have a bin structure like `DEV` holds. The script also gives `SBS40 C>A` = 114,163 at `P ≥ 0.70`, which confirms that the equality between that count and the `chr18` `T>G p23` `n_test` (also 114,163) is a coincidence: the two numbers come from separate functions and separate files.
- **E23 — seals and timeline.** The filesystem is mounted `relatime`. `chr18`'s access time moved from `2026-12-04 19:20:23` to `2026-12-06 20:48:41`, 16 s before the result file was written (`20:48:57`), and did not move again when I read it. So `chr18` was first read at the end of the committed run and not before. `chr20` is still at `2026-12-04 20:02:26`, before and after my reproduction; under `relatime` any read today would have moved it. The oracle script was last modified at `20:46:44`, before the validation results existed; its JSON was written at `21:12:41`.
- **E24 — the builder's oracle function at `VAL_DEV` geometry.** `_calibrate_and_sample_arm` from the committed oracle script, called unchanged with each arm's `VAL_DEV` donor count, burden, matched share and `‖theta_odd‖` at `P ≥ 0.95` (from the result JSON) and the E22 contamination.

| Arm | Mixture: expected `R_proj` | Mixture passes | Genuine passes | `VAL_DEV` observed `R_proj` [95% CI] |
|---|---|---|---|---|
| `SBS17b T>G p23` | 0.69–0.70 | 0/16 | 8/8 | 1.049 [1.022, 1.079] |
| `SBS7a C>T m32` | 0.27–0.28 | 0/8 | 4/4 | 0.709 [0.536, 0.892] |
| `SBS13 C>G p23` | 0.64 | 2/48 | 24/24 | 0.994 [0.882, 1.061] |
| `SBS2 C>T p23` | 0.69 | 6/48 | 23/24 | 0.962 [0.615, 1.037] |

  Limits: one seed; the builder's two mixture families; equal-sized synthetic donors, whereas the real APOBEC arms are dominated by one donor; it assumes `SigProfiler` posteriors are calibrated. The largest mixture `R_proj` in any replicate was 0.82 for `SBS17b`, 0.91 for `SBS13` and 1.00 for `SBS2`.

### What the `VAL_DEV` result supports

- **`H1a` 7/7, `H1c` 5/5, `H4` 5/5.** Frozen `DEV` directions give positive held-out gains on unseen donors and on `chr18`, with cosines to the `DEV` vectors of 0.977–1.000. This is replication of a direction above `M2`. As in `T11-S19`, it is not evidence against mixtures.
- **`H1b` 3/4.** The family passes, and it could not have passed under a labelled-mixture null: it needs `SBS17b`, and a mixture passes that arm 0/32 (builder) and 0/16 (E24). By arm:
  - `SBS17b T>G p23`: retained on both splits (1.052, 1.049), CI lower bound 1.02 against a mixture ceiling of 0.82. Clean.
  - `SBS13 C>G p23`: 0.994 on 7 donors, `K_eff` 2.1, top donor 66%. A mixture passes 2/48 at this geometry and 4/32 at `DEV` geometry.
  - `SBS2 C>T p23`: 0.962 on 4 donors, `K_eff` 1.7, top donor 74%, CI lower bound 0.61. A mixture passes 6/48 at this geometry and 5/32 at `DEV` geometry. A donor bootstrap over 4 donors is not a 95% interval.
  - `SBS7a C>T m32`: fails. The norm ratio is 0.979 while the projection ratio is 0.709, so at high purity the vector keeps its length and turns away from the `DEV` direction (cosine about 0.72). The observed value sits between the mixture expectation (0.27–0.28) and full retention. It is neither shown to be a mixture nor shown to be genuine.
- **`H2` 4/4.** AUC 0.836–0.933, lower bounds 0.758–0.892, zero-odd controls 0.484–0.527. The classifier claim replicates. `SBS7a_vs_SBS2` rests on a direction that failed or lost signal under purity.
- **`H3` fails** (`rho` 0.325, one-sided `p` 0.113; non-UV 0.273 against a 0.30 floor). `DEV` gave 0.621. Withdrawn, correctly.

### Steers

**[T11-S22] [BLOCKING] — Lock a vault pre-registration and runner, and submit them for a pre-unseal check, before any `VAULT_FINAL` I/O.**
- No committed file can run on the vault. `run_val_dev_audit2.py` raises on `nonpcawg` and `chr20`, accepts only `discovery`/`validation`, and its `PCAWG` loader depends on the `PCAWG` MAF and the per-sample, per-channel `SigProfiler` probability file. "Using frozen `run_val_dev_audit2.py`" is not an available option.
- By the Track 03 pre-unseal handoff, `nonPCAWG` has sample-level exposures and reference profiles, no per-mutation posterior, no MAF filter flags, and its unit is the sample, not the donor. I have not opened `nonPCAWG` and cannot verify this; the Track 11 packet does not describe the cohort at all. `H1a`, `H1b`, `H1c` and `H2` all select mutations by `P ≥ 0.70`, and `H1b` is defined by the `P ≥ 0.95` stratum. The vault pipeline must therefore define an emulated posterior and filter set, and show on `DEV` and `VAL_DEV`, with zero vault I/O, what they do: run the vault code path on `PCAWG` with the emulated inputs and report `H1a`/`H1b`/`H1c`/`H2` beside the official results, arm by arm, including whether `SBS7a C>T m32` still fails on `VAL_DEV` and what the contamination in each emulated purity bin is (E22). If the emulated `P ≥ 0.95` stratum does not reproduce the official `H1b` results, `H1b` is not interpretable on the vault and must be dropped before the run, not after.
- The pre-registration must fix, before the run: the hypotheses carried forward (statistics, frozen parameter file `bc814878…`, thresholds, fold rule, CI methods and seeds unchanged from `VAL_DEV_PREREG.md`); `H3` not run; each family's arm list and fixed denominator with fail-not-drop; for `H1b`, which arms carry a claim, the family rule for that number of arms, whether `SBS7a C>T m32` is run as a reported non-claim arm or omitted, and a minimum donor count and `K_eff` below which an arm counts as FAIL; the cluster unit; the decision map.
- Power. The audit-stage table in `docs/META_PLAN.md` lists power certificates under `AUDIT 2`; the handoff has none. From `DEV` and `VAL_DEV` only, by donor subsampling, state for each arm and pair the donor count and burden at which the rule passes in at least 80% of draws, so that a vault FAIL can be read as non-replication or as an under-sized arm before the result is seen.
- Calibrated `H1b` null. Have the runner call the committed oracle function at each arm's observed vault geometry and print the mixture-expected `R_proj` beside the observed value. I recommend, and do not require, adding "CI lower bound above the mixture expectation" to the vault rule for the APOBEC arms; without it a single APOBEC pass carries a false-pass rate of roughly 4–16%.
- Runner mechanics, as Track 03 did: `--split discovery` and `--split validation` reproduce the two committed JSONs with zero differences other than `elapsed_sec`; the vault mode refuses without an explicit pre-unseal flag; no-overwrite guard on the vault JSON; input digests recorded at run time; the `TBD_UPDATE_AFTER_V03B` placeholder removed. The `T11-S21` crash protocol applies unchanged.
- Any file derived from `nonPCAWG` or `chr20`, including another track's cache or result, counts as vault content for Track 11. Track 03's earlier use of the same data does not burn Track 11's vault, but the pre-registration must state what the builder already knows about the cohort from that work (for example the sample count) and that no Track 03 vault result informed the arm list.
- `chr20`: the `H4` change is one chromosome name and needs no bridge. Label it as the same individuals as `chr22` and `chr18` on an independent chromosome.

**[T11-S23] [WORDING] — State the strength of each `H1b` pass, and keep `H2` and `H1c` out of the anti-mixture evidence.**
- Replace "double-validated" for `SBS13 C>G p23` and `SBS2 C>T p23` with what was shown: the arm passed the pre-registered rule on both splits; on `VAL_DEV` it rests on 7 (or 4) matched donors with `K_eff` 2.1 (or 1.7); a calibrated labelled mixture passes the same rule in about 4–16% of draws. Report matched donors, `K_eff` and top-donor share for every `H1b` arm; they are in the JSON and not in the handoff table.
- `SBS17b T>G p23` is the arm where a labelled mixture is excluded with margin. Say that, and do not lend its margin to the other two.
- Remove "double-validated (`H1b` PASS)" from the `H2` rows. `H2` is not anti-mixture evidence (`T11-S19`).
- Handoff §3 item 1 adds single-trinucleotide `SBS17b CTT>G` and `SBS13 TCA>G` to the designated anti-mixture evidence. They are `H1c` arms and have no `R_proj`. The anti-mixture claim covers the `H1b` arms that pass and no other arm.
- Describe `SBS7a C>T m32` as "not retained in direction at high purity (`R_proj` 0.709, norm ratio 0.979)", not as a demonstrated mixture.

**[T11-S24] [WORDING] — Make the oracle description match the committed script.**
- The handoff describes families `mix1_additive_plus_flat` (`theta_u = +0.55`, `theta_v = −0.55`) and `mix2_add_plus_rceven` (`theta_even = +0.40`), and a genuine component "scaled by [0.55, 0.35]". None of these names or constants is in `v03b_h1b_nested_oracle_fail.py`. The script's families are `mix_add_rceven_vs_flat` and `mix_opposite_additive`, with the amplitude solved by `brentq` to match each arm's `‖theta_odd‖`. The handoff's column headed "add + flat" holds the `add + RC-even vs flat` results, and the column headed "add + RC-even" holds the opposite-additive results.
- "16 seeds" is one generator seed and 16 replicates.
- The arm constants (`c95`, `c70_95`, `share95`, `n_per_donor_p70`, `target_norm95`) are literals. The first three are copied from E19 in this log; the last two have no committed generator. Cite the source of each in the script or generate them.
- The table's "`VAL` share95" column is not simulated; the oracle ran at `DEV` geometry only. E24 covers `VAL_DEV` geometry and may be cited as the auditor's.
- The locked pre-registration still quotes `0.06–0.08`. It cannot be edited; do not quote that figure in any new document.

**[T11-S25] [WORDING] — Record-keeping.**
- Add a Track 11 row to `AUDIT_STATE.md`. It is where `[WAIVED — O.J.R.]` tags and the seal state live, and its absence was already noted in Pass 3.
- For the vault run, commit the captured stdout and the pre-run digest listing as files, not as quotations in the handoff.
- `H4` is a cross-cohort transfer in its parameters (`PCAWG` to `1000G`), but `chr18` and `chr22` are the same individuals. Say so where `H4` is reported.
- Wherever the `DEV` polarity correlation (`rho` 0.621) is mentioned, give the `VAL_DEV` value (0.325, `p` 0.113) and "withdrawn" beside it.

### Scope

**Read in full:** `HANDOFF_11_WEFT_POLBAR_AUDIT_2.md`; `results/val_dev_audit2_results.json`; `scripts/v03b_h1b_nested_oracle_fail.py`; `results/v03b_h1b_nested_oracle_fail.json`; `splits/VAL_DEV_PREREG.md`; `splits/SPLIT_PROTOCOL.md`; `results/v03b_e13_e14_gamma_calibration.json`; `LAB_NOTEBOOK.md` Entry 011 and the `STATUS.md` Track 11 line (as the commit diff).

**Read in part:** `scripts/run_val_dev_audit2.py` L400–578 (the `H4` evaluator and `main`; the rest was read in Pass 3 and the digest is unchanged); `results/v03b_polbar_audit1_pass3.json` (`single_trinuc_mix2_cv` and the single-cohort E13/E14 values, by script); `HANDOFF_03_WEFT_REPAIR_VAULT_PREUNSEAL.md` L1–48 (precedent, and my only source for the `nonPCAWG` schema); `docs/META_PLAN.md` and `AGENTS.md` (the audit-stage lines, by search).

**Not read:** internal review `da09e277`; `v03b_polbar_audit1_pass3.py`, `v02_*`, `v01_*`, `weft_phys_ref.py`, `verify_polbar_integrity.py`, `frozen_dev_params_v03b.json` (digests unchanged since Pass 3, not re-read); every file under `nonpcawg/`; the `chr20` VCF.

**Run:** the locked runner through a wrapper with its output redirected outside the repo (E21); `verify_polbar_integrity.py`; the committed oracle function with other arguments (E24); a validation-split parse (E22). **Not run:** `v03b_h1b_nested_oracle_fail.py` as committed (it overwrites its JSON; its table was checked against the JSON, not regenerated).

**Literature:** none relied on. The `nonPCAWG` schema statement is second-hand from the Track 03 handoff. That `1 − P` measures contamination remains an assumption about `SigProfiler` calibration.

**Scope drift:** none.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

---

---

## Track 11 (`11_weft_polbar`) — `VAULT_FINAL` Pre-Unseal Check — 2026-12-08 — Ruling: **GO** (one-shot `run_vault_final_audit3.py --split vault_final --confirm-audit2-preunseal-go` at SHA `ffabeea6…`, under `VAULT_FINAL_PREREG.md` `2fe0688c…`; reporting bound by `T11-S26`–`T11-S29`)

- **Audited:** `55c0459a` and handoff `HANDOFF_11_WEFT_POLBAR_VAULT_PREUNSEAL.md` (`788c659`). All seven handoff §1 digests and the seven engine digests listed in the pre-registration match the files on disk. Between `e408585f` and `55c0459a` no Pass-3 locked file changed.
- **Prior steers:** `T11-S22` (`[BLOCKING]`), `T11-S23`–`T11-S25` (`[WORDING]`). Waivers in `AUDIT_STATE.md`: none.
- **Read-only.** No repo file was edited except this log. Auditor scripts and their inputs and outputs lived outside the repo and ran with `PYTHONDONTWRITEBYTECODE=1`. Digests of the runner, the pre-registration and every Track 11 result JSON are unchanged after the audit, and no `vault_final_*` file exists.
- **Seals hold.** `nonPCAWG` and `chr20` were not opened, listed or hashed. I `stat`-ed four named files (metadata only). The mount is `relatime`. `chr20` access time is still `2026-12-04 20:02:26`. The `nonPCAWG` mutation file and reference-signature file were last accessed `2026-12-05 08:19:52`, so neither has been read since `2026-12-06 08:19`, which covers all of the `v04` work on 2026-12-08. The access time cannot exclude a read in the 24 h before that.
- **`--split vault_final` was not invoked in any form.** My attempt to run it without the confirm flag, to watch it refuse, was blocked by the session's permission layer, and I did not look for another way. The three guards are verified by reading `main()` L709–717 only (see `T11-S22` below).

### Summary

The packet does what `T11-S22` asked, and the code that will run on the vault is sound. I executed the runner's own vault function on `PCAWG` data rewritten in the `nonPCAWG` file layout: it reproduces the builder's bridge values exactly on `VAL_DEV`, completes on `DEV`, and does not crash on cohorts thinned to 60, 15 and 4 samples (E26). Both regression modes reproduce the committed JSONs with no difference except `elapsed_sec` (E25). The `chr20` `H4` function, run on `chr18`, reproduces the committed `VAL_DEV` `H4` cells (E27).

Two statements in the packet about `H1b` are wrong, and both concern how the result will be read, not what will be run.

1. **The `H1b` power certificate is for a rule without the floor.** `v04_power_certificates_dev_val.py` never applies `M ≥ 7` and `K_eff ≥ 3.0`. Under the rule as locked, `SBS13` at 7 matched donors passes in 36% of draws, not 80% (E28). The locked rule applied to `PCAWG` itself gives `H1b` 2/3 on `DEV` and 1/3 on `VAL_DEV`: a family FAIL on the split that passed 3/4 under the old rule.
2. **The "0/32 mixture false passes" table is a check that cannot fail.** It requires the synthetic mixture to pass the frozen-direction transfer test, which it never does (0/1000 in my runs), so every draw is rejected before the purity rule is consulted. With that artefact removed, the locked rule passes a calibrated mixture in 0.5–6.5% of draws at the floor (E29).

Neither changes the rule, the arm list or the decision map, and the locked decision map already says what to do when the APOBEC arms fail the floor. The run can go ahead. `T11-S26` and `T11-S27` fix the numbers that must be used when the result is read; they are recorded here before the unseal so that the reading cannot be fitted to the outcome.

### Prior-steer verification

| Steer | Tag | Status | Evidence |
|---|---|---|---|
| `T11-S22` | BLOCKING | **Resolved, with residue** | See the itemised list below. Residue → `T11-S26`, `T11-S27`, `T11-S28`. |
| `T11-S23` | WORDING | **Resolved** | `STATUS.md` and handoff §4 give `M`, `K_eff` and top-donor share for every `H1b` arm on both splits; `SBS17b`'s margin is stated separately; "double-validated" is gone from the new documents; `H1c` and `H2` are labelled as not anti-mixture; `SBS7a C>T m32` is described as "not retained in direction at high purity". |
| `T11-S24` | WORDING | **Resolved** | Handoff §4 names the committed families, says one seed and 16 replicates, `DEV` geometry only, cites the source of each literal, and cites E24 for `VAL_DEV` geometry. `0.06–0.08` does not appear in the handoff, the pre-registration or the new `STATUS.md` text. |
| `T11-S25` | WORDING | **Resolved, with residue** | `AUDIT_STATE.md` has a Track 11 row with the seal state. The pre-registration requires committed stdout and pre-run digest files. `chr22`/`chr18`/`chr20` are labelled as the same individuals. `rho` 0.621 is paired with 0.325 (`p` 0.113, withdrawn). Residue: the digest list is written as `sha256sum ...` → `T11-S28`. |

`T11-S22`, item by item:

- **Emulated posterior and filters, validated with zero vault I/O: done.** The bridge JSON shows 20/20 pass/fail agreement with the official results on each split, `SBS7a C>T m32` still failing on `VAL_DEV` (0.727 against 0.709), and contamination per purity bin equal to E22 within 0.004. I confirmed every number in handoff §2 against the JSON. The bridge script was committed before the runner and does not call it; E26 closes that gap.
- **Pre-registration fixes hypotheses, denominators, floors, cluster unit and decision map: done.** `H3` is omitted. Denominators are fixed in code: an arm below a floor, an empty arm and an `H2` pair with fewer than 5 samples in a class are all scored FAIL and stay in the denominator (checked in E26 on thinned cohorts). `SBS7a C>T m32` is run as a diagnostic outside the `H1b` denominator.
- **Calibrated `H1b` null at vault geometry: done.** The runner calls the committed `_calibrate_and_sample_arm` with each arm's observed donor count, burden, matched share, contamination and `‖theta_odd‖`. On `VAL_DEV` it returns 0.684, 0.639 and 0.679 for the three claim arms, in line with E24. If both families fail to calibrate the arm fails; if one fails, the bar is set by the other and the error is written to the JSON.
- **Optional rule adopted:** CI lower bound above the mixture expectation, on all three claim arms, with O.J.R.'s approval per the handoff.
- **Runner mechanics: done.** Regression parity is exact (E25). `--split vault_final` raises before any file is opened unless the confirm flag is given, raises if `--out-path` is given, and raises if `vault_final_audit3_results.json` exists (read, not executed). Seven input digests are computed and written at run time. No `TBD` placeholder remains; `verify_sha_strict` rejects anything but a 64-character match.
- **Prior knowledge and `chr20` label: done.** The pre-registration states that the format was learned from the parent extractor and the Track 03 handoff, that no Track 03 vault result was consulted, and that the arms were fixed from `DEV` before `AUDIT 1`.
- **Power certificates: done for `H1a`, `H1c`, `H2`; wrong for `H1b`** → `T11-S26`.

### Auditor evidence (E25–E29)

Interpreter for everything below: `/home/oliver/micromamba/envs/chimera/bin/python` (Python 3.12.16, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2). The system `python3` has no numpy and cannot run the runner.

- **E25 — regression parity.** `--split discovery --out-path <outside repo>` and `--split validation --confirm-audit1-go --out-path <outside repo>`. Each output equals the committed JSON in every field except `elapsed_sec`. These two modes call the `VAL_DEV` runner's functions, so they show the environment and the locked engine are intact; they do not exercise the vault function.
- **E26 — the vault function itself, on `PCAWG`.** I wrote `DEV` and `VAL_DEV` to the scratchpad in the layout `eval_nonpcawg_vault` parses (an 11-column mutation file with no filter flags, the `PCAWG` exposure table, and the 96-channel matrix inferred from `DEV` exactly as the bridge script infers it), pointed the runner's three `nonPCAWG` path constants at those files, replaced the `PCAWG`-overlap exclusion with an empty list, and called `eval_nonpcawg_vault` unchanged.
  - `VAL_DEV`: 942 clean samples, 2,501,438 mutations at `P ≥ 0.70`, 607,940 at `P ≥ 0.95`, 8,780 dropped by the 10-bp rule, all equal to the bridge JSON. Over all 7 `H1a` arms, 5 `H1c` arms, 4 `H2` pairs and 4 `H1b` arms, every count, `K_eff`, `dLL`, AUC, CI, `R_proj` and contamination value equals the bridge's emulated value: 0 mismatches.
  - Family results under the locked rule: `VAL_DEV` `H1a` 7/7, **`H1b` 1/3**, `H1c` 5/5, `H2` 4/4; `DEV` `H1a` 7/7, **`H1b` 2/3**, `H1c` 5/5, `H2` 4/4.

| Arm | Split | `M` | `K_eff` | `R_proj` [95% CI] | Mixture expectation | Floor | Locked rule |
|---|---|---|---|---|---|---|---|
| `SBS17b T>G p23` | `DEV` | 28 | 13.31 | 1.050 [1.019, 1.075] | 0.695 | ok | PASS |
| `SBS17b T>G p23` | `VAL_DEV` | 28 | 15.54 | 1.046 [1.018, 1.077] | 0.684 | ok | PASS |
| `SBS13 C>G p23` | `DEV` | 10 | 4.14 | 0.995 [0.918, 1.014] | 0.740 | ok | PASS |
| `SBS13 C>G p23` | `VAL_DEV` | 7 | 2.12 | 1.002 [0.901, 1.085] | 0.639 | **fails** | FAIL |
| `SBS2 C>T p23` | `DEV` | 6 | 2.85 | 0.975 [0.922, 1.034] | 0.739 | **fails** | FAIL |
| `SBS2 C>T p23` | `VAL_DEV` | 5 | 1.87 | 0.948 [0.587, 1.028] | 0.679 | **fails** | FAIL |

  - Thinned `VAL_DEV` cohorts of 60, 15 and 4 samples complete without error, including arms with zero matched samples. Peak memory on one `PCAWG` half was 7.7 GB on a 15 GB machine; one half took about 10 minutes.
  - Limits. The real file's column layout is not tested; the runner uses the same column indices as the parent extractor and as Track 03's vault runner, which ran on this file (inference from code, not from opening the file). The matrix here is inferred from `PCAWG` posteriors, which makes agreement with those posteriors high by construction; on the vault the matrix is the COSMIC reference file and the exposures come from a separate attribution, so how well the emulated posterior tracks contamination there cannot be checked before the run.
- **E27 — `chr20` `H4` function.** It is a copy of the `VAL_DEV` `H4` function. A line diff shows only the removed chromosome argument, the removed guard and `chr22` cache check, and the added provenance field. Executed with `chr20` textually replaced by `chr18`, it returns the five committed `VAL_DEV` cells exactly.
- **E28 — power of the rule as locked.** Official `PCAWG` `DEV + VAL_DEV` matched donors (the builder's loader), 200 draws without replacement per size. Each draw is scored with the floor, the transfer test, the purity rule with 1,000 bootstrap draws, and the CI bound against the mixture expectation computed at that draw's own matched share and `‖theta_odd‖`.

| Arm (pooled donors) | `M` | Floor met | Locked rule passes | Passes given floor met | Builder's certificate (no floor) |
|---|---|---|---|---|---|
| `SBS13 C>G p23` (17) | 7 | 0.45 | **0.355** | 0.79 | 0.80 |
| | 8 | 0.565 | 0.485 | 0.86 | — |
| | 9 | 0.74 | 0.705 | 0.95 | — |
| | 10 | 0.83 | 0.79 | 0.95 | 0.967 |
| | 12 | 0.995 | 0.955 | 0.96 | — |
| | 15 | 1.00 | 1.00 | 1.00 | 1.00 |
| `SBS2 C>T p23` (10) | 7 | 0.775 | **0.775** | 1.00 | 1.00 |
| | 8 | 0.955 | 0.955 | 1.00 | — |
| | 9 | 1.00 | 1.00 | 1.00 | — |

  The CI rule itself costs almost nothing once the floor is met. The cost is the floor: in `PCAWG` the APOBEC arms are dominated by one or two donors, so `K_eff ≥ 3.0` needs about 10–12 matched donors for `SBS13` and 8 for `SBS2` to be met 80% of the time. Limits: `SBS2` has only 10 pooled donors, so its draws overlap heavily; the pooled set includes the `DEV` donors that defined the frozen directions, which favours passing; `SBS17b` was not simulated (stopped for compute; both real halves pass the floor with `K_eff` above 13).
- **E29 — false-pass rate of the locked rule under a calibrated mixture.** Builder's two mixture families, calibrated to the pooled `SBS13 C>G p23` geometry (matched share 0.898, contamination 0.012 and 0.103), 200 draws each.

| Family | `M`, design `K_eff` | Transfer test passes | Purity rule passes | Purity rule + CI bound passes |
|---|---|---|---|---|
| add + RC-even vs flat | 7, 3.22 | 0/200 | 38/200 | **13/200** |
| add + RC-even vs flat | 7, 7.0 | 0/200 | 36/200 | 9/200 |
| add + RC-even vs flat | 10, 4.43 | 0/200 | 21/200 | 5/200 |
| opposite additive | 7, 3.22 | 0/200 | 3/200 | 2/200 |
| opposite additive | 7, 7.0 | 0/200 | 1/200 | 1/200 |

  The transfer test rejects every synthetic draw because the synthetic mixture's direction has nothing to do with the frozen `SBS13` direction. That is a property of the simulation, not protection: if the `PCAWG` signal were a labelled mixture, the frozen direction would be that mixture's direction, and the same mixture in `nonPCAWG` would pass the transfer test. The builder's `eval_fpr_under_weights` includes the transfer test, which is why it reports 0/32 at every geometry, including the small equal-donor geometry where E24 found passes. The last column is the honest figure: the CI bound cuts mixture passes by a factor of three to four, to 2.5–6.5% for the stronger family at the floor. Not run: `SBS2`, and the sixth `SBS13` configuration (stopped for compute).

### Steers

**[T11-S26] [WORDING] — Use the locked rule's power, not the certificate's, when reading `H1b`.**
- Pre-registration §3 and handoff §3 state `SBS13` "`M = 7`: 80.0%" and that the floor plus CI rule "costs 0% genuine power". Those figures come from a rule with no floor. Do not quote them in any new document. Quote E28, or a committed recomputation that applies the floor.
- Read each `H1b` claim arm in this order, and report which case applies: (a) floor not met → the arm is under-sized and uninformative, not a non-replication; (b) floor met and `max_expected_R_proj ≥ 0.85` → the mixture null is indistinguishable from retention at that matched share, uninformative; (c) floor met, rule fails → non-replication, with power about 0.8–1.0 on `PCAWG`-like donors; (d) pass.
- State beside the vault result that the locked rule gives `H1b` 2/3 on `DEV` and 1/3 on `VAL_DEV`. A family FAIL through floor failures on both APOBEC arms is therefore the expected outcome for a cohort the size of a `PCAWG` half. Under the locked decision map it restricts the anti-mixture claim to `SBS17b T>G p23`; it is not to be worded as evidence against the APOBEC arms.
- `H1a`, `H1c`, `H2` certificates stand as rough guides: 30 draws per grid point (several curves are non-monotone), pooled donors that include `DEV`, and the `H2` curve omits the zero-odd control condition. Report each vault arm's sample count beside its `K_80`.

**[T11-S27] [WORDING] — Do not quote "0/32 mixture FPR"; state what the transfer test does not protect against.**
- The `mixture_fpr_table` in `v04_power_certificates_dev_val.json`, and the "0/32" figures that the pre-registration and handoff take from it, cannot be non-zero (E29). Do not quote them in any new document.
- For the false-pass rate of the locked rule at the floor, cite E29 as the auditor's (`SBS13` geometry: 2.5–6.5% for the stronger family, 0.5–1% for the other), or commit a simulation that scores the purity rule and CI bound without the transfer test.
- Where `H1b` is described, do not present `tx_ok` as anti-mixture evidence. It tests agreement with the frozen direction.
- `SBS13` and `SBS2` are carried by largely the same APOBEC samples. Two APOBEC passes are not two independent confirmations; say so if the family passes on those two arms.

**[T11-S28] [WORDING] — Pin the run procedure before the one-shot run.**
- Interpreter: use the environment that reproduces E25 (the system `python3` fails at import). Write the interpreter path and the numpy, scipy and pandas versions at the top of the pre-run digest file.
- The pre-registration's `sha256sum ...` is to cover: the runner, `VAULT_FINAL_PREREG.md`, `frozen_dev_params_v03b.json`, the six imported engine modules, `hg19_bilateral_opp_cache.npz`, and the two `v04` scripts and JSONs. It must not include any `nonPCAWG` or `chr20` file; the runner hashes those itself.
- Capture stderr with stdout (`> results/vault_final_audit3_stdout.log 2>&1`), so that a refusal or traceback is in the committed log.
- Run it alone. A `PCAWG` half peaked at 7.7 GB on this 15 GB machine and the size of `nonPCAWG` is unknown; an out-of-memory kill is a crash before the JSON is written, and the crash protocol then applies unchanged: stop, do not edit the runner or pre-registration, report.
- Commit the digest file, the stdout log and the result JSON before any analysis, and update the Track 11 row in `AUDIT_STATE.md`.

**[T11-S29] [WORDING] — What the `AUDIT 3` handoff must report beside the pass/fail table.**
- For every `H1b` arm, claim and diagnostic: `M`, `K_eff`, top-sample share, matched share, both contamination values, `floor_ok`, `tx_ok`, base rule, CI bound, `max_expected_R_proj`, and any oracle family error.
- Sample QC and parse counts (`n_excl_pcawg_overlap`, `n_excl_acc_lt_070`, `n_excl_art_gt_005`, `n_ref_mismatch`, mutations at each threshold). A reference mismatch rate far from the 0 seen on `PCAWG`, or a clean-sample count far from the exposure-row count, is to be reported as a parse or build problem before any hypothesis is discussed.
- Describe the vault purity strata as emulated: the posterior is computed from sample exposures and the COSMIC reference profiles, and its agreement with a per-mutation `SigProfiler` posterior was shown on `PCAWG` only (E26 limits).
- The cluster unit is the sample. If sample identifiers show several samples from one donor, say so; `K_eff` and every bootstrap interval then overstate the number of independent units.
- `T11-S23` continues to apply to the vault result: per-arm strength, `SBS17b`'s margin not lent to other arms, `H1c` and `H2` outside the anti-mixture claim.

### Scope

**Read in full:** `HANDOFF_11_WEFT_POLBAR_VAULT_PREUNSEAL.md`; `splits/VAULT_FINAL_PREREG.md`; `scripts/run_vault_final_audit3.py`; `scripts/v04_validate_nonpcawg_bridge_on_pcawg.py`; `scripts/v04_power_certificates_dev_val.py`; `scripts/v03b_h1b_nested_oracle_fail.py`; the Track 11 row of `AUDIT_STATE.md`; the `STATUS.md` and `LAB_NOTEBOOK.md` (Entry 013) changes since `f1a53dd6`, as a diff; my `AUDIT 2` entry.

**Read in part:** `results/v04_nonpcawg_bridge_validation.json` and `results/v04_power_certificates_dev_val.json` (every arm, pair, concordance block and grid row, printed by script); `scripts/run_val_dev_audit2.py` L60–533; `scripts/v03b_polbar_audit1_pass3.py` (`cluster_concentration`, `run_5fold_mix_cv`, `paired_donor_bootstrap_purity`); `/home/oliver/code/WEFT/benchmarks/a1_nonpcawg_extract.py` L103–165 and L244–300 (parent pipeline code, not data); `workspaces/03_weft_repair/scripts/v04_vault_final_confirmatory.py` (the parse lines, by search); `HANDOFF_03_WEFT_REPAIR_VAULT_PREUNSEAL.md` L1–48.

**Not read:** internal review `71665af0`; `verify_polbar_integrity.py`; `v01_*`, `v02_*`, `weft_phys_ref.py`, `frozen_dev_params_v03b.json` (digests only; used through the code); `VAL_DEV_PREREG.md` and `SPLIT_PROTOCOL.md` (not re-read); any Track 03 result file; every file under `nonpcawg/`; the `chr20` VCF.

**Run:** both regression modes with `--out-path` outside the repo (E25); the runner's `eval_nonpcawg_vault` on `PCAWG`-derived files (E26); the `chr20` `H4` function retargeted to `chr18` (E27); subsampling and mixture simulations that import the builder's committed functions (E28, E29).

**Not run:** `--split vault_final` in any form; `verify_polbar_integrity.py` (builder reports 6/6; I ran it at `AUDIT 2` and the files it covers are unchanged by digest); the two `v04` scripts as committed (each overwrites its JSON; the bridge was reproduced through E26, the power JSON was not regenerated). E28 for `SBS17b` and E29 for `SBS2` were stopped at O.J.R.'s instruction to limit compute.

**Literature:** none relied on. The `nonPCAWG` layout is second-hand from the parent extractor's code and the Track 03 handoff. That `1 − P` measures contamination remains an assumption about `SigProfiler` calibration.

**Scope drift:** none.

### Go / No-Go

**GO.** O.J.R. may authorise one run of `run_vault_final_audit3.py --split vault_final --confirm-audit2-preunseal-go`, at runner SHA `ffabeea6009ccec27a41d8835a14d9795163336cd028c2a867fcc33e9428f6ce`, under the procedure in pre-registration §4 as pinned by `T11-S28`. Nothing in the runner or the pre-registration needs to change, and neither may change after this entry.

The result is read under `T11-S26` and `T11-S27`: the `H1b` power and false-pass figures in E28 and E29 replace the ones in pre-registration §3, and they are fixed here before the vault is opened.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

---

## Track 11 (`11_weft_polbar`) — `AUDIT 3` (`VAULT_FINAL`: `nonPCAWG` + `1000G chr20`) — 2026-12-08 — Verdict: **`VAULT_FINAL` replication VERIFIED (`H1a` 6/7, `H1b` 3/3, `H1c` 5/5, `H2` 4/4, `H4` 5/5 under the locked pre-registration). The confirmatory record is closed; Track 11 may graduate to Mode C once `T11-S30` is fixed.**

Audited: handoff `docs/audit/HANDOFF_11_WEFT_POLBAR_AUDIT_3.md` at `d71a732`; raw artifacts at `VAULT_RAW_COMMIT` `a54130e04f2da7690419e3100d093be7006e2495`; runner `ffabeea6…`; pre-registration `2fe0688c…`.

### Summary

The run was a single run of the locked code, the committed outputs are the ones that run wrote, and every pass/fail flag follows from the pre-registered rules. The result is stronger than I expected at the pre-unseal check: all three `H1b` cohorts cleared the `M ≥ 7`, `K_eff ≥ 3.0` floor by a wide margin, so the floor-power problem in E28 did not arise.

Three things need correcting or bounding, none of which changes an outcome:

1. **Two SHA256 digests in the handoff are wrong after the first 8 characters** (results JSON and stdout log). The files themselves are intact. → `T11-S30`.
2. **Several numbers in the handoff come from no committed script** (build line counts, donor-stem audit, cohort overlap). I reproduced the ones that matter. → `T11-S31`.
3. **`H1b` 3/3 is two independent signals, not three**, each drawn largely from one study, and `SBS2` is the weakest. → `T11-S32`.

### Prior steers (`T11-S26`–`T11-S29`)

| Steer | Tag | Status | Evidence |
|---|---|---|---|
| `T11-S26` | WORDING | **Resolved** | Handoff §3.2, Entry 014, `STATUS.md` and `AUDIT_STATE.md` quote E28 verbatim (checked row by row against my table), give the locked-rule `PCAWG` results (2/3 `DEV`, 1/3 `VAL_DEV`) beside the vault result, and put `K` next to `K_80`. No unfloored power figure appears in any new document. |
| `T11-S27` | WORDING | **Resolved** | "0/32" is not quoted. E29 is quoted correctly. The handoff states that `tx_ok` is not anti-mixture evidence and that the runtime oracle's 0/16 tallies are not false-pass rates. `SBS2`/`SBS13` overlap is quantified. |
| `T11-S28` | WORDING | **Resolved** | Digest file carries interpreter and versions, lists the 14 files I named and no vault file; all 14 still match disk. Timeline in E30. Raw outputs committed 27 s after the run ended, before the notebook entry. |
| `T11-S29` | WORDING | **Resolved, with residue** | Every required `H1b` field, QC count, the emulated-strata caveat and the cluster-unit statement are present and match the JSON. Residue: one transcription error and the unscripted numbers → `T11-S30`, `T11-S31`. |

No steer carries a `[WAIVED — O.J.R.]` tag.

### Auditor evidence (E30–E34)

- **E30 — one run, on the locked code, after the GO.**
  - Pre-unseal GO committed 11:47:42 UTC (`5173532`); digest file written 12:35:33; result JSON and stdout log both last modified 13:07:04.95; raw commit `a54130e` at 13:07:31.
  - 13:07:04.95 minus the logged 1188.4 s is 12:47:16.55. The access time of `WGS_Other.20180413.simple.gz` is now 12:47:16.550, and the two `nonPCAWG` CSVs and the `chr20` VCF are within 0.15 s of it. At the pre-unseal check I recorded these access times as 5 and 4 December. The filesystem is `relatime`, so the first read after that check is the one stamped. It coincides with the start of the committed run; there was no earlier read today.
  - `git log` shows one addition of the three result files and no later change. The runner and pre-registration are unchanged since `55c0459`. Runtime SHA256s inside the JSON match the handoff table.
- **E31 — the JSON supports every reported outcome.**
  - 0 non-finite values. I re-derived the `H1a` pass flags from fold counts and signs (7/7 agree, including the `SBS40 C>A` fail at 3/5 folds on both the CV and the frozen-transfer test).
  - Every number in handoff §3.1–§3.6 was compared with the JSON. One mismatch: `SBS17b_CTT>G__p23__p70` top-cluster share is **0.1143** in the JSON, 0.0951 in the handoff.
  - Handoff digests: the result JSON on disk and at `a54130e` is `787b84c4249db280ba7061999dca4939b3c88e63ca6fec9c82b5de1bc77689b7`; the handoff prints `787b84c4514e0aa6…`. The stdout log is `10b0131786c310db15a500c85428fb9efa5e9022b0dc01c198314dd8429eec92`; the handoff prints `10b01317aa7b703d…`. Both agree for 8 characters and then diverge, so the tails were not produced by a command. The digest-file hash `c3e5dfbf…` is correct.
- **E32 — sample funnel and cohort membership, recomputed from the exposure table alone** (the runner's own exclusion functions and posterior formula; no mutation file read).
  - 1,865 rows → 149 `PCAWG` overlap, 13 low accuracy, 114 artifact → 1,589 clean, all names unique. Exact agreement.
  - Samples able to contribute a `P ≥ 0.95` channel: `SBS17b` 33, `SBS13` 58, `SBS2` 26, `SBS7a` 112. The run's matched counts are 32, 57, 25, 111, one fewer each.
  - All 26 `SBS2` samples are among the 58 `SBS13` samples. `SBS17b` shares one sample with `SBS13` (`pfg144T`) and none with `SBS2` or `SBS7a`. This confirms the handoff's overlap statement up to the one sample per cohort that drops out after the mutation file is read.
  - The builder's stem heuristic gives the same 15 pairs. I read all four cohorts' sample names; I see no same-donor pair in any of them.
- **E33 — the `PCAWG` exclusion holds under looser matching.** The runner's prefix rule skips `PCAWG` donor IDs shorter than 7 characters, and the vault cohorts use ID families that `PCAWG` also uses (`PD…`, `MELA_…`, `LP600…`, `SS600…`). I reduced every retained `nonPCAWG` name and every value in the `PCAWG` sample sheet to a stem (`PD<digits>`, `MELA<number>`, otherwise alphanumerics only) and intersected: **0 retained samples match.** The 149 excluded are mostly prostate, CLL, kidney, liver and medulloblastoma.
- **E34 — what the `H1b` cohorts are.**

| Arm | Samples (potential) | Composition | Observed `R_proj` [CI] | Mixture: expected / largest of 32 draws |
|---|---|---|---|---|
| `SBS17b T>G p23` | 33 | 20 stomach (`pfg…T`, one study), 9 oesophagus, 2 breast, 2 pancreas | 1.047 [1.021, 1.077] | 0.683 / 0.771 |
| `SBS13 C>G p23` | 58 | 52 breast (51 `PD…a`, one series), 6 other | 1.040 [1.008, 1.091] | 0.730 / 0.864 |
| `SBS2 C>T p23` | 26 | subset of the `SBS13` row (22 breast) | 0.958 [0.834, 1.045] | 0.651 / 0.843 |
| `SBS7a C>T m32` (diagnostic) | 112 | 111 melanoma | 1.057 [0.859, 1.251] | 0.287 / 0.312 |

  - In every arm the observed point estimate is above all 32 synthetic mixture draws at that arm's own geometry.
  - For `SBS2` the observed lower CI bound (0.834) is below the largest mixture draw (0.843). The locked rule compares the bound with the mixture *expectation* (0.651), so the arm passes as registered, but its separation from the mixture's sampling tail is the thinnest of the three.
  - `SBS40 C>A p23` failed with `K` = 203 against `K_80` = 100 and `N` = 45,222 against `N_80` ≈ 32,300. By the builder's own certificate it was adequately powered, so this is a non-replication, not an under-powered arm.

### Steers

**[T11-S30] [BLOCKING — for any downstream citation of the handoff as the provenance record] — Correct the two digests and the one transcribed value.**
- Replace the result-JSON and stdout-log digests in handoff §1 with the `sha256sum` output (values in E31). Paste them from the command; do not retype.
- Correct `SBS17b_CTT>G__p23__p70` top share to 0.1143 in handoff §3.3.
- The artifacts need no change and must not be touched.

**[T11-S31] [WORDING] — Numbers without a committed script are post-hoc and must be labelled or scripted.**
- No committed script produces: the build line counts (286,190 / 24,128,128 / 1,298,379), the "170 inactive samples, notably due to `GRCh38`" attribution, the stem audit, the `SBS2 ⊂ SBS13` and `SBS17b` overlap counts, "31/32 non-APOBEC", or the `SBS40` stem pair.
- For the funnel, stems and overlap, cite E32 as the auditor's or commit a read-only script. For the build counts and the `GRCh38` attribution, commit a script or drop them; I did not verify them, and a sample is also inactive when no channel reaches posterior 0.70, which has nothing to do with the build.
- Any further analysis of `nonPCAWG` or `chr20` is exploratory from here on and is to be labelled so.

**[T11-S32] [WORDING] — How the vault result may be stated.**
- `H1b`: two independent signals. `SBS17b` (stomach and oesophagus) is the primary one. `SBS13` and `SBS2` are one APOBEC cohort that is 90% breast tumours from one series; `SBS2` is a subset of it with the thinnest margin (E34). Do not write "three arms replicate" without that sentence beside it.
- Report cohort composition (E34). Each claim cohort is dominated by one study, so "replicates in an independent cohort" means one further study per signal, not a pan-cancer result.
- The anti-mixture statement covers two synthetic families calibrated to each arm, contamination by labelled signatures, and purity strata that are emulated on `nonPCAWG`. Keep all three qualifiers.
- `SBS40 C>A p23`: state it as a non-replication at adequate certified power (E34). The handoff says both "roughly half" and "~40%" of the `PCAWG` burden; the figures are 45% of `DEV` and 40% of `VAL_DEV`, and neither explains the failure given `N_80`.
- `H4`: the `T>G p23` cell has transferred-`M3` below the mixture model (−10.81). `H4` is evidence for direction above `M2` on a third chromosome in the same individuals, and nothing more.
- Independence of `nonPCAWG` from `PCAWG` is at the level of samples (E33). The signature definitions and per-sample exposures used for labelling were, as I recall, extracted jointly across both collections (inference from memory, not verified in this pass); if so, say that labels are not independent.

### Scope

**Read in full:** `HANDOFF_11_WEFT_POLBAR_AUDIT_3.md`; `vault_final_audit3_prerun_digests.txt`; `vault_final_audit3_stdout.log`; `vault_final_audit3_results.json` (every arm, pair and cell, printed by script); `VAULT_FINAL_PREREG.md`; `LAB_NOTEBOOK.md` Entry 014, the `STATUS.md` change and the `AUDIT_STATE.md` Track 11 row (as the `eece2ce` diff); my pre-unseal entry (E28, E29, `T11-S26`–`S29`).

**Read in part:** `run_vault_final_audit3.py` L105–126 and L150–334 (re-read; read in full at the pre-unseal check, digest unchanged).

**Vault files opened by me (after the run, read-only):** `nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv` and `sigProfiler_SBS_signatures_2019_05_22.csv` (E32, E33); the `PCAWG` sample sheet and split manifest through the runner's loader. `stat` only on `WGS_Other.20180413.simple.gz` and the `chr20` VCF.

**Not read / not run:** `WGS_Other.20180413.simple.gz` and the `chr20` VCF contents; no rerun of the vault runner (one-shot; `H1a`/`H1b`/`H1c`/`H2`/`H4` values are therefore taken from the committed JSON, with the code path verified on `PCAWG` at the pre-unseal check, E25–E27); `verify_polbar_integrity.py`; internal review `ff339f7f`; the post-mutation-file membership of each cohort (E32 is the pre-filter superset); the build line counts.

**Auditor scripts** (scratchpad, not committed): `expo_check.py`, `ov_check.py`.

**Literature:** none verified. The joint-extraction remark in `T11-S32` is inference from memory.

**Scope drift:** none. No model auditing, nucleosome phasing or CRISPR data.

*No `[WAIVED — O.J.R.]` tag was applied by the auditor.*

---
