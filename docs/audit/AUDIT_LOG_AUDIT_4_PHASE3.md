# `AUDIT 4` Log — Phase 1 + Phase 3 (`P3-A`, `P3-B`, `P3-C`, `P3-E`) — `weft-repair`

- **Auditor:** Claude Fable (external, read-only)
- **Date:** 2026-12-08
- **Audited commit:** `f609ae3` (handoff packet [`HANDOFF_03_WEFT_REPAIR_AUDIT_4_PHASE3.md`](HANDOFF_03_WEFT_REPAIR_AUDIT_4_PHASE3.md))
- **Baseline:** promotion commit `44f8b08` (`AUDIT 3: GO`, 27/27)
- **Mode:** read-only. No pipeline code, result, pre-registration or status file was edited. No confirmatory script was rerun. This log is the only file written.

---

## Verdict: CONDITIONAL GO

The 27/43 Phase 3 scorecard reproduces exactly, and no code or provenance defect was found that changes any primary decision. Advance to Phase 2 / Mode C (`M1`–`M7`) once the three `[BLOCKING]` steers in §4 are closed. All three are documentation or post-hoc-script fixes; none needs a confirmatory rerun.

---

## 1. Frozen `AUDIT 1–3` artifacts

| Check | Result |
|---|---|
| Commits touching `scripts/v03_val_dev_confirmatory.py`, `scripts/v04_vault_final_confirmatory.py`, `scripts/weft_phys.py`, `results/v*` in `44f8b08..HEAD` | none |
| `v03_val_dev_confirmatory.py` SHA256 | `1eec3f69…d7ee` — matches lock |
| `v04_vault_final_confirmatory.py` SHA256 | `dd04cabe…aff6` — matches lock |
| `v01_frozen_dev_sbs2_sbs13_template.json` SHA256 | `9e0430e2…befe` — matches lock |
| `diff -u scripts/weft_phys.py src/weft_repair/phys.py` | empty |
| `weft-repair-verify` | 57/57 (`verify_vault_final_parity.py`) and 105/105 (`verify_audit1_pass2_parity.py`) |
| `python -m unittest discover -s tests` | 17 tests, OK |
| Working tree after running the above | clean |

Nine non-frozen legacy scripts were edited in `b6a38d0`, including `v01_killgate_a0_sbs5_and_chr22.py` and `v01_pcawg_sbs2_vs_sbs13_dev.py`. Every changed line was read: all are path constants (`WEFT_ROOT`, `WEFT_SCRATCH_DIR`, `WEFT_RADON_SCRIPTS`, and `ROOT`/`RES`/`STATUS` in `verify_audit1_pass2_parity.py`). No statistical line changed. The handoff phrase "zero frozen files touched" is accurate for the frozen set; it should not be read as "no `v01*` script touched".

`LAB_NOTEBOOK.md` is append-only since promotion (161 insertions, 0 deletions).

---

## 2. Pre-registration provenance

### 2.1 Script hashes

`git show <commit>:<script> | sha256sum`, disk hash, and JSON `script_sha256` all agree:

| Track | Commit | SHA256 | Git blob | Disk | JSON |
|---|---|---|---|---|---|
| `P3-A` | `df56b39` | `ee8c00cb…17aa` | ✓ | ✓ | ✓ |
| `P3-B v1` (archived) | `2f88b66` | `2f115a0d…6c02` | ✓ | n/a (superseded) | ✓ |
| `P3-B v2_strandfix` | `83c926b` | `6ad44c09…0918` | ✓ | ✓ | ✓ |
| `P3-C` | `36bae39` | `e73cdfe6…3a74` | ✓ | ✓ | ✓ |
| `P3-E` | `bc8e8b0` | `3f68bcef…258c` | ✓ | ✓ | ✓ |

No commit touches any `scripts/p3*.py` or `src/` after its lock commit (the only later commit touching `scripts/` adds `verify_phase3_parity.py`).

### 2.2 Amendment diffs

- **`2f88b66 → 83c926b` (P3-B):** three hunks only — the output filename, L627 `ric = (rb == "G")` → `ric = False`, and a new dry-run self-test. No statistical rule changed.
- **`64d54c1 → bc8e8b0` (P3-E):** one hunk only, inside `run_p3e_2_taylor` — header lookup by column name instead of position. No `P3E-1` or `P3E-3` code changed.
- **`9de1751 → 2f88b66` (P3-B streaming):** 263 insertions / 146 deletions; not reviewed line by line (the resulting file was reviewed instead).

### 2.3 Run ordering and file timestamps

| Track | Lock commit (UTC) | Log birth time | JSON/log mtime | Runtime | Consistent |
|---|---|---|---|---|---|
| `P3-A` | 15:53:30 | 15:53:37 | 16:01:10.400 | 441.81 s | ✓ |
| `P3-B v1` | 16:10:02 | 16:10:08 | 16:17:38.157 | 448.31 s | ✓ |
| `P3-B v2` | 16:20:44 | 16:20:50 | 16:28:24.427 | 452.65 s | ✓ |
| `P3-C` | 16:46:55 | 16:47:08 | 16:52:23.961 | 315.25 s | ✓ |
| `P3-E` | 20:03:44 (amended) | 20:02:50 | 20:04:47.265 | 57.78 s | ✓ (see below) |

- Each log file was created 6–13 s after its lock commit. The `P3-E` log's birth time (20:02:50) follows the *first* lock `64d54c1` (20:02:44) and precedes the amendment: this is the disclosed crashed first run, whose log was then truncated and reused by the second run (ended 20:04:47, so started about 20:03:49, after `bc8e8b0`).
- JSON and log mtimes are identical to the nanosecond on all five pairs. This is natural, not manufactured: the script writes the JSON and prints the final summary within one kernel timestamp tick. On all ten files **ctime equals mtime**, which means no file has been touched or edited since its run ended. That is stronger evidence of unedited logs than the handoff claims, and it covers the `P3-C`/`P3-E` logs that were only committed in `f609ae3`.
- Log contents (pass dictionaries, Holm p-values, runtimes) agree with the JSONs.

### 2.4 Locked inputs

Every `locked_input_sha256` entry in all five JSONs (41 entries including archived `v1`; 32 excluding it) was hashed independently of the repo verifier: all match, none missing, no duplicate basenames. The 32 entries are 24 unique files.

### 2.5 What could not be verified

- That lock commits were *pushed* before execution (only local commit and filesystem times are available).
- That "zero real-data statistics" were computed before each pre-registration. The `P3-C` pre-registration itself records cohort counts and an attribution-rule change made after inspecting counts (flank-blind, disclosed).
- `hg19.fa.gz` and `hg38.fa.gz` are not hash-locked. Zero reference mismatches in every cohort mitigates this.

---

## 3. Holm recomputation and code integrity

### 3.1 Independent Holm-Bonferroni recomputation

An independent implementation (not `weft_repair.inference.holm_bonferroni`) was run on the raw p-values in the JSONs, with each directional or `K_inf ≥ 10` gate applied. Every stored Holm p and every stored decision matched.

| Family | Tests | PASS |
|---|---|---|
| `P3A-1` deCODE 2025 | H4a, H4b, H5a, H5b | 4/4 |
| `P3A-2` CEPH 2019 | H4a, H4b, H5a, H5b | 0/4 |
| `P3A-3` HGDP chr21 | H4a, H4b, H5a, H5b | 4/4 |
| `P3B-1` POG570 `v2_strandfix` | H1a, H1b, H2a, H2b, H3 | 5/5 |
| `P3C-1A` Wang 2023 | H1a, H1b, H2a, H2b | 3/4 (H1b fails) |
| `P3C-1B` Lawson 2020 | H1a, H1b, H2a, H2b | 3/4 (H1b fails) |
| `P3C-2A` Abascal 2021 | H4a, H4b, H5a, H5b | 0/4 |
| `P3C-2B` Moore 2021 | H4a, H4b, H5a, H5b | 3/4 (H4a fails) |
| `P3E-1` Puzon 2026 | E1a–E1e | 5/5 |
| `P3E-2` Taylor 2013 | E2a, E2b | 0/2 |
| `P3E-3` Machado 2022 | E3a, E3b, E3c | 0/3 |
| **Total** | **43** | **27** |

JSON p-values are stored at four significant figures; Holm values were computed from those.

### 3.2 `scripts/verify_phase3_parity.py`

Ran: 132/132 checks pass. Limitations noted: the input-hash section silently skips any file not present on disk and skips archived `v1`; the documentation section only checks that tokens appear somewhere in each file; mtime parity is not checked.

### 3.3 `src/weft_repair/inference.py`

- `holm_bonferroni`: correct step-down with monotone enforcement.
- `cr1_cluster_1df`: estimator, CR1 small-K correction, conservative SE and sign-flip p-values are correct as specified. Two properties to keep in view: the t reference uses `df = K_inf − 1`, which is anti-conservative when `K_eff ≪ K_inf`; and L55 `mask = h_arr > 0.0` admits numerical-dust clusters (disclosure 5).
- `tost_equivalence`, `block_sandwich_subspace_test`, `block_sandwich_conditional_z`: correct as specified and consistent with the `v03` conventions they cite.

### 3.4 Phase 3 scripts

- **`p3b` (v2):** the L627 fix is correct. `ric` means "the + strand reference base is the pyrimidine C". In `v1`, G-reference sites had `ric = True`, so their flank windows were not reverse-complemented and their RFD sign was not negated. `v2` orients them properly. The lagging-strand convention `rfd_lag = +RFD` when C is on the + strand is right. NNLS attribution uses only the 96-channel (−1, +1) context, so it cannot leak the tested (+2, +3) positions. One weakness: the new dry-run self-test recomputes the `ric` expression inline rather than reading the lookup table, so it cannot catch a regression at L627.
- **`p3a`:** `RAW_TO_PYR` orientation, CpG exclusion on both strands, proband min-distance filter, site deduplication, 2:1 matched controls and `(chrom, pos // 50 kb)` block keys are correct. The disclosed `p1_hat = 0` one-sided-stratum leak affects only the sandwich variance, not the point estimate. HGDP REF→ALT is not ancestral-polarised.
- **`p3c`:** parsers, WGS-only restriction, donor-level deduplication, strand orientation and the small-intestine exclusion are correct. `P3C-1A` primary uses author-labelled `APOBEC_positive` crypts with no signature attribution; `P3C-1B` uses Bio-NNLS `SBS2+SBS13 ≥ 50`.
- **`p3e`:** `extract_oriented_windows`, the within-cluster CR1 evaluator, the cross-arm and factorial jackknife evaluators and the block-sandwich evaluator are correct as specified.

No orientation, CpG, deduplication or stratification bug was found in `P3-A`, `P3-C` or `P3-E`. Coverage limits are declared in §7.

---

## 4. Steers

Steer IDs are local to this audit (`A4-S*`).

### Blocking

**`A4-S1` `[BLOCKING]` — The `P3-E` "specificity boundary" is not supported.**

The `E2`/`E3` nulls are uninformative, not evidence of absence.

| Test | γ̂ ± SE | 95% CI |
|---|---|---|
| `E2a` AID\*+A3G\* | −0.1395 ± 0.3650 | [−0.87, +0.59] |
| `E2b` AID\* | −0.1275 ± 0.5656 | [−1.27, +1.02] |
| `E3a` Memory B IG WRC | +0.4723 ± 2.2954 | [−5.43, +6.37] |
| `E3c` Memory B vs Non-AID dd | −0.1415 ± 0.1402 | [−0.48, +0.20] |

- The `E2` intervals contain the yeast A3 effect (`E1a` +0.25) and mostly the human one (+0.65). `E3a` is uninformative.
- The Taylor "positive control" fails on the primary metric: A3A+A3B gives γ̂ = +0.5544 ± 1.162, one-sided p = 0.318, CI [−1.80, +2.91]. Only the unclustered omnibus `T_cond(RC_odd|even) = 14.24` is significant, with 39 events in the smaller arm across 36 clones.
- The Machado control (`Non-AID VCN` on `b_odd`) tests a different hypothesis. It shows the cohort carries the endogenous signal; it says nothing about power to detect an AID effect on `b_23`. Genome-wide Memory B WRC mutations (`E3b`, `E3c`) are also mostly not AID-induced.

Required: remove "sharp specificity boundary", "sharp deaminase/pathway specificity boundary", "genuine biological boundaries", "do not share the `b_23` switch" and "null despite built-in positive controls" from `STATUS.md`, `LAB_NOTEBOOK.md` Entry 012 and handoff §6. Allowed wording: "not detected; inconclusive at this N".

Also change "proving `(+2,+3)` acts downstream of uracil excision (`E1b`)" to "consistent with". `E1b` is the weakest pass in its family: 604 C>A, 17/29 clones positive, `se_cr1` 0.337 against `se_model` 0.212, Holm p = 0.0116, sign-flip p = 0.0175.

**`A4-S2` `[BLOCKING]` — `P3C-2B` is effectively three donors.**

Raw call counts in `somamutdb_hg19_35.tar.gz` (WGS, small intestine excluded; 394,843 rows, 14 donors):

| Donor | Samples | Share of calls |
|---|---|---|
| `PD28690` | 206 | 54.4% |
| `PD42565/PD43851` | 84 | 20.3% |
| `PD43850` | 46 | 14.8% |
| remaining 11 donors | 172 | 10.5% |

- Three donors supply 89.5% of calls; the inverse-Herfindahl effective donor count is 2.77.
- These are the same three donors disclosure 8 lists as shared with Wang 2023 (`P3C-1A`).
- The 50-kb block sandwich does not account for donor clustering, and no donor-level check was pre-registered or run for `2B`.
- For comparison, Abascal NanoSeq (`2A`) is well spread: 37 donors, effective 17.2.

Required: wherever "14 donors / 16 organs" appears (`STATUS.md`, `LAB_NOTEBOOK.md` Entry 011, handoff §4.3 and §6), state the concentration, and do not present `2B` as donor-independent of `1A`. Note also that residual germline leakage in a three-donor somatic call set cannot be excluded as a contributor to `H5a`/`H5b`, since that signal is established in germline data.

**`A4-S3` `[BLOCKING]` — Post-hoc numbers have no committed source.**

No script or artifact in the repo produces:

- true `YTCA` vs `RTCA` (`+1.0481 ± 0.1769` vs `+0.5529 ± 0.2688`, `dd Z = +1.60, p = 0.1097`; `P3C-1A` `dd Z = +0.93, p = 0.3549`);
- conditional Non-AID `Z = +2.785 / +7.927`;
- the `E3b` one-sided-stratum fix (`−0.9816 → −0.9895`);
- `min h_k ≥ 8.42e-5` / `0.163` / `0.0283` on primary clusters;
- the separate two-sample `E1e` jackknife (`6.112e-3`);
- the internal audit `20f12dae...`, which has no referent in the repo.

Required before `M1`: commit one clearly labelled post-hoc, non-confirmatory script plus its output JSON that reproduces these, or strike the numbers from `STATUS.md`, `LAB_NOTEBOOK.md` and the handoff. No number without a committed source may enter the manuscript.

### Wording

**`A4-S4` `[WORDING]` — `P3-B v2` is a post-unblinding corrected rerun.** The fix is right and `v2` is the valid analysis, but the bug was diagnosed from the failed `v1` `H3` (results at 16:17:38, fix committed 16:20:44). Methods must say so, and should give the as-first-executed count (`v1` 4/5, so 26/43) next to 27/43. Do not describe `v2` as a one-shot pre-registered run.

**`A4-S5` `[WORDING]` — `P3C-1A H1a` is not a same-lesion causal triangle.** C>G:C>A is 3,222:2,411 (1.3:1), against 3,803:620 (6.1:1) in Lawson and 126,593:17,206 (7.4:1) in POG570, so most of the C>A arm is non-APOBEC (the pre-registration attributes it to `SBS18`). Report the pre-registered PASS, but rest the interpretation on the Bio-NNLS and direct C>G vs C>T secondaries. The same caution applies in weaker form to any unattributed `TCW`/`TCN` contrast where a non-APOBEC background is present.

**`A4-S6` `[WORDING]` — `P3C-1B H1a` is fragile.**

- `K_inf = 10` sits exactly on the `≥ 10` gate; `K_eff = 4.37`; 6/10 donors positive.
- Exact 2^10 sign-flip p = 0.064 (close to that test's resolution floor at this `K_eff`).
- With `df = K_eff − 1` in place of 9, the one-sided p is 0.0233 and the Holm p about 0.047.
- The `SBS2+SBS13 ≥ 50` threshold was fixed after cohort counts were seen.

Always cite this result together with the sign-flip p. For reference, the same `df = K_eff − 1` sensitivity leaves the other CR1 passes comfortable: `P3B H1a` 1.5e-11, `P3C-1A H1a` 0.0094, `E1a` 0.0013, `E1b` 0.0124.

**`A4-S7` `[WORDING]` — Label unclustered tests as unclustered.** `H2a`/`H2b` and `E1c`/`E1d` are model χ² tests without cluster correction, as pre-registered. Their p-values are not donor-level evidence, least of all in `1A` (`K_eff ≈ 7`) and `1B` (`K_eff ≈ 4`).

**`A4-S8` `[WORDING]` — Disclosure 5 is incomplete.** These fields are also dust-corrupted or near-degenerate:

- `P3-A` `family_p3a_1_decode_2025.proband_cluster_cr1.h5a` (`K_eff = 2.87e-14`);
- `P3-C` `P3C-2A donor_cluster_cr1.h5b` (`K_eff = 1.000000000003`) and `.tv_vs_ct` (`K_eff = 1.05`, γ̂ = 19.1);
- `P3-E` `secondary.mph1_VCN_CG_vs_CT` (`K_inf = 22`, `K_eff = 1.52`, γ̂ = −4.82);
- `P3-C` `P3C-1A secondary_bio_nnls_p070.ytca_vs_rtca` (`K_eff` 1.0–1.27) and the NanoSeq `exploratory_tcw_apobec.ytca_vs_rtca` fields (`K_eff` 1.0–1.1);
- `P3-B` dust donor `37862` appears under both `YTCA_H1a` and `RTCA_H1a`.

The pre-registered cluster-robust secondaries for deCODE (`proband_cluster_cr1`) and NanoSeq (`donor_cluster_cr1`) are therefore "not evaluable", and the docs should say so rather than only excluding them.

**`A4-S9` `[WORDING]` — NanoSeq.** Lead with 0/4. The quoted `p = 0.0239` is the `T9` statistic, not the pre-registered one (`T_3`, p = 0.0326, Holm 0.130), and it is one unadjusted result of four. Drop "replicates … even at <5e-9 error rates".

**`A4-S10` `[WORDING]` — Yeast transfer magnitude.** `E1a` is +0.245 against +0.65 to +0.93 in human cohorts. WT alone is not significant (+0.349 ± 0.297, p = 0.123, 439 C>G), and neither are the `mph1Δ` `YTCA` (+0.146, p = 0.106) or `RTCA` (+0.022, p = 0.453) subsets. Say "directional transfer at reduced magnitude".

**`A4-S11` `[WORDING]` — Smaller provenance notes.**

- Say "24 unique locked input files (32 per-track entries)".
- Reference FASTAs are not hash-locked (§2.5).
- `verify_phase3_parity.py` should print hashed versus skipped input counts.
- `results/p3a_germline_dnm_hgdp_confirmatory.json` contains 9 bare `Infinity` tokens (confirmed), so it is not strict JSON.
- HGDP REF→ALT is not ancestral-polarised; lean on the `AC == 1` result, and describe HGDP as independent individuals on an unused chromosome, not as independent variation.
- The handoff's "0.000s mtime parity" can be restated as "ctime = mtime on all result files" (§2.3).

---

## 5. Review of the ten forensic disclosures

| # | Disclosure | Finding |
|---|---|---|
| 1 | `P3-B` streaming refactor and `v1` strand bug | Accepted. Diff and fix verified; see `A4-S4` for labelling. |
| 2 | `P3-C` pre-execution QC protocol change | Accepted as disclosed. Flank-blindness is not verifiable; see `A4-S5`, `A4-S6`. |
| 3 | `P3-E` parser crash patch | Accepted. Diff is confined to Taylor header parsing; log birth time corroborates the crashed first run. `P3E-1` pass/fail was visible before the amendment, but no `P3E-1` code changed. |
| 4 | Log tracking via `git add -f` | Accepted. ctime = mtime shows the logs are unmodified since their runs. |
| 5 | `cr1_cluster_1df` dust admission | Accepted that no primary test is affected by visible dust (primary per-donor γ ranges are finite; the `min h_k` figures themselves fall under `A4-S3`). Enumeration incomplete: `A4-S8`. |
| 6 | Per-chromosome CR1 split, `p1_hat` leak, bare `Infinity` | Accepted. Code paths confirmed; 9 `Infinity` tokens confirmed; the leak affects variance only. The `−0.9895` figure falls under `A4-S3`. |
| 7 | `YTCA`/`RTCA` missing `+1 == A` filter | Relabelling accepted; omission confirmed at `p3b` L955–957. JSON keys remain mislabelled by design. "True YTCA" numbers fall under `A4-S3`. |
| 8 | `P3-C` donor overlap | Understated: `A4-S2`. |
| 9 | `P3E-1` Stage-2 `UNG1` nuance, `E1e` jackknife, duplicate key | Accepted. JSON confirms `p_2s = 0.134` / `0.600` and both `CA_vs_CT` keys. See `A4-S1` on "proving". |
| 10 | Machado Non-AID marginal vs conditional `b_odd` | Accepted as a labelling correction; conditional values fall under `A4-S3`; interpretive weight limited by `A4-S1`. |

### Dust-floor permission

**Granted, with conditions.**

1. Use a relative floor (for example `h_k > 1e-12 · max(h)`), not an absolute `1e-12`; the Fisher-information scale varies by cohort.
2. Add a unit test covering a dust cluster.
3. Do not regenerate any committed `results/p3*.json`.
4. Write any re-evaluated secondary to a new, post-hoc-labelled file.
5. The per-chromosome CR1 split lives in the locked `p3a`/`p3c` scripts; fix it in the `A4-S3` post-hoc script, not in them.

---

## 6. Claim-discipline table (handoff §6)

| Track | Ruling |
|---|---|
| `P3-A` | Approved, with the HGDP polarisation note (`A4-S11`) and "not evaluable" for `proband_cluster_cr1` (`A4-S8`). CEPH treatment as proposed is correct. |
| `P3-B v2` | Approved, with `A4-S4`. |
| `P3-C` | Approved after `A4-S2`, `A4-S5`, `A4-S6`, `A4-S7`, `A4-S9`. |
| `P3-E` | **Not approved** until `A4-S1` is applied. `P3E-1` 5/5 may be claimed as directional cross-kingdom transfer at reduced magnitude (`A4-S10`). |

---

## 7. Declarations

**Read in full:** `HANDOFF_03_WEFT_REPAIR_AUDIT_4_PHASE3.md`; `STATUS.md`; `LAB_NOTEBOOK.md` Entries 009–012; `splits/P3A_GERMLINE_PREREG.md`, `P3B_POG570_PREREG.md`, `P3C_NORMAL_TISSUE_PREREG.md`, `P3E_CAUSAL_YEAST_AID_PREREG.md`; `scripts/verify_phase3_parity.py`; `src/weft_repair/inference.py`; all five `results/p3*.json` (programmatically) and all five logs; the amendment diffs and the Phase 1 legacy-script diffs.

**Read in part:**

- `scripts/p3a_germline_dnm_hgdp_confirmatory.py`: L80–96, L160–690, L782–1099.
- `scripts/p3b_pog570_somatic_confirmatory.py`: L116–1027.
- `scripts/p3c_normal_tissue_confirmatory.py`: L964–1586.
- `scripts/p3e_causal_yeast_aid_confirmatory.py`: L227–670.

**Not read:** `src/weft_repair/phys.py` internals (byte-identical to the frozen engine cleared in `AUDIT 1–3`); `p3c` L128–963 (including `_summarize_family1_block` and `EndogenousFamilyAccumulator`); `p3e` L676–1350 (`run_p3e_1/2/3` orchestration); `tests/` sources; `paths.py`; `cli.py`; `LAB_NOTEBOOK.md` Entries 000–008; earlier handoffs; `AUDIT_LOG_TRACK03_ARCHIVE.md`; `docs/PHASE3_DATA_HUNT_AND_TRIAGE.md`; `docs/MANUSCRIPT_PROTOCOL.md`. The `9de1751 → 2f88b66` diff was not read line by line.

**Auditor computations (read-only, not committed):** independent input hashing; independent Holm recomputation; JSON scan for non-finite values and degenerate `K_eff`; `df = K_eff − 1` sensitivity on CR1 tests; raw-call counts per donor in the Moore and Abascal tarballs. These were ad-hoc checks run from a scratch directory and are themselves not reproducible from the repo; the donor-concentration figures in `A4-S2` should be regenerated by the `A4-S3` post-hoc script.

**Inference from recall, not checked against sources:** the OK-Seq RFD sign convention for the lagging-strand template; the biological reading of C>G versus C>A as alternative bypass outcomes at an abasic site. No prior steer tagged `[WAIVED — O.J.R.]` was re-litigated.
