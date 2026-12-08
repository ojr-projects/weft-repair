# Stage M5 Independent Governance, Style & Parity Audit (`manuscript/draft.md`)

**Overall Verdict:** `PASS WITH MINOR FIXES`

`manuscript/draft.md` is structurally sound, numerically faithful to the committed JSON artifacts and `FIGURE_SPEC.md` Section 2, and already obeys the strictest formatting gates (zero stray backticks, zero bold-for-emphasis in body prose, and a tight 418-word §4.1 lead-in). A small set of **7 must-fix items** remains: one statistical mislabeling of 9-df $T_9$ as `RC-even` in Table 2 and Supplementary Table S4, one audit-gate count conflation in §4.1 (`three sequential read-only audit gates` vs `75` directives across four gates), Rule 4 split-tag leaks (`dev`/`val`/`final`) in Supplementary Table S3, several unglossed internal/abbreviated tokens (`dd`, `AC1`, `donor CR1`, `MemB`, `$T_3$`/`$T_9$`, `Stage 0`), and a few Rule 1 dense number-dump sentences in Results whose figures already sit in Supplementary Tables S1–S4 (plus conditional RC-even vs RC-odd scores missing from S3).

---

## Automated Hygiene Checks

- **Methods §4.1 length (lines 109–119):** **418 words** (target ~300–500 words). Clearly bounded to §4.1 with a clean handoff sentence on line 118 (`"Having bounded discovery provenance above, Sections 4.2–4.7 present the mathematical, statistical, and empirical specifications in standard standalone form."`); §§4.2–4.7 contain zero AI-workflow narration. **PASS.**
- **Rule 2 — Single body typeface / backticks outside §4.7 and Table S5:** **0 occurrences** across lines 1–157 and 162–271. **PASS.**
- **Rule 3 — Bold-for-emphasis (`**...**`) inside body paragraphs:** **0 occurrences** in any body paragraph across the entire file (present only in headings, table headers, and reference journal volume numbers in §5). **PASS.**
- **Rule 4 — Forbidden dev/split/ticket leaks (`DEV`, `VAL_DEV`, `VAULT_FINAL`, `AUDIT`, `T03-S*`, `T11-S*`, `A4-S*`, `P3-*`, `H1a`–`H5b`, `E1a`–`E29`, `v0*`, `.py`/`.json`/`.tsv`) outside §4.7 and Table S5:** **0 occurrences** of uppercase vault/ticket/hypothesis tags or filenames; **6 occurrences** of lowercase split abbreviations `(dev)`/`(val)`/`(final)` in Supplementary Table S3 and several unglossed shorthand tokens listed below. **MINOR FIXES REQUIRED.**

---

## Must-Fix Findings (with exact line numbers and quoted text)

### 1. Statistical mislabeling of 9-df $T_9$ as `RC-even` in Main Table 2 and Supplementary Table S4
- **Line 78 (Table 2):**
  `"| Germline 1000G chr20 | (−5,−4) B-DNA 3-df & (−5,−3) RC-even | 785,829 SNVs (1,225 blocks) | T = 22.66 / 105.98 | 4.765e-5 / 3.857e-18 (Pass) |"`
  In `results/v04_vault_final_confirmatory.json`, `105.98` is `H4b_m5m3_palindromic["T9_sand"]` (the full **9-df** pairwise test, Holm $p = 3.857 \times 10^{-18}$), whereas the conditional **6-df** `RC-even` statistic is `T_cond_RC_even_given_odd = 89.67` (vs `RC-odd = 26.55`). Label `105.98` as `(−5,−3) 9-df` (matching Supplementary Table S3 line 249 `$T_9$ = 105.98`), or quote `89.67 > 26.55` if specifically labeling `RC-even`.
- **Line 266 (Supplementary Table S4, Moore 2021 Pan-Body):**
  `"3-df RC-even 6.05 (fail); 9-df RC-even 33.23; RC-odd C>G +3.10; C>A +3.02"`
  `"9-df RC-even"` is algebraically contradictory (`RC-even` is **6-df**; `33.23` in `results/p3c_normal_tissue_confirmatory.json` is `H4b_m5m3_palindromic["T9_sand"]`, the full **9-df** score, while `T_cond_RC_even_given_odd = 27.64`). Similarly `6.05` is the 3-df B-DNA energetics test (`T_dG_Roll_Twist_3df_sand`). Fix to `"3-df B-DNA 6.05 (fail); 9-df (−5,−3) 33.23 (RC-even 27.64 > RC-odd 9.72); RC-odd C>G +3.10; C>A +3.02"`.

### 2. Audit-gate count conflation in Methods §4.1 vs `Extended Data Fig. 1`
- **Line 113 (§4.1):**
  `"Across three sequential read-only audit gates prior to vault unsealing, an independent auditor model family inspected frozen archives without edit permissions, halting progression until 75 audit directives (24 blocking fixes, four investigator-authorized scope waivers) passed bit-for-bit clean-tree SHA256 reproduction (Extended Data Fig. 1)."`
  Per `scripts/plot_edfig1_governance.py` and `docs/audit/AUDIT_LOG_*.md`, the **75** tagged directives (**24** blocking fixes, **4** O.J.R. partial waivers) are the cumulative total across **four** read-only audit gates: Track 03 Audits 1–3 (`32` steers, `13` blocking), Track 11 Audits 1–3 (`32` steers, `8` blocking), and the post-promotion Phase-3 Audit 4 (`11` steers, `3` blocking), alongside `19` untagged exploratory-phase directives (`WEFT v1` Passes 1–7). Update `"three sequential read-only audit gates prior to vault unsealing"` to accurately distinguish the three pre-unseal gates (`64` directives, `21` blocking) plus the Phase-3 audit (`11` directives, `3` blocking) totaling `75` tagged directives (`24` blocking) across four read-only audit gates.

### 3. Rule 4 split-tag leaks in Supplementary Table S3
- **Lines 247–249 (Supplementary Table S3):**
  `"| 1000G chr22 (dev) |"`, `"| 1000G chr18 (val) |"`, `"| 1000G chr20 (final) |"`
- **Lines 253–255 (Supplementary Table S3):**
  `"| PCAWG dev (91 donors) |"`, `"| PCAWG val (81 donors) |"`, `"| nonPCAWG final (307) |"`
  Replace `(dev)`, `(val)`, `(final)` with plain English (`development set`, `validation holdout`, `locked test set`, matching Supplementary Table S2), and harmonize `nonPCAWG` (lines 82, 255) with `non-PCAWG` used in prose (or gloss once in §2.1).

### 4. Unglossed internal shorthand and undefined statistical symbols before S5
- **`dd` / `$G^2_{\mathrm{dd}}$` (lines 27, 213, 220–222, 250):** Line 27 uses `$G^2_{\mathrm{dd}} = 1010.0$` / `458.6` / `161.9` and Table S3 line 250 uses `"parental dd p ≥ 0.83"` without ever defining `dd` (2×2 differential / difference-in-differences contrast; cf. Fig. 3e legend `"2×2 test"`). Define on first use in §2.1/§4.2 and replace `"parental dd"` in S3 with `"parental 2×2 contrast"`.
- **`AC1` (line 252, Table S3):** `"T_3 = 27.07 (AC1 15.1)"` and `"Z = +4.34 / +4.75 (AC1 +2.84 / +2.26)"`. Line 62 says `"singletons"` without introducing `AC1`. Replace `AC1` in S3 with `"singletons"`.
- **`donor CR1 non-evaluable` (line 267, Table S4):** Reads like a donor identifier rather than `"donor-clustered variance non-evaluable (effective clusters ≈ 1)"` (cf. `FIGURE_SPEC.md` §2 Fig. 5d legend).
- **`MemB` (line 269, Table S4):** `"8,771 MemB WRC SNVs"` leaks an internal JSON token (`E3a_MemB_IG_WRC`). Replace with `"memory B-cell"` (matching Table 2 line 87 `"Memory B"`).
- **`$T_3$` and `$T_9$` (line 63 & Table S3 lines 247–252):** `$T_3 = 22.66$` appears in §2.3 line 63 without defining `$T_3$` (3-df B-DNA energetics score statistic) or `$T_9$` (9-df omnibus pairwise score statistic) in prose or §4.3.
- **`Stage 0` / `Stage-0` (lines 27, 211):** Line 15 calls it `"an exploratory and external-replication discovery prologue"` without naming it `"Stage 0"`, then line 27 opens `"Stage 0 therefore establishes..."`. Either define `(Stage 0)` at line 15 or use `"the discovery prologue"` at lines 27 and 211.

### 5. Rule 1 linear prose stalls & missing conditional scores in Supplementary Table S3
- **Line 63 (§2.3) + missing Table S3 values:** Line 63 packs 11 numbers and 5 parentheticals into one sentence (`"(SantaLucia ... [8, 9]) on 1000 Genomes chromosome 20 ($T_3 = 22.66$, Holm $p = 4.765 \times 10^{-5}$, RC-even 42.18 > RC-odd 7.51), deCODE DNMs ($T_3 = 34.64$, 52.02 > 13.00), and HGDP chromosome 21 ($T_3 = 27.07$, 31.62 > 3.26)"`), **and** the conditional `RC-even > RC-odd` scores (`42.18 > 7.51`, `89.67 > 26.55`, `52.02 > 13.00`, `42.82 > 3.53`, `31.62 > 3.26`, `42.48 > 18.31`) are missing from Supplementary Table S3! Move those conditional `RC-even > RC-odd` pairs into Table S3 so §2.3 prose can carry only the headline contrast.
- **Line 27 (§2.1):** Sentences 3 and 4 pack 8 numbers (`0.98–1.00×`, `4.23×`, `4.04×`, `4.13×`, `3.57×`, `1.17×`) and 6 numbers (`1010.0`, `458.6`, `161.9`, `1.4e-10`, `0.83`) with 3–4 parentheticals per sentence, duplicating Supplementary Table S1. Trim inline numbers in prose and defer rung-by-rung values to `(Fig. 1d–e; Supplementary Table S1)`.
- **Line 64 (§2.3):** Packs 8 numbers and 5 parentheticals into one sentence; offload `deCODE`/`HGDP` numeric pairs cleanly to `(Table 2; Supplementary Table S3)` or split into two crisp sentences.
- **Line 74 (§2.4):** First sentence packs 10 numbers and 6 parentheticals; **Line 89 (§2.4):** Second sentence packs 9 numbers and 3 parentheticals. Split each into two crisp Minimap2-style sentences referencing Table 2 and Supplementary Table S4.
- **Line 154 (§4.6):** One 170-word semicolon-chained sentence; split into 3–4 short cohort sentences.

---

## Optional Polish Suggestions

1. **Table 2, line 85 (`Normal Moore / NanoSeq`):** Clarify `T = 33.23` (`T_9`) vs `T = 8.76` (`T_3`) so two different degrees of freedom are not conflated under one `T =` label.
2. **Table 1, lines 41–44:** Harmonize sample-count reporting across `H1a` rows (e.g., `N = 4.75M` vs `160,045` vs omitted `N` in line 43).
3. **Methods §4.4 (line 140):** Add a one-sentence intuitive gloss (*"Intuitively, ..."*) explaining why purity retention $R_{\mathrm{proj}} = \alpha_{95}/\alpha_{70}$ remains near 1 for true epistasis but drops below 1 when spurious correlations arise from mixing.
4. **IUPAC motif expansion on first use:** `VCN` is expanded in line 64 (`V = A, C, or G`); briefly gloss `YTCN`/`RTCN` (line 68: `Y = C/T, R = A/G`) and `WRC` (line 87: `W = A/T, R = A/G`).
5. **Provenance note on `r = 0.83` (line 27, line 222):** Note for completeness that `1010.0`, `458.6`, `161.9`, and `1.406e-10` reside directly in `weft_v1_discovery/results/second_pass_closure/second_pass_closure.json`, whereas `r = 0.83` originates from `docs/provenance/WEFT_v1_interim_audit.md` (Pass 6 audit check) and `audit_followups_summary.json`.

---

## Verified Numeric & Guardrail Spot-Checks

All headline statistics, CIs, p-values, sample counts, negative results, and scope guardrails in `draft.md` were cross-checked against `FIGURE_SPEC.md` Section 2 and directly verified against the committed JSONs:
- **Stage 0 (`weft_v1_discovery/results/` & `second_pass_closure.json`):** `244/275` (`88.7%`) PCAWG order-2 pairs, `12/12` triples (`p5_pcawg_summary.json`); `237/244` (`97.1%`) `> ±2 bp`, `159/244` (`65.2%`) `> ±4 bp`, `141` non-adjacent; `1,529` external tumors across `29` studies (`A1_NONPCAWG_RESULTS.md`), `252/275` (`91.6%`) replication; `mean lambda_2 = 0.9931`; closing-pair `(-3,+1)` stem titration (`0.98–1.00×` at `L=1` to `4.23×/4.04×` PCAWG, `4.13×/3.57×` external, `1.17×` SBS5 control) and `P >= 0.95` ladder (`1010.0 -> 458.6 -> 161.9`, `p = 1.406e-10`) all match `second_pass_closure.json`. Clock-like `(+2,+3)` (`SBS1 98`, `SBS5 53`, `SBS40 280`) properly disclosed.
- **Pan-Signature (`polbar/results/vault_final_audit3_results.json` & `val_dev_audit2_results.json`):** `0/90` nestedness failures; `1,589` clean external samples; `H1a 6/7` arms (`5/6` signatures), `SBS40 C>A` non-replication (`+8.20` nats, `3/5` folds, `N = 45,222`, `203` samples); `H1c 5/5` arms across `3` contexts; `H2` AUCs `0.8275–0.9593` vs `0.4938–0.5256` M2-zero-odd controls; `H1b` pre-unseal tightening (`4 -> 3` arms, `M >= 7, K_eff >= 3.0`, CI lower bound `> max_expected_R_proj`), `2/3` (`DEV`) / `1/3` (`VAL_DEV`) / `3/3` (`VAULT_FINAL`), `SBS17b` (`1.0473 [1.0205, 1.0767]` vs `0.6825` / max `0.7714`), coupled breast `SBS13`/`SBS2` (`1.0399` vs `0.7300` / max `0.8636`; `0.9577`, CI lo `0.8339` vs `0.6514` / max `0.8430`), `SBS7a` demotion (`0.709` in `VAL_DEV`), withdrawn `H3` (`0.6214 -> 0.3250, p = 0.1134`), `1000G chr20` `SBS5` (`+13.57` to `+86.99`, `T>G` vs mixture null `-10.81`) all match verbatim.
- **Germline & Trio DNMs (`v03_*.json`, `v04_vault_final_confirmatory.json`, `p3a_germline_dnm_hgdp_confirmatory.json`):** `1000G` three disjoint chromosomes (`chr22`, `chr18`, `chr20` from same individuals; `chr20` `H4a T_3 = 22.66`, `H4b T_9 = 105.98`, `H5a +7.05`, `H5b +6.95`, `C>G vs C>A +0.27`, `p = 0.7886`), `deCODE 2025` (`206,639` SNVs, `4/4` PASS, maternal-vs-paternal `p >= 0.83`), `CEPH 2019` (`9,372` SNVs, `0/4` primary, pooled TV `Z = +2.88`), `HGDP chr21` (`310,079` unpolarized SNVs incl. `137,694` singletons, `4/4` PASS) all match verbatim.
- **Somatic APOBEC & RFD (`v03_*.json`, `v04_*.json`, `p3b_*_v2_strandfix.json`, `p3b_*.json`):** `H1a` (`+0.9259 -> +0.8242 -> +0.6375` non-PCAWG, `+0.6529` POG570), `H1b` (`+0.1052` non-PCAWG, `+0.0630` POG570), `H3` (`PCAWG VAL_DEV` CI `−0.2808 to −0.0006` explicitly bounded rather than zero; `non-PCAWG −0.0356 ± 0.0366`, `Holm p = 5.046e-13`; `POG570` initial `v1` `4/5` fail at `0.992×`, `+0.2093 ± 0.0787`, `p_TOST = 0.1245` vs post-unblinding `v2_strandfix` `5/5` PASS at `1.952×` constitutive, `1.55–1.62×` per OK-Seq lineage, `−0.0496 ± 0.0567`, `Holm p = 9.008e-6`), and shared-cohort disclosures (`PCAWG`/`non-PCAWG`/`1000G` overlap with `PolBar`) all match verbatim.
- **Normal Tissue, Yeast & Power Boundaries (`p3c_*.json`, `p3e_*.json`, `p3_posthoc_audit4_repro.json`):** `Wang 2023` (`21` donors, `H1a +0.4152`, `H1b +0.3895` fail, `C>G:C>A = 1.34:1`, `direct +0.8593`), `Lawson 2020` (`17` WGS / `10` donors, `H1a +0.5334`, `t_9 p = 0.013`, exact sign-flip `p = 0.06445`, `direct +0.7446`, `6.1:1`), `Moore 2021` (`111,683` SNVs, `3/4` PASS, `89.49%` top-3 donor share, `K_eff = 2.77`, shared donors with Wang, germline leakage caveat), `Abascal 2021 NanoSeq` (`67` samples / `37` donors, `10,597` SNVs, `0/4` PASS, `H4a T_3 = 8.76, Holm p = 0.1304`), `Puzon 2026` (`29 mph1Δ` / `52` WT / `17 ung1Δ`, `100,055` SNVs, `52,847 ung1Δ TCN C>T`, `5/5` PASS: `+0.2452 ± 0.0646`, `+0.8099 ± 0.3370`, `28.58`/`30.33`, `+0.1577 ± 0.0598`, framed strictly as *consistent with* post-Ung1 bypass), and `Taylor 2013`/`Machado 2022` (`0/2` and `0/3`, wide CIs above `γ ≈ 0.25` detection boundary) all match verbatim.
- **Code & parity (`§4.7`):** `426` parity checks (`57 + 105 + 179 + 85`) and `32` tests (`13` Rust + `19` Python in `tests/`) confirmed.
