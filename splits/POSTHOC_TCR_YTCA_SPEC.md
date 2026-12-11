# Pre-Run Protocol for Post-Hoc `POG570` `YTCA`/`RTCA` Repair & Transcription-Strand Control (`POSTHOC_TCR_YTCA_SPEC.md`)

> **Strict Anti-Peeking & Epistemic Classification Notice:**  
> All cohorts analyzed below (`POG570` metastatic WGS, external `non-PCAWG` WGS, and `1000 Genomes` chromosome 20) have already been evaluated in primary confirmatory runs. Therefore, every test specified here is explicitly classified as a **post-hoc sensitivity analysis** (never promoted into primary confirmatory pass tallies), with the exact estimands, exclusion rules, equivalence bounds, and ambiguous-outcome reporting rules locked below **prior to running** any transcription-strand computation.

---

## Analysis A — `POG570` True `YTCA` vs `RTCA` (`+1 == A` Enforced) Motif Repair Check

1. **Purpose:** Repair the prior secondary `POG570` `YTCN`/`RTCN` check (`p3b_pog570_somatic_confirmatory_v2_strandfix.json`, where position `+1 == A` was not enforced) by enforcing `+1 == A` cleanly to test whether downstream `(+2,+3)` `SBS13 C>G vs C>A` asymmetry holds in both **`YTCA`** (`-2 ∈ {C, T}`) and **`RTCA`** (`-2 ∈ {A, G}`) pentanucleotide motifs, as well as direct `C>G vs C>T`.
2. **Estimator & Floors:** Identical donor-stratified (`donor × tri`) projection onto the frozen development-set `(+2,+3)` `RC-odd` template using `weft_repair.inference.cr1_cluster_1df` (`rel_h_floor = 1e-12`, `abs_h_floor = 1e-14`), one-sided positive Student `t_{K_inf - 1}` test, exact/MC donor sign-flip *p*-value, plus delete-1 donor jackknife factorial `YTCA − RTCA` difference.
3. **Power & Enzyme Attribution Guardrails (Locked Before Run):**
   - Report `n_informative_CG`, `n_informative_CA`, `K_inf_donors`, and `K_eff_donors` verbatim alongside `gamma_hat`, `SE_conservative`, and 95% CI.
   - If `K_inf < 10` or `K_eff < 3.0`, flag explicitly as low donor power.
   - Report strictly as **`YTCA` and `RTCA` motifs** — **never** over-claim clean binary `APOBEC3A vs APOBEC3B` enzyme assignment from this motif split alone (consistent with Petljak *et al.* 2022).

---

## Analysis B — Transcription-Strand Control (`TS` vs `NTS` Conditional $\Delta\gamma$ TOST at `±0.30`)

1. **Why Conditional $\Delta\gamma$ Rather Than Raw Rate Difference:**  
   APOBEC deamination and other lesions can exhibit transcriptional strand bias in raw mutation abundance. The informative mechanistic test is therefore **conditional $\Delta\gamma = \hat\gamma_{\mathrm{TS}} - \hat\gamma_{\mathrm{NTS}}$** (difference in conditional `(+2,+3)` `RC-odd` outcome asymmetry between transcribed/template strand mutations and non-transcribed/coding strand mutations) evaluated for **equivalence within `±0.30`** via Schuirmann's TOST—matching the replication-strand arm cleanly.
2. **Build-Matched Gene Annotations & Unambiguous Strand Definition:**
   - **Human genome build 37 (`hg19` / `GRCh37`) for `non-PCAWG` WGS and `POG570`:** GENCODE v19 basic/comprehensive `gene` intervals (`gencode.v19.annotation.gtf.gz`, downloaded into untracked `scratch/gencode/`).
   - **Human genome build 38 (`GRCh38`) for `1000 Genomes` chromosome 20:** `/home/oliver/code/WEFT/data/gencode/gencode.v46.basic.annotation.gtf.gz` (`gene` intervals).
   - **Ambiguous Dual-Strand Overlap Exclusion:** Any genomic coordinate covered simultaneously by at least one `+`-strand gene body and at least one `-`-strand gene body is flagged `ambiguous_dual_strand` and excluded from both `TS` and `NTS` (and excluded from `intergenic`). Remaining autosomal positions outside all `gene` bodies form `intergenic`.
   - **Strand Assignment Convention (Pyrimidine Reference Representation):**  
     - If reference base at the mutated site is `C` or `T` (`is_rc = False`), the mutated pyrimidine resides on the `+` genomic strand: inside a `+`-strand gene it is on the **non-transcribed / coding strand (`NTS`)**; inside a `-`-strand gene it is on the **transcribed / template strand (`TS`)**.
     - If reference base at the mutated site is `G` or `A` (`is_rc = True`), the mutated pyrimidine resides on the `-` genomic strand: inside a `+`-strand gene it is on the **transcribed / template strand (`TS`)**; inside a `-`-strand gene it is on the **non-transcribed / coding strand (`NTS`)**.
   - **Mandatory Strand Polarity Sanity Check Before Inference:** Verify known transcriptional strand excess in genic coordinates on an empirical positive control (`SBS7a` UV `C>T` enrichment on `TS` due to TCR in `non-PCAWG`, and/or `SBS4` `C>A` enrichment corresponding to guanine adducts on `TS`, expected `NTS > TS` for `C>A` / `TS > NTS` for UV `C>T`) before interpreting conditional $\Delta\gamma$.
3. **Locked Estimands, Equivalence Bound & Inference Rules:**
   - **Primary Somatic Cohorts (`non-PCAWG` WGS and `POG570` WGS):**
     - Focal contrast: `SBS13 C>G vs SBS13 C>A` (plus secondary check on direct `SBS13 C>G vs SBS2 C>T` matching the replication-strand TOST estimand so sample counts stay directly comparable).
     - Donor/sample unit: identical cluster units (`sample` in `non-PCAWG`, `donor` in `POG570`), delete-1 cluster jackknife `SE` on $\Delta\gamma_{\mathrm{TS - NTS}}$ and **Schuirmann's TOST at fixed symmetric bound `±0.30`** (`p_TOST = max(p_lower, p_upper)` with `Normal` reference matching `v04`/`p3b` `H3`, plus Holm `2`-cohort check as sensitivity alongside `t_{K-1}` sensitivity).
     - Secondary genic-vs-intergenic check: $\Delta\gamma_{\mathrm{genic - intergenic}}$ TOST at `±0.30`.
   - **Secondary Germline Cohort (`1000 Genomes` chromosome 20 `VCN`):**
     - Expected lower power in genic subsets relative to whole-chromosome `chr20`.
     - Report 50-kb block-sandwich conditional `Z_odd | RC-even6` and `alpha_odd | RC-even6` (± sandwich SE) separately inside `TS`, `NTS`, `genic (unambiguous)`, and `intergenic` for `VCN C>G vs C>T` and `C>A vs C>T`, plus paired `TS − NTS` 50-kb block-sandwich `Δα` ± SE and `Z_diff`.
4. **Locked Ambiguous-Outcome Reporting Rule (Decided Pre-Run):**
   Regardless of outcome, all point estimates, `SE`s, 95% CIs, and TOST `p`-values are reported verbatim under these fixed rules:
   - **Clear equivalence (`p_TOST < 0.05` and 95% CI strictly inside `[-0.30, +0.30]`):** Report as *"bounded within ±0.30 (independent of transcriptional strand within equivalence bounds)"* — never *"absent"* or *"zero"*.
   - **Wide / ambiguous CI (`CI` overlaps `±0.30` and includes `0`):** Report explicitly as *"underpowered / inconclusive at the ±0.30 equivalence bound"* (do **not** tune bounds post hoc or claim equivalence).
   - **Genuine divergence (`CI` excludes `0` and extends past `±0.30`):** Report genuine transcriptional modulation openly and adjust mechanistic interpretation accordingly.
