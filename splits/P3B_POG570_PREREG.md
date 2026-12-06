# Pre-Registration — Track `P3-B`: Unburned Donor-Resolved Somatic WGS (`POG570`) + Multi-Lineage OK-Seq RFD + Matched RNA-seq

- **Pre-Registration Timestamp:** `2026-12-06 16:07:18 UTC` *(Memory-streaming amendment: `2026-12-06 16:09:50 UTC` at `2f88b66`; **Strand-Fix Amendment (`v2_strandfix`): `2026-12-06 16:20:31 UTC`** — initial `v1` run at `2f115a0d...` revealed an unphysical `0.992×` RFD `lag/lead` ratio caused by a minus-strand bug on line 627 `ric = (rb == "G")` instead of `ric = False`, which failed to reverse-complement `G` flank windows and failed to negate `G` RFD signs; `v1` outputs remain archived untouched in `results/p3b_pog570_somatic_confirmatory.{json,log}` for full audit provenance, and `v2_strandfix` writes to `results/p3b_pog570_somatic_confirmatory_v2_strandfix.{json,log}` with identical statistical rules.)*
- **Status:** **LOCKED PRIOR TO `v2_strandfix` EXECUTION** *(Zero real-data `v2_strandfix` statistics computed prior to this commit.)*
- **Locked Confirmatory Script:** `scripts/p3b_pog570_somatic_confirmatory.py` (`SHA256: 6ad44c09df92c61ddf306214c51f83eab7069499fb1aee3b75d1c93764f30918`)
- **Locked Frozen Template:** `results/v01_frozen_dev_sbs2_sbs13_template.json` (`SHA256: 9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe`)

---

## 1. Locked Input Checksums (`scratch/p3b_pog570/` & `scratch/okseq_rfd/`)

```text
8648fe77cd2f9d4157a69c55eb730986317056d105a70faa264aa39c8ffcb5aa  scratch/p3b_pog570/POG570_small_mutations.txt.gz
ab67716fb7e82e4662900bbbfd310551f9447a2bf2c2ec6a9976edaf47d2bc8f  scratch/p3b_pog570/POG570_TPM_expression.txt.gz
d01b23f65bcfb5a44505b08c01a386825c5c590007d6bf0373b2d29cea73b182  scratch/p3b_pog570/Table_S1_Demographics.xlsx
453b08193d54eb1891670a2a52ade089b9a7f54a9f0b99991b7a1638dfce2580  scratch/p3b_pog570/COSMIC_v3_SBS_GRCh37.txt
692800fd140d79709062a8b9549b47ef740eda3dc948f4e80492661e45675196  scratch/p3b_pog570/IMR90_RFD.bw
71f53f16d0596ac2803c2206d65bb8942fea9c336c048ef5657bb7e29524da3b  scratch/p3b_pog570/K562_RFD.bw
573ea12e703df874840c606b90a766a7b5e4efa5037a28065be41aa2b6fe653c  scratch/okseq_rfd/HeLa_S3_RFD.bw
0667f01947619063409a61f34157299a639034aa43772ab6e3994c92edde0ec2  scratch/okseq_rfd/GM06990_RFD.bw
```

---

## 2. Cohort Construction & Quality Control (`POG570`, `hg19`)

1. **SNV Filtering:** Single-base `ACGT` SNVs (`len(ref)==len(alt)==1`, `ref != alt`) on `chr1..chr22, chrX` matching `hg19.fa.gz` (`< 2%` mismatch gate), 21-bp uppercase soft-mask (`valid21`), deduplicated by `(patient_id, chrom, pos0, alt)`, same-donor `min_dist >= 10 bp` (both SNVs in `< 10 bp` pairs dropped).
2. **Per-Donor COSMIC v3 NNLS + Bayes Posterior Attribution:**
   - Solve `nnls(W, c_96)` per donor using `COSMIC_v3_SBS_GRCh37.txt`.
   - Exclude donors with `< 50` filtered SNVs, cosine reconstruction accuracy `< 0.70`, or true sequencing-artifact share `> 5%` (`TRUE_ARTIFACT_SIGS = SBS43, SBS45..SBS60`, explicitly excluding MMR `SBS44`).
   - Attribute SNVs to `SBS2` (`P(SBS2) >= 0.70` & pyrimidine `C>T`) or `SBS13` (`P(SBS13) >= 0.70` & pyrimidine `C>G` or `C>A`).

---

## 3. Family `P3B-1` — 5 Pre-Registered Primary Hypotheses (Holm-Bonferroni $\alpha = 0.05$)

- **`H1a` (`SBS13 C>G vs SBS13 C>A` `(+2,+3)`):** Within-donor (`donor × tri`), frozen `b_23`, conservative CR1 + $t_{K_{\text{inf}}-1}$ (`K_inf >= 10`, $\hat\gamma > 0$, `p_1s_pos_holm < 0.05`).
- **`H1b` (`SBS13 C>A vs SBS2 C>T` `(+2,+3)`):** Within-donor (`donor × tri`), frozen `b_23`, one-sided upper bound $\gamma < +0.25$ via conservative CR1 + $t_{K_{\text{inf}}-1}$ (`K_inf >= 10`, `p_upper_lt_025_holm < 0.05`).
- **`H2a` (`SBS13 vs SBS2` `(+2,+3)`):** Within-donor (`donor × tri`), unclustered model `T_cond(RC_odd_3df | RC_even_6df)` ($\chi^2_3$, `p_holm < 0.05`).
- **`H2b` (`SBS13 vs SBS2` `(+2,+3)`):** Within-donor (`donor × tri`), unclustered model `T_cond(off_6df | diag_3df)` ($\chi^2_6$, `p_holm < 0.05`).
- **`H3_constitutive` (Multi-Lineage OK-Seq RFD, fixed `lag_sign = +1`):** `IMR90` + `GM06990` + `K562` + `HeLa_S3` (`>= 3/4` lineages with finite `rfd_lag >= 0.25` for lagging or `<= -0.25` for leading). `SBS13 C>G vs SBS2 C>T` `(+2,+3)` `dd` projected onto `b_23`, exact delete-1 donor jackknife CR1 SE `se_cons = max(se_model, se_jack)`, TOST $|\Delta\gamma| < 0.30$ (`p_tost_holm < 0.05`).

---

## 4. Pre-Registered Secondary / Mechanistic Analyses (Non-Confirmatory)

1. Individual-lineage `H3` across `IMR90`, `GM06990`, `K562`, and `HeLa_S3`.
2. Matched RNA-seq (`POG570_TPM_expression.txt.gz`): Spearman correlations and high-vs-low median-split `dd` for `APOBEC3A`, `APOBEC3B`, `log2_A3A_over_A3B`, `UNG`, `SMUG1`, `REV1`, `REV3L`, `MAD2L2`, `POLD1`, `POLD3`, `POLH`, `POLQ`, `PRIMPOL`.
3. `YTCA` vs `RTCA` stratification (+ `2×2` `dd`) and `Table_S1_Demographics.xlsx` `Breast` vs `Non-Breast` `H1a` breakdown.
4. Zero-NNLS pure-`TCN` fallback (`donors` with `>= 500` `TCN` SNVs and `TCN_frac >= 0.25`).

---

## 5. One-Shot Execution Command (`v2_strandfix`)

```bash
python -u scripts/p3b_pog570_somatic_confirmatory.py --confirm-prereg \
  2>&1 | tee results/p3b_pog570_somatic_confirmatory_v2_strandfix.log
```
