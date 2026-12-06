# Pre-Registration — Track `P3-C`: Normal-Tissue APOBEC & Single-Molecule Duplex Sequencing

- **Pre-Registration Timestamp:** `2026-12-06 16:46:21 UTC`
- **Status:** **LOCKED PRIOR TO EXECUTION** *(Zero real-data WEFT/flank statistics computed prior to this commit.)*
- **Locked Confirmatory Script:** `scripts/p3c_normal_tissue_confirmatory.py` (`SHA256: e73cdfe63d1312fc82f43477c1d42dbe0685f07a78f3563743fcd8b9205a3a74`)
- **Locked Frozen Template:** `results/v01_frozen_dev_sbs2_sbs13_template.json` (`SHA256: 9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe`)
- **Synthetic Dry Run:** Verified `[DRY-RUN SYNTH PASS] 7403 bytes | F1 K_inf=10 | F2 n_fg=608` (including explicit `+`-strand `C` vs `-`-strand `G` reverse-complement and RFD-sign unit assertions).

---

## 1. Locked Input Checksums (`scratch/p3c_normal/`, `scratch/p3b_pog570/`, `scratch/okseq_rfd/`)

```text
775f136095d9a525d96be76bf2f7aedc4d46bdc42553d467dd21b6383735bfb1  scratch/p3c_normal/small_bowel_main.tar.gz
8d4d6780963379900a2c9bae01aeec2771e809cd9fbcd9b550e180c171c7cd71  scratch/p3c_normal/somamutdb_download.txt
7eca85a77c33935b00a158a075541050462d447066fd1a5031513bb677bf5630  scratch/p3c_normal/somamutdb_hg19_16.tar.gz
0961945fe88eb2b622fd2dcf473e0d8a86f8f9085de82f2bb393f8ae32698dc9  scratch/p3c_normal/somamutdb_hg19_33.tar.gz
e1492e8a1563d5b55fe0e1d05119eaaf373f344aaaa94a5c8e4fcfd648e760ef  scratch/p3c_normal/somamutdb_hg19_35.tar.gz
453b08193d54eb1891670a2a52ade089b9a7f54a9f0b99991b7a1638dfce2580  scratch/p3b_pog570/COSMIC_v3_SBS_GRCh37.txt
692800fd140d79709062a8b9549b47ef740eda3dc948f4e80492661e45675196  scratch/p3b_pog570/IMR90_RFD.bw
71f53f16d0596ac2803c2206d65bb8942fea9c336c048ef5657bb7e29524da3b  scratch/p3b_pog570/K562_RFD.bw
573ea12e703df874840c606b90a766a7b5e4efa5037a28065be41aa2b6fe653c  scratch/okseq_rfd/HeLa_S3_RFD.bw
0667f01947619063409a61f34157299a639034aa43772ab6e3994c92edde0ec2  scratch/okseq_rfd/GM06990_RFD.bw
```

---

## 2. Cohort Construction, Inclusion Rules & Upfront Power / Dilution Disclosures

1. **`P3C-1A` — Wang et al. (*Nature Genetics* 2023) Normal Small Intestine Crypt WGS (`hg19`):**
   - Strictly restrict to `condition == "Normal"` (`286` crypts / `33` donors; `59` Coeliac crypts excluded), `FILTER in ("PASS", ".")`, `chr1..22, chrX`, `hg19` reference-matched (`0` mismatches in pre-run QC), `valid21` uppercase repeat-masked.
   - **Primary APOBEC-active selection:** Author-labeled `APOBEC_positive == TRUE` (`57` Normal crypts across `21` donors), restricted to `TCW` (`TCA`/`TCT`) `C>T`/`C>G`/`C>A`, deduplicated at the **donor (`patient`) level** by `(patient, chrom, pos0, alt)` and `min_dist >= 10 bp` within donor (`K_inf = 21 >= 10`).
   - *A-priori methodological note:* Unpenalized 67-signature COSMIC v3 NNLS over-attributes flat `SBS1+SBS5+SBS18` small-intestine spectra to flat artifact signatures `SBS45..60` (dropping `166/286` crypts) and leaves `P(SBS13)>=0.70` `C>A = 6` (`K_inf = 1`), because normal small intestine carries non-APOBEC `SBS18` `C>A` mutations (`TCW C>A = 2,511`). Accordingly, `H1a` (`C>G vs C>A`) and `H1b` (`C>A vs C>T < +0.25`) may experience background `SBS18` `C>A` dilution in `P3C-1A`, motivating the pre-registered secondary direct `TCW C>G vs C>T` contrast (`K_inf = 21`) alongside `P3C-1A` `Bio-NNLS` sensitivity (`W_bio`, excluding `SBS43,45..60 \ SBS44`).

2. **`P3C-1B` — Lawson et al. (*Science* 2020) Normal Bladder Urothelium WGS (`hg19`):**
   - Strictly restrict to `GenomeWide == "WGS"` (`73` WGS microbiopsies across `19` donors; `579` WES biopsies excluded).
   - Run biological COSMIC v3 NNLS (`W_bio`, 50 non-artifact signatures, `tot >= 50`, cosine `recon_acc >= 0.70`), selecting APOBEC-active WGS microbiopsies with `SBS2 + SBS13 >= 50` (`17` biopsies across `10` independent donors; zero donor overlap with `Wang 2023`).
   - Restrict to `TCW` (`TCA`/`TCT`) `C>T`/`C>G`/`C>A`, `hg19` ref-matched, `valid21`, donor-deduplicated by `(IndividualID, chrom, pos0, alt)` and `min_dist >= 10 bp` within donor (`K_inf = 10 >= 10`).

3. **`P3C-2A` — Abascal et al. (*Nature* 2021) NanoSeq Single-Molecule Duplex WGS (`hg19`, `chr1..22`):**
   - All `67` duplex WGS samples across `37` donors (`<5e-9` error rate), donor-deduplicated `(IndividualID, chrom, pos0, alt)` + `min_dist >= 10 bp`, `valid51` repeat-mask, non-CpG (`NCG` excluded), `2:1` local `±[32..500]` exact-tri + `gc51(±1)` controls (`seed=20260405`), and 50-kb genomic-block sandwich.
   - *A-priori power note:* Total non-repeat autosomal NanoSeq count is modest (`14,207` donor-deduped SNVs across 37 donors), so individual `9-df` `H4b` / `H5a` / `H5b` tests have limited power; we therefore pre-register the `1-df` pooled transversion `VCN (C>G+C>A) vs C>T` (`b_odd`) and donor-clustered `CR1` checks as secondary endpoints.

4. **`P3C-2B` — Moore et al. (*Nature* 2021) Pan-Body Normal LCM-WGS (`hg19`, `chr1..22`):**
   - **Strictly exclude `Tissue == "Small intestine"` (`52` samples)** to preserve 16 disjoint normal organs across `14` donors (`165,798` donor-deduped autosomal SNVs) with zero overlap with `Wang 2023`.

---

## 3. Confirmatory Families (16 Primary Tests: 4 Holm-Corrected Tests per Cohort at $\alpha = 0.05$)

### Family `P3C-1` (`P3C-1A` and `P3C-1B`, exact `v03`/`v04`/`P3-B` Family 1 parity)
- **`H1a` (`TCW C>G vs C>A`, `(+2,+3)`):** Within-donor (`donor × tri`), frozen `b_23`, conservative `CR1 + t_{K_inf - 1}` (`K_inf >= 10`, $\hat\gamma > 0$, `p_1s_pos_holm < 0.05`).
- **`H1b` (`TCW C>A vs C>T`, `(+2,+3)`):** Within-donor (`donor × tri`), frozen `b_23`, conservative `CR1 + t_{K_inf - 1}` one-sided upper bound $\gamma < +0.25$ (`K_inf >= 10`, `p_upper_lt_025_holm < 0.05`).
- **`H2a` (`TCW (C>G+C>A) vs C>T`, `(+2,+3)`):** Within-donor (`donor × tri`), unclustered conditional `T_cond(RC_odd_3df | RC_even_6df)` ($\chi^2_3$, `p_holm < 0.05`).
- **`H2b` (`TCW (C>G+C>A) vs C>T`, `(+2,+3)`):** Within-donor (`donor × tri`), unclustered conditional `T_cond(off_6df | diag_3df)` ($\chi^2_6$, `p_holm < 0.05`).

**Pre-Registered Secondary Analyses (`P3C-1`):**
- Direct `TCW C>G vs C>T` `b_23` `CR1`, `YTCA` vs `RTCA` (+ `2×2 dd`), and constitutive OK-Seq RFD `H3_constitutive` (`>= 3/4` of `IMR90`/`GM06990`/`K562`/`HeLa_S3`, `lag_sign = +1`, `lag/lead` ratio + donor-jackknife `Δγ` TOST `|Δγ| < 0.30`).
- Biological COSMIC v3 NNLS `p >= 0.70` sensitivity across `P3C-1A` (`286` crypts) and `P3C-1B` (`72` retained WGS biopsies).
- Pooled normal epithelial APOBEC (`P3C-1_pooled` = `P3C-1A + P3C-1B`, assert `0` donor overlap, `31` normal donors): `H1a`, `H1b`, `H2a`, `H2b`, direct `C>G vs C>T`, `YTCA/RTCA`, and `H3_constitutive`.
- All-sample `VCN` non-CpG endogenous (`H4a`, `H4b`, `H5a`, `H5b`) in `P3C-1A` and `P3C-1B`.

### Family `P3C-2` (`P3C-2A` NanoSeq and `P3C-2B` Moore Pan-Body, exact `v03`/`v04`/`P3-A` Family 2 parity)
- **`H4a` (`(-5,-4)` vs `2:1` local `±[32..500]` controls):** 50-kb block-sandwich `T_sand(dG+Roll+Twist, 3 df)` (`p_holm < 0.05`) AND `T_cond(RC_even | odd) > T_cond(RC_odd | even)`.
- **`H4b` (`(-5,-3)` vs `2:1` local `±[32..500]` controls):** 50-kb block-sandwich `T9_sand` (`p_holm < 0.05`) AND `T_cond(RC_even | odd) > T_cond(RC_odd | even)`.
- **`H5a` (`VCN C>G vs C>T` on `(+2,+3)`):** 50-kb block-sandwich conditional `Z_odd | RC_even6` on frozen `b_odd` (`Z_sand > 0`, `p_2s_holm < 0.05`).
- **`H5b` (`VCN C>A vs C>T` on `(+2,+3)`):** 50-kb block-sandwich conditional `Z_odd | RC_even6` on frozen `b_odd` (`Z_sand > 0`, `p_2s_holm < 0.05`).

**Pre-Registered Secondary Analyses (`P3C-2`):**
- Pooled 1-df transversion `VCN (C>G+C>A) vs C>T` `b_odd` (`Z_sand`), negative-control `VCN C>G vs C>A`, donor-clustered `CR1` check (`P3C-2A`, 37 donors), exploratory NanoSeq `TCW` `b_23`, and `P3C-2B` organ stratification (`Internal_NonUV_Somatic`, `Internal_NonUV_All`, `Testicle_Only`, `Skin_Only`).

---

## 4. One-Shot Execution Command

```bash
python -u scripts/p3c_normal_tissue_confirmatory.py --confirm-prereg \
  2>&1 | tee results/p3c_normal_tissue_confirmatory.log
```
