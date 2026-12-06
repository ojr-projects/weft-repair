# Pre-Registration — Track `P3-A`: Selection-Free Human Trio DNMs & Independent-Individual Germline

- **Pre-Registration Timestamp:** `2026-12-06 15:53:11 UTC`
- **Status:** **LOCKED PRIOR TO EXECUTION** *(Zero real-data mutation statistics were computed prior to committing this pre-registration; only file headers/first 3–5 lines were inspected for coordinate & column schema verification.)*
- **Locked Confirmatory Script:** `scripts/p3a_germline_dnm_hgdp_confirmatory.py` (`SHA256: ee8c00cb7146b891f82d16a619ed1bd0ffebee3444a3f11c908f595f4b3517aa`)
- **Locked Frozen Template:** `results/v01_frozen_dev_sbs2_sbs13_template.json` (`SHA256: 9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe`)

---

## 1. Locked Input Checksums (`scratch/p3a_germline/`)

```text
7c3faef1dd0c5846706fdb2933ff9b5c0c6d85e2fcc7ee85cd0981b00d03a748  scratch/p3a_germline/decode2025_dnms.tsv
594c06cb445fd30b620631018144f680de35b1356dce04cc3f3c4e4b8d837d73  scratch/p3a_germline/decode2025_oNCOs.tsv
236aed18bead33181e526fee5d1472b6c48d5cdb0ed251c8ed32876c1c9c71e2  scratch/p3a_germline/ceph2019_second_gen.dnms.txt
7098120f4e770a0491daf6cd8cac7c73024316b1ac6b5cf56858b1e853439bd0  scratch/p3a_germline/ceph2019_third_gen.dnms.txt
6e32c54503b390b18335cd1ee17d52a19ac0a56f4f348a0d23e1de1c42d7ee47  scratch/p3a_germline/hgdp_wgs.20190516.full.chr21.vcf.gz
```

---

## 2. Pre-Registered Confirmatory Families (12 Primary Tests; 4 per Family, Holm-Bonferroni $\alpha = 0.05$)

All three families evaluate the exact Family 2 hypotheses (`H4a`, `H4b`, `H5a`, `H5b`) using the identical `b_odd` projection vector frozen from `PCAWG DEV`, 51-bp uppercase repeat-masking, CpG exclusion (`C` mutations followed by `G`), 2:1 local `±500 bp` (`MIN_SEP = 32`) exact-trinucleotide + 50-bp GC(`±1`)-matched controls for `H4`, and 50-kb block-sandwich variance:

1. **Family `P3A-1` — `deCODE 2025` Human Trio DNMs (Palsson et al., *Nature* 2025; `GRCh38` autosomes `chr1..chr22`):**
   - Cohort filtering: single-base `ACGT` SNVs matching `hg38.fa.gz`, `same_proband_min_dist >= 10 bp` (both variants in `< 10 bp` pairs dropped), deduplicated by `(chrom, pos0, cls)`, non-CpG, 51-bp uppercase repeat-masked; no `40k`/class cap (`seed = 2026120601`).
2. **Family `P3A-2` — `CEPH 2019` Three-Generation Pedigree DNMs (Sasani et al., *eLife* 2019; `hg19` autosomes `chr1..chr22`):**
   - Cohort filtering: merge `second_gen.dnms.txt` + `third_gen.dnms.txt` (0-based `start`), deduplicate `(chrom, pos0, ref, alt, sample_id)`, `same_sample_min_dist >= 10 bp`, deduplicate `(chrom, pos0, cls)`, matching `hg19.fa.gz`, non-CpG, 51-bp uppercase repeat-masked; no `40k`/class cap (`seed = 2026120602`).
3. **Family `P3A-3` — `HGDP 929` High-Coverage PCR-Free Genomes (`chr21`, Bergström et al., *Science* 2020; `GRCh38`):**
   - Cohort filtering: `FILTER == "PASS"`, biallelic single-base SNVs (`AC >= 1`, `AN > 0`), matching `hg38.fa.gz`, non-CpG, 51-bp uppercase repeat-masked; `40,000`/class cap on `H4a`/`H4b` matching `v03`/`v04` (`seed = 2026120603`).

### Primary Decision Rules (Holm-Bonferroni across 4 tests within each family at $\alpha = 0.05$)
- **`H4a` (`(-5,-4)`):** 50-kb block-sandwich `T_dG_Roll_Twist_3df_sand` ($\chi^2_3$, `p_holm < 0.05`) AND `T_cond(RC_even|odd) > T_cond(RC_odd|even)`.
- **`H4b` (`(-5,-3)`):** 50-kb block-sandwich `T9_sand` ($\chi^2_9$, `p_holm < 0.05`) AND `T_cond(RC_even|odd) > T_cond(RC_odd|even)`.
- **`H5a` (`VCN C>G vs C>T` `(+2,+3)`):** 50-kb block-sandwich conditional `Z_odd | RC_even6` (`p_2s_holm < 0.05` AND `Z > 0`).
- **`H5b` (`VCN C>A vs C>T` `(+2,+3)`):** 50-kb block-sandwich conditional `Z_odd | RC_even6` (`p_2s_holm < 0.05` AND `Z > 0`).

---

## 3. Pre-Registered Secondary (Non-Confirmatory) Analyses

- **`P3A-1` (`deCODE 2025`):** `VCN C>G vs C>A`; parent-of-origin (`mother` vs `father` separate runs + direct `2×2` factorial `dd` on `VCN C>G vs C>T` and `C>A vs C>T`); proband-cluster CR1 sensitivity (`cr1_cluster_1df`); no-10bp-filter sensitivity; `oNCO ±5 kb` vs non-`oNCO` split.
- **`P3A-2` (`CEPH 2019`):** Pooled transversion `VCN (C>G + C>A) vs C>T`, `VCN C>G vs C>A`, and `maternal` vs `paternal` splits.
- **`P3A-3` (`HGDP 929 chr21`):** Singleton (`AC == 1`) vs Common (`AF = AC / AN >= 0.05`) frequency stratification for `H4a`, `H4b`, `H5a`, `H5b`, plus `VCN C>G vs C>A`.

---

## 4. One-Shot Execution Command

```bash
python -u scripts/p3a_germline_dnm_hgdp_confirmatory.py --confirm-prereg \
  2>&1 | tee results/p3a_germline_dnm_hgdp_confirmatory.log
```
