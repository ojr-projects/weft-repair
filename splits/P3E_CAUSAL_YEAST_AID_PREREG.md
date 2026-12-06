# Pre-Registration — Track `P3-E` (Option A): Causal Yeast APOBEC Genetics & Human B-Cell AID Generalization

- **Pre-Registration Timestamp:** `2026-12-06 20:02:24 UTC` *(Parser-offset patch amendment `2026-12-06 20:03:32 UTC` — initial run crashed with `StopIteration` in `Taylor` Sheet A before writing output because column A is blank and `Genotype` starts in column B; fixed header lookup `"Genotype" in r` with zero statistical/threshold changes.)*
- **Status:** **LOCKED PRIOR TO EXECUTION** *(Zero real-data `P3E-2`/`P3E-3` outputs or `P3E-1` numeric JSON computed before patch; initial run only logged `[P3E-1 Puzon] pass=5/5` prior to crashing in `run_p3e_2_taylor`.)*
- **Locked Confirmatory Script:** `scripts/p3e_causal_yeast_aid_confirmatory.py` (`SHA256: 3f68bcef260e81551bc670cb7cbb7115efcbbf56220da8e4019882c746c4258c`)
- **Locked Frozen Template:** `results/v01_frozen_dev_sbs2_sbs13_template.json` (`SHA256: 9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe`)
- **Synthetic Dry Run:** Verified `[DRY-RUN SYNTH PASS] 1667 bytes | K_cr1=13 | K_ca=18 | n_blk=30`.

---

## 1. Locked Input Checksums (`scratch/p3e_causal/`)

```text
3a0d1ce9a64b97eb6743cd8d660a55ec8140be7df18de7d0166e0b56235bbbb8  scratch/p3e_causal/puzon2026_pmc13438585_supp.zip
a4f53fabbbf0693d59193ff3d186de38f7310adc91f290577c5f8f91a5b385d5  scratch/p3e_causal/taylor2013_elife00534_supp1.xlsx
e3a70396853eff5a012077efbd06cb97d858e12349745d102e316bb8f620f266  scratch/p3e_causal/sacCer3.fa.gz
01a8268a4708feb60f0ce667b6794bd14f0b84efe02b9f7628c72d2a70e2c357  scratch/p3e_causal/machado2022_colonyinfo.txt
172a9e80933c32909d8483e0b5bf81bef6a4263beb094460d7f69245ece34ad0  scratch/p3e_causal/machado2022_som2_indel_SNV_allDF_v2.txt.gz
```

**Verified Coordinate Conventions (Pre-Execution Schema Check):**
- `Puzon et al. (2026)` `pnas.2609794123.sd03.xlsx`: `START` is **0-based** (`100,055 / 100,055` exact `CONTEXT[40:61]` matches against `sacCer3`; `0` mismatches).
- `Taylor et al. (2013)` `elife-00534-supp1-v1.xlsx`: `Position` is **1-based** (`7,399 / 7,399` exact matches against `sacCer3`; `0` mismatches).
- `Machado et al. (2022)` `som2_indel_SNV_allDF_v2.txt.gz`: `pos` is **1-based** `hg19` (`382,085` `ref_ok`, `0` mismatches; handles scientific notation via `int(float(pos)) - 1`).

---

## 2. Confirmatory Families (10 Primary Hypotheses; Holm-Bonferroni $\alpha = 0.05$ within each Family)

### Family `P3E-1` — Causal Yeast Genetics (`Puzon et al., PNAS 2026`, `sacCer3`, `29 mph1Δ` / `52 WT` / `17 ung1Δ` clones; clone dedup + `min_dist >= 10 bp`)
Uses frozen human `DEV` `b_23`:
- **`E1a` (`mph1Δ TCN C>G vs C>T`, `(+2,+3)`):** Within-clone (`clone × tri`), conservative `CR1 + t_{K_inf - 1}` ($\hat\gamma > 0$, `p_1s_pos_holm < 0.05`).
- **`E1b` (`mph1Δ TCN C>G vs C>A`, `(+2,+3)`):** Within-clone (`clone × tri`), conservative `CR1 + t_{K_inf - 1}` ($\hat\gamma > 0$, `p_1s_pos_holm < 0.05`).
- **`E1c` (`mph1Δ TCN (C>G+C>A) vs C>T` conditional `RC-odd | RC-even`):** Within-clone (`clone × tri`), unclustered model $\chi^2_3$ (`p_holm < 0.05`).
- **`E1d` (`mph1Δ TCN (C>G+C>A) vs C>T` conditional `off | diag`):** Within-clone (`clone × tri`), unclustered model $\chi^2_6$ (`p_holm < 0.05`).
- **`E1e` (`UNG1` Stage-Isolation: `mph1Δ TCN C>G` vs `ung1Δ TCN C>T`):** Stratified by `tri`, frozen `b_23`, delete-1 clone jackknife conservative SE `max(se_model, se_jack)` across all `29 + 17 = 46` clones ($\hat\gamma > 0$, one-sided `p_holm < 0.05`).

**Pre-Registered Secondary (`P3E-1`):** Stage-2 `UNG1` excision footprint (`mph1Δ TCN C>T vs ung1Δ TCN C>T` and `WT TCN C>T vs ung1Δ TCN C>T`), `WT` `TCN` (`52` clones) + `mph1Δ vs WT` `dd`, `mph1Δ TCN C>A vs C>T`, `VCN`, `YTCA vs RTCA`, extended `+2..+7` frozen human transfer scan (`(+2,+3)`..`(+6,+7)`), and no-10bp-filter / `COMPLEX_ID == "."` sensitivity.

### Family `P3E-2` — Multi-Deaminase Yeast Validation (`Taylor et al., eLife 2013`, `sacCer3`, `BY4741 WT` ± `ung1Δ`; clone dedup + `min_dist >= 10 bp`)
- **`E2a` (`BY4741 WT` Non-`TCW` Deaminases `AID* + A3G*` pooled, `C>G vs C>T`, `(+2,+3)`):** Stratified by `(Deaminase × tri)`, frozen `b_23`, delete-1 clone jackknife conservative SE ($\hat\gamma > 0$, one-sided `p_holm < 0.05`).
- **`E2b` (`BY4741 WT` `AID*` alone, `C>G vs C>T`, `(+2,+3)`):** Stratified by `tri`, frozen `b_23`, delete-1 clone jackknife conservative SE ($\hat\gamma > 0$, one-sided `p_holm < 0.05`).

**Pre-Registered Secondary (`P3E-2`):** `AID*` strict `WRC`, `AID* C>G vs C>A`, `A3G*` (`all-C` & `CC`), `A3A+A3B`, all `BY4741 WT` deaminases pooled (`C>G vs C>T`, `C>G vs C>A`), and `WT C>T vs ung1Δ C>T`.

### Family `P3E-3` — Human B-Cell AID Somatic Hypermutation (`Machado et al., Nature 2022`, `hg19`; donor-deduped + `valid21` + `min_dist >= 10 bp`)
Uses canonical `WRC` (`-2 in {A,T}, -1 in {A,G}`), canonical `IG` loci (`chr14:106000000-107349540`, `chr2:89000000-90300000`, `chr22:22300000-23300000`), and `Non-AID Controls` (`Naive B + Naive T + Memory T + HSC`):
- **`E3a` (`Memory B` Canonical `IG` `WRC C>G vs C>T`, `(+2,+3)`):** Stratified by `tri`, frozen `b_23`, delete-1 donor jackknife conservative SE across `Memory B` donors ($\hat\gamma > 0$, one-sided `p_holm < 0.05`).
- **`E3b` (`Memory B` Genome-Wide `WRC C>G vs C>A`, `(+2,+3)` — `VCN`-null contrast):** Stratified by `donor × tri`, 50-kb genomic-block sandwich along frozen `b_23` (`Z_sand > 0`, one-sided `p_holm < 0.05`, plus donor/clone `CR1`).
- **`E3c` (`Memory B` vs `Non-AID Controls` `2×2` Factorial `dd` on `WRC C>G vs C>T`, `(+2,+3)`):** Stratified by `tri`, frozen `b_23`, delete-1 donor jackknife conservative SE across all `7` donors ($\hat\gamma_{\text{dd}} > 0$, one-sided `p_holm < 0.05`).

**Pre-Registered Secondary (`P3E-3`):** `Memory B IG` without `min_dist >= 10 bp` filter (`WRC` & `all-C`), `Memory B` 2-kb clustered SHM hotspots (`>= 3` SNVs), `Memory B non-IG` off-target `WRC`, `Memory B vs Naive B` only `dd`, and `Non-AID Controls` negative (`WRC C>G vs C>A` on `b_23`) & positive (`VCN H5a/H5b` on `b_odd`) audits.

---

## 3. One-Shot Execution Command

```bash
python -u scripts/p3e_causal_yeast_aid_confirmatory.py --confirm-prereg \
  2>&1 | tee results/p3e_causal_yeast_aid_confirmatory.log
```
