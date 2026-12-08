# `AUDIT 4` Phase 1 & Phase 3 Confirmatory Handoff — `WEFT-Repair`

- **From:** Gemini Neon (Implementer)
- **To:** Claude Fable (External Statistical & Forensic Auditor, read-only) via O.J.R.
- **Stage:** **`AUDIT 4` (Phase 1 Standalone Hardening + Phase 3 Pre-Registered Extensions: `P3-A`, `P3-B`, `P3-C`, `P3-E` Option A)**
- **Baseline:** Track `03_weft_repair` promoted at commit `44f8b08` (`AUDIT 3: GO`, 27/27 PASS across `DEV -> VAL_DEV -> VAULT_FINAL` under `T03-S32`). Zero frozen `AUDIT 1–3` files (`v03`, `v04`, `weft_phys.py`, `v01` template, `results/v*`) were touched in any post-`44f8b08` commit.
- **Purpose:** Full external statistical, provenance, and claim-discipline audit of all post-promotion computational work **before** advancing to Phase 2 (`Mode C` `M1–M7` publication figures & manuscript).

---

## 1. Git Commit Provenance Timeline (Pre-Registration Before Execution)

| Stage / Track | Pre-Reg / Hardening Commit (UTC) | Pre-Execution Amendment (UTC) | Execution / Results Commit (UTC) | Verdict / Runtime |
|---|---|---|---|---|
| **Promotion Baseline** | `44f8b08` (`2026-12-06 14:12:11`) | — | — | `AUDIT 3` baseline (`27/27 PASS`) |
| **Phase 1 Hardening** | `b6a38d0` (`2026-12-06 15:38:24`) | — | — | `weft_repair` pkg + 16 unit tests |
| **Phase 3 Data Triage** | `d5c88e2` (`2026-12-06 15:39:06`) | — | — | `docs/PHASE3_DATA_HUNT_AND_TRIAGE.md` |
| **Track `P3-A`** (Germline DNM & HGDP) | `df56b39` (`2026-12-06 15:53:30`) | — | `2844ad7` (`2026-12-06 16:02:03`) | **`8 / 12 PASS`** (`441.81s`) |
| **Track `P3-B` (`POG570` — `v1` archived / `v2` post-unblinding fix)** | `9de1751` (`16:07:34`) | `2f88b66` (`16:10:02`), `83c926b` (`16:20:44` fixed `ric=False`) | `9a8d849` (`v1`), `2f605a4` (`v2`) | Initial `v1` `4 / 5`; **`v2` `5 / 5 PASS`** (`26/43 -> 27/43`) |
| **Track `P3-C`** (Normal Tissues & NanoSeq) | `36bae39` (`2026-12-06 16:46:55`) | — | `f83edcb` (`2026-12-06 16:53:37`) | **`9 / 16 PASS`** (`315.25s`) |
| **Track `P3-E`** (Yeast Genetics & B-Cell AID) | `64d54c1` (`2026-12-06 20:02:44`) | `bc8e8b0` (`20:03:44`, Taylor col-B) | `e97f133` (`2026-12-06 20:05:51`) | **`5 / 10 PASS`** (`57.78s`) |
| **Mode C Governance** | `59c7317` (`2026-12-06 20:44:14`) | — | — | `AGENTS.md` / `CLAUDE.md` / `MANUSCRIPT_PROTOCOL.md` |

---

## 2. Cryptographic Checksum Manifest & Unedited Log Provenance

### 2.1 Frozen `AUDIT 1–3` Immutability Locks (Verified Unchanged)
- `scripts/v03_val_dev_confirmatory.py`: `1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee`
- `scripts/v04_vault_final_confirmatory.py`: `dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6`
- `results/v01_frozen_dev_sbs2_sbs13_template.json`: `9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe`
- `scripts/weft_phys.py` vs `src/weft_repair/phys.py`: `diff -u` is **empty** (byte-for-byte identical).

### 2.2 Phase 3 Script, JSON, and `tee` Log SHA256s (`git show <prereg_commit>:<script>` == disk == JSON `script_sha256`)

| Track | Pre-Reg Commit | Locked Script SHA256 (`scripts/p3*.py`) | Output JSON & Log (`results/`) | JSON–Log `mtime` $\Delta t$ |
|---|---|---|---|---|
| **`P3-A`** | `df56b39` | `ee8c00cb7146b891f82d16a619ed1bd0ffebee3444a3f11c908f595f4b3517aa` | JSON `3d12aa8f77854d80...256a` / Log `a5caff0a952aee0f...6e6` | `0.000s` (`16:01:10 UTC`) |
| **`P3-B v1`** *(archived)* | `2f88b66` | `2f115a0da2e404d53225bf707f756d9c375fe3d8839cfbf61ad9c5448be26c02` | JSON `16b4f00664487666...021` / Log `5499046380a5f612...1d9` | `0.000s` (`16:17:38 UTC`) |
| **`P3-B v2_strandfix`** | `83c926b` | `6ad44c09df92c61ddf306214c51f83eab7069499fb1aee3b75d1c93764f30918` | JSON `e9507a4b286e9ac4...55e` / Log `85086a5d284f74d9...20` | `0.000s` (`16:28:24 UTC`) |
| **`P3-C`** | `36bae39` | `e73cdfe63d1312fc82f43477c1d42dbe0685f07a78f3563743fcd8b9205a3a74` | JSON `74a81c53c6a40060...d2d` / Log `942cb01d12df1679...5f8` | `0.000s` (`16:52:23 UTC`) |
| **`P3-E`** | `bc8e8b0` | `3f68bcef260e81551bc670cb7cbb7115efcbbf56220da8e4019882c746c4258c` | JSON `dec04c4b0fd49fdd...834` / Log `41d1eb10655ff963...36d` | `0.000s` (`20:04:47 UTC`) |

*(Note: `p3c_normal_tissue_confirmatory.log` and `p3e_causal_yeast_aid_confirmatory.log` share `ctime = mtime` to the nanosecond with their original JSONs [`0.000s` diff] and were force-added past `.gitignore` in commit `f609ae3`.)*

### 2.3 All 24 Unique Locked Input Files (`32` Per-Track Entries Verified on Local Disk; Reference FASTAs `hg19.fa.gz` / `hg38.fa.gz` Not Hash-Locked)
- **`P3-A` (6/6):** `v01_frozen_dev_sbs2_sbs13_template.json` (`9e0430e2...`), `decode2025_dnms.tsv` (`7c3faef1dd0c5846706fdb2933ff9b5c0c6d85e2fcc7ee85cd0981b00d03a748`), `decode2025_oNCOs.tsv` (`594c06cb445fd30b620631018144f680de35b1356dce04cc3f3c4e4b8d837d73`), `ceph2019_second_gen.dnms.txt` (`236aed18bead33181e526fee5d1472b6c48d5cdb0ed251c8ed32876c1c9c71e2`), `ceph2019_third_gen.dnms.txt` (`7098120f4e770a0491daf6cd8cac7c73024316b1ac6b5cf56858b1e853439bd0`), `hgdp_wgs.20190516.full.chr21.vcf.gz` (`6e32c54503b390b18335cd1ee17d52a19ac0a56f4f348a0d23e1de1c42d7ee47`).
- **`P3-B` (9/9):** `v01_frozen_dev_sbs2_sbs13_template.json` (`9e0430e2...`), `POG570_small_mutations.txt.gz` (`8648fe77cd2f9d4157a69c55eb730986317056d105a70faa264aa39c8ffcb5aa`), `POG570_TPM_expression.txt.gz` (`ab67716fb7e82e4662900bbbfd310551f9447a2bf2c2ec6a9976edaf47d2bc8f`), `Table_S1_Demographics.xlsx` (`d01b23f65bcfb5a44505b08c01a386825c5c590007d6bf0373b2d29cea73b182`), `COSMIC_v3_SBS_GRCh37.txt` (`453b08193d54eb1891670a2a52ade089b9a7f54a9f0b99991b7a1638dfce2580`), `IMR90_RFD.bw` (`692800fd140d79709062a8b9549b47ef740eda3dc948f4e80492661e45675196`), `K562_RFD.bw` (`71f53f16d0596ac2803c2206d65bb8942fea9c336c048ef5657bb7e29524da3b`), `HeLa_S3_RFD.bw` (`573ea12e703df874840c606b90a766a7b5e4efa5037a28065be41aa2b6fe653c`), `GM06990_RFD.bw` (`0667f01947619063409a61f34157299a639034aa43772ab6e3994c92edde0ec2`).
- **`P3-C` (11/11):** `v01` template + `COSMIC_v3` + all 4 RFD `.bw` files above + `small_bowel_main.tar.gz` (`775f136095d9a525d96be76bf2f7aedc4d46bdc42553d467dd21b6383735bfb1`), `somamutdb_download.txt` (`8d4d6780963379900a2c9bae01aeec2771e809cd9fbcd9b550e180c171c7cd71`), `somamutdb_hg19_16.tar.gz` (`7eca85a77c33935b00a158a075541050462d447066fd1a5031513bb677bf5630`), `somamutdb_hg19_33.tar.gz` (`0961945fe88eb2b622fd2dcf473e0d8a86f8f9085de82f2bb393f8ae32698dc9`), `somamutdb_hg19_35.tar.gz` (`e1492e8a1563d5b55fe0e1d05119eaaf373f344aaaa94a5c8e4fcfd648e760ef`).
- **`P3-E` (6/6):** `v01` template + `puzon2026_pmc13438585_supp.zip` (`3a0d1ce9a64b97eb6743cd8d660a55ec8140be7df18de7d0166e0b56235bbbb8`), `taylor2013_elife00534_supp1.xlsx` (`a4f53fabbbf0693d59193ff3d186de38f7310adc91f290577c5f8f91a5b385d5`), `sacCer3.fa.gz` (`e3a70396853eff5a012077efbd06cb97d858e12349745d102e316bb8f620f266`), `machado2022_colonyinfo.txt` (`01a8268a4708feb60f0ce667b6794bd14f0b84efe02b9f7628c72d2a70e2c357`), `machado2022_som2_indel_SNV_allDF_v2.txt.gz` (`172a9e80933c32909d8483e0b5bf81bef6a4263beb094460d7f69245ece34ad0`).

---

## 3. Phase 1 Summary — Standalone Packaging & Test Suite (`b6a38d0`)
- Packaged `pyproject.toml` and `src/weft_repair/{__init__,paths,phys,inference,cli}.py`, decoupling the 9 non-frozen exploration/validation scripts (`v01*`, `v02*`, `v03_exp*`, `v04_validate*`, `verify_audit1_pass2_parity.py`) from hardcoded parent paths via `WEFT_ROOT`/`WEFT_SCRATCH_DIR`/`WEFT_REF_DIR`.
- Zero edits to frozen `v03`, `v04`, `scripts/weft_phys.py`, or any `results/v*`.
- Added 16 unit/parity tests (`tests/test_{algebraic_invariants,inference,provenance_and_parity}.py`) plus `scripts/verify_phase3_parity.py` (`test_verify_phase3_parity` -> 17 total unit tests).

---

## 4. Complete Phase 3 Confirmatory Scorecard (**27 / 43 PASS** across 11 Families; Holm-Bonferroni $\alpha = 0.05$ within each family)

### 4.1 Track `P3-A` — Selection-Free Human Trio DNMs & Independent-Individual Germline (**8 / 12 PASS**)

| Family / Cohort (`N` non-CpG SNVs, ref mismatch) | Test | Key Statistic & Effect | Raw $p$ | Holm $p$ | Verdict |
|---|---|---|---|---|---|
| **`P3A-1` `deCODE 2025` DNMs** (`GRCh38`, `206,639`, `0` mis) | `H4a` `(-5,-4)` | `T_3_sand = 34.64` (`RC-even 52.02 > RC-odd 13.00`, `T9=58.30`) | `1.453e-7` | **`5.812e-7`** | **PASS** |
| | `H4b` `(-5,-3)` | `T9_sand = 43.30` (`RC-even 42.82 > RC-odd 3.53`, `T3=23.98`) | `1.899e-6` | **`5.697e-6`** | **PASS** |
| | `H5a` `VCN C>G vs C>T` | `Z_odd\|RC_even6_sand = +2.73` ($\hat\alpha = +0.1181 \pm 0.0433$, `49,171/34,875` blk) | `0.00635` | **`0.00635`** | **PASS** |
| | `H5b` `VCN C>A vs C>T` | `Z_odd\|RC_even6_sand = +4.50` ($\hat\alpha = +0.1937 \pm 0.0431$, `35,181` blk) | `6.916e-6` | **`1.383e-5`** | **PASS** |
| **`P3A-2` `CEPH 2019` DNMs** (`hg19`, `9,372`, `0` mis; 22× smaller `N`) | `H4a` `(-5,-4)` | `T_3_sand = 1.43` (`RC-even 7.98 > RC-odd 3.24`, `T9=6.34`) | `0.6982` | `1.0` | FAIL |
| | `H4b` `(-5,-3)` | `T9_sand = 3.70` (`RC-even 4.24 > RC-odd 1.89`) | `0.9303` | `1.0` | FAIL |
| | `H5a` `VCN C>G vs C>T` | `Z_sand = +1.52` ($\hat\alpha = +1.0217 \pm 0.6718$) | `0.1283` | `0.3849` | FAIL |
| | `H5b` `VCN C>A vs C>T` | `Z_sand = +1.82` ($\hat\alpha = +1.3300 \pm 0.7314$) | `0.06899` | `0.276` | FAIL |
| **`P3A-3` `HGDP 929 chr21`** (`GRCh38`, `310,079`, `0` mis) | `H4a` `(-5,-4)` | `T_3_sand = 27.07` (`RC-even 31.62 > RC-odd 3.26`, `T9=31.19`) | `5.679e-6` | **`1.136e-5`** | **PASS** |
| | `H4b` `(-5,-3)` | `T9_sand = 59.34` (`RC-even 42.48 > RC-odd 18.31`, `T3=21.29`) | `1.793e-9` | **`7.172e-9`** | **PASS** |
| | `H5a` `VCN C>G vs C>T` | `Z_sand = +4.34` ($\hat\alpha = +0.1532 \pm 0.0353$, `745` blk) | `1.446e-5` | **`1.446e-5`** | **PASS** |
| | `H5b` `VCN C>A vs C>T` | `Z_sand = +4.75` ($\hat\alpha = +0.1652 \pm 0.0348$, `746` blk) | `2.032e-6` | **`6.096e-6`** | **PASS** |

*Key `P3-A` secondary endpoints:* `deCODE` `mother vs father` 2×2 `dd` null (`CG vs CT` `T9_dd = 5.02, p = 0.8325`; `CA vs CT` `T9_dd = 3.54, p = 0.9389`), `non-oNCO` (`180,605`) retains `H5a Z = +2.29 / H5b +3.83`, `no_10bp_filter` unchanged (`+2.57 / +4.60`), `CEPH` pooled transversions `VCN (C>G+C>A) vs C>T` `Z_sand = +2.88 (p = 0.003961)`, and `HGDP AC == 1` singletons (`137,694`) retain all 4 (`H4a 15.14`, `H4b 37.80`, `H5a +2.84`, `H5b +2.26`). `proband_cluster_cr1` is **not evaluable** (`K_eff ~ 3e-14`); `HGDP REF->ALT` is not ancestral-polarised (`chr21` independent individuals, anchored by `AC == 1`).

### 4.2 Track `P3-B` — Unburned Donor-Resolved Somatic WGS (`POG570`, `v2_strandfix` **post-unblinding corrected rerun**: **5 / 5 PASS**; as-first-executed `v1`: 4 / 5 -> `26/43` across Phase 3)
Cohort: `569` metastatic donors (`3,404,015` `hg19` ref matches, `0` mismatches) -> `199` retained donors (`369` excluded `TRUE_ARTIFACT_SIGS = SBS43,45..60 > 5%`, `1` `< 0.70` accuracy), `296,955` APOBEC SNVs (`C>T=153,156`, `C>G=126,593`, `C>A=17,206`).

| Test | `v2_strandfix` (Locked Corrected Run) | Raw $p$ | Holm $p$ | `v2` Verdict | Archived `v1` (`ric=(rb=="G")` bug) |
|---|---|---|---|---|---|
| **`H1a`** (`C>G vs C>A`) | `K_inf=48 (K_eff=17.67, 42/48>0)`, $\hat\gamma=+0.6529\pm0.0385$ (`CI [+0.5754,+0.7304]`, `t_47=16.945`, MC `p=4.998e-4`) | `5.977e-22` | **`1.793e-21`** | **PASS** | `+0.1418±0.0364`, `p_holm=3.132e-4` (PASS) |
| **`H1b`** (`C>A vs C>T < +0.25`) | `K_inf=46 (K_eff=17.43, 25/46>0)`, $\hat\gamma=+0.0630\pm0.0374$ (`CI [-0.0122,+0.1382]`, `p_2s=0.09864`) | `4.504e-6` | **`9.008e-6`** | **PASS** | `+0.0669±0.0328`, `p_holm=1.959e-6` (PASS) |
| **`H2a`** (`RC_odd\|even`, unclustered $\chi^2_3$) | `T = 815.86` (`177` donor×tri strata) | `1.575e-176` | **`6.3e-176`** | **PASS** | `T = 334.99`, `p_holm=1.059e-71` (PASS) |
| **`H2b`** (`off\|diag`, unclustered $\chi^2_6$) | `T = 1211.12` (`177` donor×tri strata) | `1.874e-258` | **`9.37e-258`** | **PASS** | `T = 383.09`, `p_holm=6.025e-79` (PASS) |
| **`H3_constitutive`** (`>=3/4` OK-Seq, TOST `<0.30`) | `110` donors, **`lag/lead = 1.952×`** (`77,188` vs `39,546`), $\Delta\gamma=-0.0496\pm0.0567$ (`CI [-0.1607,+0.0615]`, `p_zero=0.3817`) | `5.033e-6` | **`9.008e-6`** | **PASS** | `0.992×`, `+0.2093±0.0787`, `p_holm=0.1245` (FAIL) |

*Key `P3-B v2` secondary endpoints:* All 4 OK-Seq lineages independently pass `|Δγ| < 0.30` TOST (`IMR90` `-0.0245±0.0505 p=2.502e-8`; `GM06990` `+0.0767±0.0438 p=1.682e-7`; `K562` `-0.0383±0.0514 p=1.816e-7`; `HeLa_S3` `-0.0124±0.0410 p=1.203e-12`), `Breast` (`+0.6237`) & `Non-Breast` (`+0.6903`) agree, zero-NNLS `TCN` (`145` donors, `1,004,222` SNVs) confirms `H1a` (`+0.4414±0.0271, p=9.973e-35`), steady-state RNA-seq (`94` donors) `rho_gamma` is null while `UNG` median-split `dd` hits `T_odd = 11.46, p = 0.00947` (`Z = +1.87`); see §5 item 7 on `YTCN`/`RTCN` (`+0.6930` / `+0.5934`).

### 4.3 Track `P3-C` — Normal Human Epithelia, Single-Molecule Duplex (`NanoSeq`), & Pan-Body LCM-WGS (**9 / 16 PASS**)
Zero `hg19` ref mismatches across all 4 cohorts (`302,009 + 71,455 + 13,189 + 161,549` vs `0`); `0` shared donors between `P3C-1A` and `P3C-1B`.

| Cohort | Test | Result & Sample Sizes | Raw $p$ | Holm $p$ | Verdict |
|---|---|---|---|---|---|
| **`P3C-1A` `Wang 2023` Normal Small Intestine** (`57` APOBEC+ Normal crypts / `21` donors, `9,967` `TCW`) | `H1a` (`C>G vs C>A`) | `K_inf=21 (K_eff=6.97, 14/21>0)`, $\hat\gamma=+0.4152\pm0.1102$ (`CI [+0.1853,+0.6451]`, MC `p=0.004498`; `C>G:C>A=1.3:1` -> `SBS18` `C>A`) | `6.058e-4` | **`0.001212`** | **PASS** |
| | `H1b` (`C>A vs C>T <0.25`) | `K_inf=21 (K_eff=7.12)`, $\hat\gamma=+0.3895\pm0.1143$ (`SBS18` `C>A` contamination disclosed upfront) | `0.8818` | `0.8818` | FAIL |
| | `H2a` (`RC_odd\|even`) | `T = 18.64` (`df=3`, unclustered model $\chi^2_3$, `42` strata) | `3.243e-4` | **`9.729e-4`** | **PASS** |
| | `H2b` (`off\|diag`) | `T = 45.67` (`df=6`, unclustered model $\chi^2_6$) | `3.452e-8` | **`1.381e-7`** | **PASS** |
| **`P3C-1B` `Lawson 2020` Normal Bladder WGS** (`17` WGS [`SBS2+13 >= 50` post-count] / `10` donors, `7,656` `TCW`; `579 WES` excl.) | `H1a` (`C>G vs C>A`) | `K_inf=10 (K_eff=4.37, 6/10>0)`, $\hat\gamma=+0.5334\pm0.1735$ (`CI [+0.1409,+0.9258]`, exact $2^{10}$ **`p=0.06445`**) | `0.006628` | **`0.01326`** | **PASS** *(fragile)* |
| | `H1b` (`C>A vs C>T <0.25`) | `K_inf=10 (K_eff=4.50)`, $\hat\gamma=+0.1413\pm0.1870$ (`CI [-0.2817,+0.5643]`, underpowered `K=10`) | `0.2877` | `0.2877` | FAIL |
| | `H2a` (`RC_odd\|even`) | `T = 27.24` (`df=3`, unclustered model $\chi^2_3$, `20` strata) | `5.236e-6` | **`1.571e-5`** | **PASS** |
| | `H2b` (`off\|diag`) | `T = 36.96` (`df=6`, unclustered model $\chi^2_6$) | `1.796e-6` | **`7.184e-6`** | **PASS** |
| **`P3C-2A` `Abascal 2021` NanoSeq** (`67` samples / `37` donors [`K_eff=17.15`], `10,597` pass SNVs; **0 / 4 PASS**) | `H4a` `(-5,-4)` | `T_3_sand = 8.76` (`p = 0.03259, Holm = 0.1304`; `T9_sand = 19.15, p = 0.02391`; `RC-even 21.50 > 12.03`) | `0.03259` | `0.1304` | FAIL |
| | `H4b` `(-5,-3)` | `T9_sand = 5.51` (`RC-even 6.66 > RC-odd 3.53`) | `0.7882` | `1.0` | FAIL |
| | `H5a` `VCN C>G vs C>T` | `Z_sand = +0.75` (`n_b = 530`, underpowered `N`) | `0.4511` | `1.0` | FAIL |
| | `H5b` `VCN C>A vs C>T` | `Z_sand = -0.67` (`n_b = 1,052`) | `0.5009` | `1.0` | FAIL |
| **`P3C-2B` `Moore 2021` Pan-Body excl. `Small intestine`** (`508` biopsies / `14` donors / `16` organs; **`89.5%` raw calls from 3 donors [`K_eff = 2.77`] shared with `Wang 2023`**; `111,683` pass SNVs) | `H4a` `(-5,-4)` | `T_3_sand = 6.05` (`T9_sand = 17.61, p = 0.03998`; `RC-even 11.31 > RC-odd 8.57`) | `0.1091` | `0.1091` | FAIL |
| | `H4b` `(-5,-3)` | `T9_sand = 33.23` (`RC-even 27.64 > RC-odd 9.72`, `T3=12.83`) | `1.22e-4` | **`4.88e-4`** | **PASS** |
| | `H5a` `VCN C>G vs C>T` | `Z_sand = +3.10` ($\hat\alpha=+0.2204\pm0.0712$, `21,974` blk) | `0.001964` | **`0.005892`** | **PASS** |
| | `H5b` `VCN C>A vs C>T` | `Z_sand = +3.02` ($\hat\alpha=+0.1513\pm0.0501$, `25,522` blk) | `0.002528` | **`0.005892`** | **PASS** |

*Key `P3-C` secondary endpoints:* Direct `TCW C>G vs C>T` hits **`+0.8593±0.1031 (p=3.098e-8, 20/21>0)`** in `P3C-1A` (`Bio-NNLS +0.9493±0.1675`), **`+0.7446±0.0972 (p=1.561e-5, 9/10>0)`** in `P3C-1B` (`Bio-NNLS +0.8044±0.1036`), and **`+0.8021±0.0686 (p=5.31e-13, 29/31>0)`** pooled (`RFD_H3 lag/lead = 1.757×`); `Moore Internal_NonUV_Somatic` (`95,947` SNVs) retains `H4b (33.25)`, `H5a (+2.76)`, `H5b (+2.42)`, and pooled `TV vs CT (+3.09)`.

### 4.4 Track `P3-E` (Option A) — Causal Yeast Genetics & Human B-Cell AID Cohort (**5 / 10 PASS**)
Zero reference mismatches across all 3 cohorts (`100,055/100,055` `Puzon`, `7,399/7,399` `Taylor`, `360,403/360,403` `Machado`).

| Family / Cohort | Test | Key Statistic & Effect | Raw $p$ | Holm $p$ | Verdict |
|---|---|---|---|---|---|
| **`P3E-1` `Puzon 2026` Yeast** (`sacCer3`, `mph1Δ`/`WT`/`ung1Δ`) | `E1a` `mph1Δ TCN C>G vs C>T` | `29` clones (`K_eff=25.80, 24/29>0`), $\hat\gamma=+0.2452\pm0.0646$ (`t_28=3.799`, MC `p=4.998e-4`; reduced vs human `+0.65..+0.93`) | `3.594e-4` | **`0.001078`** | **PASS** |
| | `E1b` `mph1Δ TCN C>G vs C>A` | `29` clones (`K_eff=23.62, 17/29>0`), $\hat\gamma=+0.8099\pm0.3370$ (`t_28=2.403`, MC `p=0.01749`; weakest pass in family) | `0.01155` | **`0.01155`** | **PASS** |
| | `E1c` `T_cond(RC_odd\|even)` | `T = 28.58` (`116` strata, `12,626` vs `8,711`, unclustered model $\chi^2_3$) | `2.75e-6` | **`1.375e-5`** | **PASS** |
| | `E1d` `T_cond(off\|diag)` | `T = 30.33` (`df=6`, unclustered model $\chi^2_6$) | `3.404e-5` | **`1.362e-4`** | **PASS** |
| | `E1e` `mph1Δ C>G vs ung1Δ C>T` | `46` clones (`52,847` vs `8,107`), $\hat\gamma=+0.1577\pm0.0598$ (`t_45=2.638`, `T_odd=35.85`) | `0.005708` | **`0.01142`** | **PASS** |
| **`P3E-2` `Taylor 2013` Yeast** (`sacCer3`) | `E2a` `AID* + A3G* C>G vs C>T` | `81` clones (`1,233` vs `322`), $\hat\gamma=-0.1395\pm0.3650$ (CI `[-0.87,+0.59]`, `T_odd=0.07, p=0.9953`) | `0.6483` | `1.0` | FAIL *(not detected)* |
| | `E2b` `AID* C>G vs C>T` | `40` clones (`801` vs `217`), $\hat\gamma=-0.1275\pm0.5656$ (CI `[-1.27,+1.02]`, `T_odd=0.75, p=0.8618`) | `0.5886` | `1.0` | FAIL *(not detected)* |
| **`P3E-3` `Machado 2022` Human B-Cell AID** (`hg19`, `7` donors) | `E3a` `MemB IG WRC C>G vs C>T` | `6` donors (`172` vs `94`), $\hat\gamma=+0.4723\pm2.2954$ (CI `[-5.43,+6.37]`, `T_odd=2.03, p=0.5652`) | `0.4225` | `1.0` | FAIL *(not detected)* |
| | `E3b` `MemB GW WRC C>G vs C>A` | `3,408` blk (`2,439` vs `1,229`), `Z_sand = -0.98` ($\hat\gamma=-0.1709\pm0.1741$) | `0.8369` | `1.0` | FAIL *(not detected)* |
| | `E3c` `MemB vs Non-AID WRC dd` | `7` donors (`[40900, 6544, 5090, 1234]`), $\hat\gamma_{\text{dd}}=-0.1415\pm0.1402$ (CI `[-0.48,+0.20]`, `T_odd=5.48`) | `0.824` | `1.0` | FAIL *(not detected)* |

*Cohort context within `P3E-2` & `P3E-3` (`A4-S1`):* `E2`/`E3` nulls are **not detected and inconclusive at this `N`** (`Taylor` `A3A+A3B` fails on primary $\hat\gamma=+0.5544\pm1.162, p=0.318$, hitting only unclustered `T_cond(RC_odd|even) = 14.24`; `Machado` `Non-AID VCN` tests a separate endogenous hypothesis on marginal `b_odd` [`Z = +2.61 / +8.82`] and post-hoc conditional `b_odd | RC_even6` [`Z = +2.785 / +7.927`] in `results/p3_posthoc_audit4_repro.json`).

---

## 5. Complete Forensic Disclosures & Post-Hoc Verification Artifact (`scripts/p3_posthoc_audit4_repro.py`)

Before and during `AUDIT 4`, every Phase 1 & Phase 3 script, pre-registration, JSON, and log was forensically checked, and all post-hoc verification calculations were committed in [`scripts/p3_posthoc_audit4_repro.py`](../../scripts/p3_posthoc_audit4_repro.py) -> [`results/p3_posthoc_audit4_repro.json`](../../results/p3_posthoc_audit4_repro.json) (`allow_nan=False`, non-confirmatory). **Zero** critical bugs affect any primary confirmatory decision (`43/43` primary tests intact; `min h_k >= 8.42e-5` on all primary `CR1` clusters). We disclose **all 10 findings** explicitly:

1. **`P3-B` Streaming Refactor (`2f88b66`) + `v1` Minus-Strand Bug (`ric = (rb == "G")`) Archived Untouched (`9a8d849` -> `83c926b`):** `v1` failed `H3_constitutive` (`0.992×` `lag/lead` ratio), leading to diagnosing L627 `ric = (rb == "G")` instead of `ric = False`. `v1` outputs remain archived untouched (`4/5 PASS`, initial `26/43`); **`v2_strandfix` (`83c926b`) is a post-unblinding corrected rerun** (`5/5 PASS`, `lag/lead = 1.952×`, `27/43`). Zero similar bugs exist in `P3-A`, `P3-C`, or `P3-E`.
2. **`P3-C` Pre-Execution QC Protocol Change (Before `36bae39`, Zero Flanks Touched):** Unpenalized 67-sig NNLS dropped `166/286` normal gut crypts into flat artifact sigs and left `P(SBS13) >= 0.70` `C>A = 6` (`K_inf = 1`). Before inspecting any flank base or locking `splits/P3C_NORMAL_TISSUE_PREREG.md` (`36bae39`), `P3-C` was specified cleanly on `TCW` inside author-labeled `APOBEC_positive` crypts (`Wang`) and `Bio-NNLS` `SBS2+SBS13 >= 50` WGS (`Lawson`, threshold set after cohort counts were seen), with `SBS18 C>A` dilution on `P3C-1A H1b` disclosed upfront.
3. **`P3-E` Pre-Execution Parser Crash Patch (`64d54c1` -> `bc8e8b0`):** Initial `--confirm-prereg` at `64d54c1` logged `[P3E-1 Puzon] Complete (pass=5/5)` before crashing with `StopIteration` in `run_p3e_2_taylor` because Sheet A has a blank column A (`Genotype` in col B). Zero JSON was written and zero `P3E-2`/`P3E-3` computations ran. Patch `bc8e8b0` changed only XLSX column-header indexing before re-running cleanly.
4. **Log Tracking (`git add -f`):** `p3c_normal_tissue_confirmatory.log` and `p3e_causal_yeast_aid_confirmatory.log` have `ctime = mtime` to the nanosecond with their original JSONs and were committed at `f609ae3`.
5. **`cr1_cluster_1df` Numerical-Dust Admission (`src/weft_repair/inference.py` L55 `mask = h_arr > 0.0` -> Hardened Post-`AUDIT 4`):** Unpatched `h_arr > 0.0` admitted degenerate clusters with floating-point dust. **Zero primary tests** were affected (`p3_posthoc_audit4_repro.json`: `P3C-1A H1a min_h=8.42e-5`, `P3C-1B H1a min_h=0.1633`, `P3E-1 E1a min_h=1.0947`, `E1b min_h=0.02833`; `P3-B` `48/48` & `46/46` `per_donor_gamma` finite), while all of these secondary / diagnostic fields were dust-corrupted or near-degenerate (`A4-S8`):
   - `P3-A` `proband_cluster_cr1.h5a` (`K_eff = 2.87e-14`) & `.h5b` (`K_eff = 5.04e-14, gamma_hat = 1.59e12`) -> **`proband_cluster_cr1` is not evaluable**.
   - `P3-B` `secondary.ytca_vs_rtca.{YTCA_H1a,RTCA_H1a}.per_donor_gamma`: dust donors `18844`, `37862`, `31369` (`±1e6..1e16`; `37862` in both `YTCA_H1a` & `RTCA_H1a`).
   - `P3-C` `P3C-2A NanoSeq donor_cluster_cr1.{h5a,h5b,tv_vs_ct}` (`h5a K_eff=1.0, gamma=19.60`; `h5b K_eff=1.0`; `tv_vs_ct K_eff=1.05, gamma=19.1`) -> **`donor_cluster_cr1` in the locked run is not evaluable**; plus `P3C-1A secondary_bio_nnls_p070.ytca_vs_rtca` (`K_eff=1.0–1.27`) and `NanoSeq exploratory_tcw_apobec.ytca_vs_rtca` (`K_eff=1.0–1.1`).
   - `P3-E` `secondary`: `WT_TCN_CG_vs_CA` (`K_eff=0.0, gamma=-1.52e14`), `mph1_VCN_CG_vs_CA` (`K_eff=0.0, gamma=-8.88e12`), and `mph1_VCN_CG_vs_CT` (`K_inf=22, K_eff=1.52, gamma=-4.82`).
   - *Action taken (`A4` Dust-Floor Permission):* Patched `src/weft_repair/inference.py` with relative (`h_k > 1e-12 * max(h)`) + IEEE-754 (`h_k > 1e-14`) floors + `test_cr1_cluster_1df_relative_dust_floor` without touching any committed `results/p3*.json`, and recorded post-hoc cross-autosome `NanoSeq donor_cr1` (`h5a p_2s=0.0627`, `h5b p_2s=0.3556`, `tv_vs_ct p_2s=0.1079`) in `results/p3_posthoc_audit4_repro.json`.
6. **Per-Chromosome Secondary `CR1` Split, `p1_hat = 0` One-Sided Stratum Leak, & Bare `Infinity` JSON:**
   - Secondary cluster `CR1` in `P3-A` (`proband × chrom × tri`) and `P3-C` (`donor × chrom × tri`) scored inside `add_chromosome` rather than summing across chromosomes first, magnifying the dust collapse above. Committed `p3a_germline_dnm_hgdp_confirmatory.json` also contains 9 bare `Infinity` tokens from sparse `CEPH` secondary checks.
   - Where `n0s == 0, n1s > 0` in an `H5`/sandwich stratum, leaving `p1_hat[si] = 0.0` leaks `+n1s` into `U_blk`. `H4` (2:1 matched) has zero leaks; `p3_posthoc_audit4_repro.json` shows `P3E-3 E3b` (`7` one-sided `y=1` or `y=0` strata) shifts minimally when fixed (`Z_sand = -0.9816 -> -0.9895`, null unchanged; `Machado Non-AID VCN` `Z = +2.785 / +7.927` unaffected).
7. **Secondary `YTCA` / `RTCA` Omitted `+1 == A` Filter in `P3-B` & `P3-C` (Actually `YTCN`/`RTCN` and `YTCW`/`RTCW`):** `p3b` L955–957 and `p3c` L611–614 omitted `& (arr20[:, OFF_IDX_20[1]] == 0)`. Re-labeled to `YTCN`/`RTCN` and `YTCW`/`RTCW` in `STATUS.md` and `LAB_NOTEBOOK.md`. Committed post-hoc true `YTCA vs RTCA` (`results/p3_posthoc_audit4_repro.json`): on `P3C-1B` (`Lawson 2020`), `YTCA` (`+1.0481±0.1769`) vs `RTCA` (`+0.5529±0.2688`) yields `dd Z = +1.60, p = 0.1097` (NOT `< 0.05`); on `P3C-1A`, `dd Z = +0.93, p = 0.3549`. *(Note: `P3-E` L1035–1038 includes `+1 == A` cleanly.)*
8. **`P3-C` Donor Concentration (`A4-S2`) & Cross-Cohort Donor Overlap:** `P3C-1A` (`Wang 2023`) and `P3C-1B` (`Lawson 2020`) have `0` overlapping donors. However, `results/p3_posthoc_audit4_repro.json` confirms `P3C-2B` (`Moore 2021` excl. `Small intestine`, `508` samples / `14` donors / `394,843` raw calls) derives **`89.49%` of raw calls from 3 donors** (`PD28690` `54.36%`, `PD42565/PD43851` `20.34%`, `PD43850` `14.79%`; inverse-Herfindahl **`K_eff = 2.774`**) — the **exact same 3 donors shared with `Wang 2023` (`P3C-1A`)** (plus `2` shared between `Wang` and `Abascal`: `PD34200`, `PD37449`; note `Abascal` is well spread across `37` donors with `K_eff = 17.15`). Thus `P3C-2B` is **not donor-independent of `P3C-1A`**, and residual germline leakage in a 3-donor somatic call set cannot be excluded as a contributor to `H5a`/`H5b`.
9. **`P3E-1` Stage-2 `UNG1` Nuance, `E1e` Jackknife, & Duplicate Key:** Corrected `STATUS.md` / `LAB_NOTEBOOK.md` wording: citing `p_1s_pos = 0.933` on `mph1Δ C>T vs ung1Δ C>T` (`-0.0530±0.0347`, CI `[-0.1229,+0.0169]`) used the wrong one-sided tail (`p_2s = 0.134`, `p_1s_neg = 0.067` cannot exclude a `~-0.096` depletion). Rather, **`E1b` (`C>G vs C>A`: `+0.8099±0.3370`) is consistent with `(+2,+3)` acting downstream of uracil excision** while `E1e` (`+0.1577±0.0598`) and the non-significant `C>T` shifts align with post-UNG1 bypass. Separate two-sample vs pooled jackknife for `E1e` agrees (`results/p3_posthoc_audit4_repro.json`: `df_WS = 31.71, p_1s = 6.112e-3` vs `5.708e-3`). Backwards-signed duplicate `mph1_TCN_CA_vs_CT_h1b` (`+0.309`) sits alongside `mph1_TCN_CA_vs_CT_correct_dir` (`-0.309, p_upper = 0.0204`).
10. **`P3E-3` `Machado 2022` `Non-AID VCN` Marginal vs Conditional `b_odd` & Minor Details:** `NonAID_Controls_pos_ctrl_VCN_b_odd` evaluated marginal `b_odd` (`Z = +2.61` / `+8.82`) rather than `b_odd | RC_even6`; committed post-hoc conditional re-evaluation (`results/p3_posthoc_audit4_repro.json`) confirms **`H5a Z = +2.785 (p_2s = 5.360e-3)`** and **`H5b Z = +7.927 (p_2s = 2.242e-15)`**. Also note `CB001` has `0` `Memory B` colonies (`E3a` `6` donors, `E3c` `7` donors), `Treg` is excluded from `NON_AID_TYPES`, and `P3-B` JSON key `T9_informative_pooled` stores 1-df `T_1df_model`.

---

## 6. Approved Claim-Discipline Boundaries (`T03-S32` Extension for Manuscript Phase 2 — `A4-S1`–`A4-S11`)

| Track | Validated Claims Allowed in Manuscript | Strictly Excluded / Bounded Claims |
|---|---|---|
| **`P3-A`** | Endogenous `H4a`, `H4b`, `H5a`, `H5b` replicate in selection-free human trio DNMs (`deCODE 2025` 4/4 PASS) and in `929` independent individuals on an unused chromosome (`HGDP chr21` 4/4 PASS, anchored biologically by `AC == 1` singletons; `REF->ALT` not ancestral-polarised), with shared maternal/paternal DNM polarity (`dd` null). | Do NOT promote `CEPH 2019` alone (`0/4` primary) as an independent replication (cite only as directionally concordant secondary `TV vs CT +2.88` due to 22× smaller `N`), and mark `proband_cluster_cr1` as **"not evaluable"**. |
| **`P3-B v2`** | On unburned `POG570` (`199` donors), in a **post-unblinding corrected rerun** (`v2_strandfix` `5/5 PASS`; report alongside initial `v1` `4/5` -> `26/43` across Phase 3), `H1a` (`+0.6529`), `H1b` (`+0.0630 < 0.25`), unclustered `H2a`/`H2b`, and constitutive multi-lineage OK-Seq RFD `H3` (`lag/lead = 1.952×`, `|\Delta\gamma| < 0.30` bounded across 4 lineages) all replicate `5/5`. | Do NOT describe `v2` as a one-shot pre-registered run; exclude `v1` (`ric` bug) from effect sizes; label L955–957 stratified sensitivity as `YTCN`/`RTCN`; exclude dust donor scalars (`37862`, `18844`, `31369`) in `per_donor_gamma`. |
| **`P3-C`** | `(+2,+3)` `RC-odd` APOBEC (`P3C-1A`/`1B`: direct `C>G vs C>T`, unclustered `H2a`/`H2b`) and endogenous `VCN` (`P3C-2B`: `H4b`, `H5a`, `H5b`, incl. `Internal_NonUV_Somatic`) operate in histologically normal epithelia, subject to the concentration/leakage caveats at right. | Disclose `H1b` fails (`P3C-1A` `1.3:1` `C>G:C>A` `SBS18` dilution — rest interpretation on `Bio-NNLS` & direct `C>G vs C>T`; `P3C-1B H1a` `K_inf=10, K_eff=4.37` & always cite sign-flip `p = 0.06445`), disclose `P3C-2B` is `89.5%` (`K_eff=2.77`) from 3 donors shared with `Wang 2023` (not donor-independent; residual germline leakage not excluded), lead `NanoSeq` with `0/4` & `T_3` (`p = 0.03259, Holm = 0.1304`) with `donor_cluster_cr1` `"not evaluable"`, and drop `Lawson YTCA > RTCA dd p = 0.0441` (`true dd p = 0.1097`). |
| **`P3-E`** | Frozen human `DEV b_23` shows **directional cross-kingdom transfer at reduced magnitude** to yeast `mph1Δ TCN` (`5/5 PASS`: `E1a` `+0.245`, `E1e` `mph1Δ C>G` vs `ung1Δ C>T` `+0.158`, unclustered `E1c`/`E1d`), **consistent with** (`E1b`) action downstream of uracil excision; yeast `AID*`/`A3G*` (`0/2`) and human `Memory B` `AID WRC` (`0/3`) are **not detected and inconclusive at this `N`**. | Do NOT claim a `"specificity boundary"`, evidence of absence for `AID`/`A3G`, or `"proving"` post-UNG1 action; note `WT` alone (`p = 0.123`) & `mph1Δ YTCA/RTCA` (`p = 0.106/0.453`) are non-significant, exclude dust-corrupted `WT_TCN_CG_vs_CA` / `mph1_VCN_*`, and label `Machado Non-AID VCN` as separate endogenous `b_odd` (`conditional` `+2.785 / +7.927` in `p3_posthoc_audit4_repro.json`). |

---

## 7. Independent Verification Commands & Copy-Paste Prompt for Claude Fable (`AUDIT 4`)

```bash
cd /home/oliver/code/weft-repair
/home/oliver/micromamba/envs/chimera/bin/weft-repair-verify
/home/oliver/micromamba/envs/chimera/bin/python scripts/verify_phase3_parity.py
/home/oliver/micromamba/envs/chimera/bin/python -m unittest discover -s tests -v
diff -u scripts/weft_phys.py src/weft_repair/phys.py
git diff --stat 44f8b08 HEAD -- scripts/v* results/v*
```

```text
Please perform AUDIT 4 (read-only statistical, provenance & claim-discipline audit of Phase 1 + Phase 3) for `weft-repair`.
Read `docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_4_PHASE3.md`, `STATUS.md`, `LAB_NOTEBOOK.md` (Entries 009-012), `splits/P3*.md`, and `scripts/verify_phase3_parity.py`.
Verify:
1. Frozen `AUDIT 1-3` scripts/templates/results (`v03`, `v04`, `weft_phys.py`, `v01`, `results/v*`) are 100% untouched since promotion commit `44f8b08`, and `diff -u scripts/weft_phys.py src/weft_repair/phys.py` is empty.
2. Git pre-registration provenance (`git show <prereg_commit>:scripts/p3*.py` SHA256s match disk and `results/p3*.json["script_sha256"]`), `0.000s` JSON/log mtime parity, and all 32 locked input SHA256s on disk (`scripts/verify_phase3_parity.py`).
3. Recompute Holm-Bonferroni FWER decisions across all 11 families (43 primary tests -> 27/43 PASS) from raw p-values in `results/p3*.json` and audit code integrity of `p3a`, `p3b (v2_strandfix)`, `p3c`, `p3e`, and `src/weft_repair/inference.py`.
4. Review all 10 forensic disclosures in §5 and the proposed §6 claim-discipline rules (including permission to apply the `h_arr > 1e-12` dust floor to `src/weft_repair/inference.py` after AUDIT 4).
Render your AUDIT 4 verdict (GO / CONDITIONAL GO / NO-GO to advance to Phase 2 / Mode C M1-M7) plus any `[BLOCKING]` or `[WORDING]` steers.
```
