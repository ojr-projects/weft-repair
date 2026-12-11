# `WEFT` / `WEFT-Repair`

**Fast anchored $4^k$ interaction scanning and symmetry-decomposed higher-order sequence epistasis across somatic cancer, normal tissue, yeast, and germline genomes.**

This unified flagship repository integrates the fast Rust **`weft`** interaction scanner with the pre-registered **`WEFT-Repair`** (`AUDIT 1–4`) and **`WEFT-PolBar`** (`AUDIT 1–3`) software and confirmatory archives as one self-contained release.

---

## 1. Evidence-Tier Architecture & Cohort Provenance

To preserve strict statistical transparency, results across this repository are partitioned into **three demarcated evidence tiers**:

1. **Stage 0 — Exploratory & External-Replication Somatic Prologue (`weft_v1_discovery/`, `rust/`, `splits/pcawg_v1/`):**  
   Surgical import of `WEFT v1.0.0` Track 1 somatic discovery scans (exploratory + held-out external WGS replication; *not* frozen under `AUDIT 1–4` pre-registration). Establishes empirical FWER null calibration, `PCAWG` (`244/275` order-2, `12/12` order-3) and zero-overlap `nonPCAWG` WGS replication (`252/275` = `91.6%`, median 16-cell `LOR` correlation `r = 0.9201`), the zero-hit `SBS1 vs SBS5_C` WGS negative-control floor, APOBEC3A `(-4,+2)` hairpin stem-length titration (`1.00× → 3.80×/3.96×`), `(-4,-3,+2)` 3-way loop-closure gating, hairpin-independent `SBS2 vs SBS13` `(+2,+3)` discovery, and the `POLE` (`SBS10a`) `+2..+6` 3'-downstream epistasis asymmetry motivating `polbar/`.
2. **Stage 1 & Phase 3 — Pre-Registered `WEFT-Repair` (`src/weft_repair/`, `scripts/`, `results/`, `AUDIT 1–4`):**  
   Symmetry-decomposed 9-df 2-body epistasis ($V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$) separating duplex-symmetric **`RC-even`** (6 df, incl. 3-df B-DNA `ΔG`/`Roll`/`Twist`) from strand-asymmetric **`RC-odd`** (3 df) and **`off`** (6 df): **`27 / 27`** pre-registered confirmatory decisions across `DEV → VAL_DEV → VAULT_FINAL` ([`docs/audit/AUDIT_LOG_TRACK03_ARCHIVE.md`](docs/audit/AUDIT_LOG_TRACK03_ARCHIVE.md)) plus **Phase 3 (`P3A`–`P3E`)** spanning trio DNMs, normal epithelium, and causal yeast genetics ([`docs/audit/AUDIT_LOG_AUDIT_4_PHASE3.md`](docs/audit/AUDIT_LOG_AUDIT_4_PHASE3.md)).
3. **Stage 2 — Pre-Registered `WEFT-PolBar` (`polbar/`, `AUDIT 1–3` VERIFIED):**  
   Bilateral polarity & anti-mixture confirmatory decomposition (`H1a 6/7`, `H1b 3/3` runtime-calibrated mixture-oracle rejection, `H1c 5/5`, `H2 4/4`, `H4 5/5` on `VAULT_FINAL`) imported verbatim from `11_weft_polbar` ([`polbar/PRE_MERGE_DETAILS.md`](polbar/PRE_MERGE_DETAILS.md), [`docs/audit/AUDIT_LOG_TRACK11_ARCHIVE.md`](docs/audit/AUDIT_LOG_TRACK11_ARCHIVE.md)).  
   *Shared-Cohort Non-Independence Disclosure (`PRE_MERGE_DETAILS.md`):* `WEFT-Repair` and `WEFT-PolBar` both evaluate `PCAWG` (`VAL_DEV`), `nonPCAWG` WGS (`VAULT_FINAL`), and `1000G chr18/chr20` cohorts and must not be double-counted as independent cohort sets when citing both confirmatory arms.

---

## 2. Core Methodological Primitive (`scripts/weft_phys.py` & `rust/`)

- **Fast Anchored $4^k$ IPF Scanner (`rust/` + `python/weft_cli.py`):** Exact iterative proportional fitting (Amari $G^2$), stratified $S \times 2 \times 2 \times 4^k$ `dd` contrast engine (eliminating Simpson pooling bias), continuous Fisher-score auditing, and Westfall–Young permutation + GPD tail FWER estimation in Rust (`< 0.5 s` typical scan).
- **Exact Orthogonal Symmetry Subspaces (`scripts/weft_phys.py` / `src/weft_repair/phys.py`):**
  - **`RC-even` (6 df) & 3-df B-DNA Mechanics (`ΔG`, `Roll`, `Twist`):** Duplex-symmetric base-step energetics and helical geometry (algebraically orthogonal to `RC-odd` to `< 6.9e-16`), capturing germline `(-5,-4)` and `(-5,-3)` flanks.
  - **`RC-odd` (3 df) & `off` (6 df):** 3′-directional strand-asymmetric epistatic coupling orthogonal to symmetric duplex energetics, capturing post-lesion synthesis/repair asymmetries (`SBS13 C>G` vs `SBS13 C>A` / `SBS2 C>T` at `(+2,+3)` and germline `VCN` transversions vs transitions).

---

## 3. Confirmed Results Summary

### `WEFT-Repair` Three-Split Core (**27 / 27 PASS**, Scoped Under `T03-S32`)

All 9 primary hypotheses were pre-registered before unsealing `VAL_DEV` and `VAULT_FINAL`, using Holm-Bonferroni family-wise $\alpha = 0.05$ within each family (Family 1: 5 somatic tests; Family 2: 4 germline tests). `VAULT_FINAL` is **burned** after its single one-shot execution.

#### Family 1 — Somatic APOBEC (`PCAWG disc` → `PCAWG val` → `nonPCAWG` WGS `hg19`)

| Test | Contrast & Inference | `DEV` (`PCAWG disc`, 91 donors) | `VAL_DEV` (`PCAWG val`, 81 donors) | **`VAULT_FINAL` (`nonPCAWG` WGS, 307 samples)** | `VAULT_FINAL` Holm `p` |
|---|---|---|---|---|---|
| **H1a** | `SBS13 C>G vs SBS13 C>A` `(+2,+3)`, frozen `b_23`, CR1+$t$ | `K_inf=14` donors, $\hat\gamma=+0.9259\pm0.0729$ | `K_inf=12` donors (`K_eff=3.40`, `11/12 >0`, exact `p=4.883e-4`), $\hat\gamma=+0.8242\pm0.0639$ | **`K_inf=78` samples (`K_eff=19.18`, `71/78 >0`), $\hat\gamma=+0.6375\pm0.0278$ (`CI [+0.5823, +0.6928]`), MC sign-flip `p <= 4.998e-4` (`B=2000` floor), `t_77=22.971`** | **`5.058e-36`** |
| **H1b** | `SBS13 C>A vs SBS2 C>T` `(+2,+3)`, one-sided $\gamma < +0.25$ | `K_inf=14` donors, $\hat\gamma=-0.1027\pm0.0736$ | `K_inf=12` donors, $\hat\gamma=-0.0055\pm0.0638$ | **`K_inf=77` samples (`K_eff=18.32`), $\hat\gamma=+0.1052\pm0.0259$ (`CI [+0.0536, +0.1567]`)** — strictly $\gamma < +0.25$ with a small detectably positive component on `nonPCAWG` | **`1.681e-7`** |
| **H2a** | `SBS13 vs SBS2` `(+2,+3)` `T_cond(RC_odd_3df \| RC_even_6df)`, **unclustered model $\chi^2_3$** | `T = 253.94` | `T = 307.54` | **`T = 798.25`** | **`4.14e-172`** |
| **H2b** | `SBS13 vs SBS2` `(+2,+3)` `T_cond(off_6df \| diag_3df)`, **unclustered model $\chi^2_6$** | `T = 414.44` | `T = 408.20` | **`T = 1399.65`** | **`1.439e-298`** |
| **H3** | OK-Seq HeLa RFD (fixed `lag_sign = +1`), donor/sample jackknife CR1, TOST $\|\Delta\gamma\| < 0.30$ | $\Delta\gamma=+0.1006\pm0.0921$ | $\Delta\gamma=-0.1407\pm0.0715$ | **`307` samples (`1.54×` lag), $\Delta\gamma=-0.0356\pm0.0366$ (`CI [-0.1074, +0.0361]`, `secondary_2s_p_zero = 0.3301`)** — strictly $\|\Delta\gamma\| < 0.30$ bounded | **`5.046e-13`** |

> **Scope & Magnitude Disclosures (`T03-S32`):**  
> `H1a` direction replicates across all splits while magnitude is split-dependent (`0.93 → 0.82 → 0.64`; lead with `VAULT_FINAL` `+0.64`); `H1b` establishes strictly $\gamma < +0.25$ with a modest positive `nonPCAWG` component (`+0.105`); `nonPCAWG` clusters by **sample** (`307` retained after `149` PCAWG overlaps, `13` `<0.70`, and `114` `SBS43..60 > 5%` exclusions).

#### Family 2 — 1000G 30x Germline (**Same Individuals, Three Independent Chromosomes**: `chr22` → `chr18` → `chr20`)

| Test | Contrast & 50-kb Block Sandwich Statistic | `DEV` (`chr22`) | `VAL_DEV` (`chr18`) | **`VAULT_FINAL` (`chr20`, 785,829 SNVs, 1,225 blocks)** | `VAULT_FINAL` Holm `p` |
|---|---|---|---|---|---|
| **H4a** | `(-5,-4)` 2:1 local GC+tri ctrl, `T_sand(dG+Roll+Twist, 3 df)` & `RC-even > RC-odd` | `T_3 = 18.49` | `T_3 = 44.26` | **`T_3 = 22.66` (`RC-even 42.18 > RC-odd 7.51`)** | **`4.765e-5`** |
| **H4b** | `(-5,-3)` 2:1 local GC+tri ctrl, `T9_sand` & `RC-even > RC-odd` | `T9 = 55.28` | `T9 = 103.27` | **`T9 = 105.98` (`RC-even 89.67 > RC-odd 26.55`)** | **`3.857e-18`** |
| **H5a** | `VCN C>G vs C>T` `(+2,+3)`, conditional `Z_odd \| RC_even6` | `Z = +6.20` | `Z = +6.72` | **`Z = +7.05`** | **`5.493e-12`** |
| **H5b** | `VCN C>A vs C>T` `(+2,+3)`, conditional `Z_odd \| RC_even6` | `Z = +4.87` | `Z = +8.84` | **`Z = +6.95`** | **`7.488e-12`** |
| *(Sec.)* | `VCN C>G vs C>A` `(+2,+3)` (non-confirmatory) | `+0.67` | `-1.47` (`p=0.1415`) | **`+0.27` (`p = 0.7886`)** — *not significant (no equivalence margin)* | — |

### `WEFT-Repair` Phase 3 (`P3A`–`P3E`, `AUDIT 4` Closed; `27 / 43` Holm-Controlled across 11 Families)
- **`P3-A` (Selection-Free DNMs & HGDP `chr21`, 8/12 PASS):** `deCODE 2025` DNMs (`4/4` PASS: `H4a 34.64`, `H4b 43.30`, `H5a +2.73`, `H5b +4.50`), `HGDP 929 chr21` (`4/4` PASS: `H4a 27.07`, `H4b 59.34`, `H5a +4.34`, `H5b +4.75`), `CEPH 2019` (`0/4` at `N=9,372`, pooled transversions `Z=+2.88`).
- **`P3-B` (`POG570` Metastatic WGS + Multi-Lineage OK-Seq + RNA-seq, 5/5 PASS post-`v2_strandfix`, vs 4/5 initial `v1`):** `199` retained donors (`H1a +0.6529 ± 0.0385`, `p_holm = 1.793e-21`, `H2a 815.86`, `H2b 1211.12`, `H3_constitutive` `1.952×` lag/lead, `Δγ = -0.0496 ± 0.0567`).
- **`P3-C` (Normal Epithelium & Duplex NanoSeq, 9/16 PASS):** `Wang 2023` normal crypts (`3/4`, `H1a +0.4152`), `Lawson 2020` normal urothelium (`3/4`, `H1a +0.5334`, exact sign-flip `p=0.06445`), `Abascal 2021` NanoSeq (`0/4`), `Moore 2021` LCM-WGS (`3/4`, `H4b 33.23`, `H5a +3.10`, `H5b +3.02`, subject to `89.5%` 3-donor concentration `K_eff=2.77` shared with `Wang 2023`).
- **`P3-E` (Causal Yeast Genetics & Human B-Cell AID, 5/10 PASS):** `Puzon 2026` yeast APOBEC (`5/5` PASS: `E1a +0.2452`, `E1b +0.8099`, `E1e +0.1577`, consistent with post-`Ung1` action), while `Taylor 2013` AID (`0/2`) and `Machado 2022` B-cell AID (`0/3`) are inconclusive at their sample sizes. See [`LAB_NOTEBOOK.md`](LAB_NOTEBOOK.md) & [`STATUS.md`](STATUS.md).

### `WEFT-PolBar` Pan-Signature Polarity & Anti-Mixture Archive (`polbar/`, `AUDIT 1–3` VERIFIED)
- **`VAL_DEV` (`PCAWG val` + `1000G chr18`):** `H1a 7/7`, `H1b 3/4`, `H1c 5/5`, `H2 4/4`, `H4 5/5` (`H3` withdrawn post-`VAL_DEV`: `rho = 0.325`, `p_one = 0.1134`).
- **`VAULT_FINAL` (`nonPCAWG` WGS + `1000G chr20`, strictly non-zero mixture oracle `max_expected_R_proj`):** `H1a 6/7 PASS`, **`H1b 3/3 PASS`** (`SBS17b T>G__p23` `obs_R = 1.0473 [1.0205, 1.0767]` vs `0.6825`; `SBS13 C>G__p23` `obs_R = 1.0399 [1.0084, 1.0906]` vs `0.73`; `SBS2 C>T__p23` `obs_R = 0.9577 [0.8339, 1.0454]` vs `0.6514`), `H1c 5/5 PASS`, `H2 4/4 PASS`, `H4 5/5 PASS` (`nestedness_audit` `0` failures across 90 checks).

---

## 4. Frozen Artifacts & Cryptographic Provenance

| Archive Tier | Frozen File | Locked SHA256 |
|---|---|---|
| `WEFT-Repair` `AUDIT 2` | `scripts/v03_val_dev_confirmatory.py` | `1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee` |
| `WEFT-Repair` `AUDIT 3` | `scripts/v04_vault_final_confirmatory.py` | `dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6` |
| `WEFT-Repair` `DEV` template | `results/v01_frozen_dev_sbs2_sbs13_template.json` | `9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe` |
| `WEFT-PolBar` `AUDIT 3` | `polbar/scripts/run_vault_final_audit3.py` | `ffabeea6009ccec27a41d8835a14d9795163336cd028c2a867fcc33e9428f6ce` |
| `WEFT-PolBar` digest manifest | `polbar/results/vault_final_audit3_prerun_digests.txt` | `c3e5dfbf1a6072fbb26991aa5f010c8ed7ba4a9ac34fb4160849506863cdc04f` |

---

## 5. Repository Layout

- `rust/` — Standalone Rust `weft` v1.0.0 CLI (`discrete`, `factorial`, `continuous`) + unit & integration tests (`tests/cli_integration.rs`).
- `python/weft_cli.py` & `examples/run_demo.py` — Thin Python CLI wrapper and `< 1 s` synthetic end-to-end demo across all 3 `weft` modes.
- `src/weft_repair/` — Installable Python symmetry/inference package (`phys.py`, `inference.py`, `paths.py`, `cli.py`).
- `scripts/` & `results/` — `WEFT-Repair` symmetry engine, frozen `v03`/`v04` & `P3A`–`P3E` confirmatory runners/outputs, `p3_posthoc_audit4_repro.*`, and 4 standalone parity verifiers (`verify_vault_final_parity.py`, `verify_audit1_pass2_parity.py`, `verify_phase3_parity.py`, `verify_polbar_archive_parity.py`).
- `polbar/` — Byte-identical frozen `11_weft_polbar` (`WEFT-PolBar`) confirmatory archive (`scripts/`, `results/`, `splits/`, `cache/`, `PRE_MERGE_DETAILS.md`, `LAB_NOTEBOOK_TRACK11_ARCHIVE.md`). Note `polbar/scripts/weft_phys_ref.py` is intentionally kept separate from `scripts/weft_phys.py` to preserve Track 11 SHA256 locks.
- `weft_v1_discovery/` — Stage-0 exploratory somatic discovery & FWER calibration prologue archived from `WEFT v1.0.0` (with `10.3-bp` nucleosome phasing excised; zero splicing, zero ML residual-auditing, zero nucleosome studies).
- `splits/` — Dated pre-registrations (`SPLIT_PROTOCOL.md`, `P3*.md`, and `splits/pcawg_v1/` locked 50/50 PCAWG donor split).
- `docs/audit/` — Complete external audit logs and handoffs across `WEFT-Repair` (`TRACK03`, `AUDIT 4`) and `WEFT-PolBar` (`TRACK11`).
- `tests/` — Unit, algebraic-invariant, inference, germline example, and parity test suite (`20` tests).

---

## 6. Quickstart: Build, Install & Verify

### 1) Build & Test the Rust `weft` CLI + `< 1 s` Demo
```bash
cd rust && cargo test --release && cargo build --release && cd ..
python examples/run_demo.py
```

### 2) Install `weft-repair` (Editable, Offline-Safe) & Run All Verifiers + Unit Tests
```bash
pip install --no-build-isolation --no-deps -e .
python -m unittest discover -s tests -v
weft-repair-verify
python scripts/verify_phase3_parity.py
python scripts/verify_polbar_archive_parity.py
```

### 3) Run the One-Command Germline Projection Example or Post-Hoc Sensitivity Controls
```bash
# Reproduce 1000G chr20 VCN (+2,+3) RC-odd | RC-even6 conditional statistics from any VCF + FASTA:
python examples/run_germline_projection.py --synthetic-demo
python examples/run_germline_projection.py --vcf /path/to/chr20.vcf.gz --fasta /path/to/hg38.fa.gz --chrom chr20

# Post-hoc sensitivity, stratification & marginal/mirror decomposition controls:
python scripts/p3_posthoc_ytca_and_tcr.py --synthetic-demo
python scripts/p3_posthoc_r2_diagnostics.py --synthetic-demo
python scripts/p3_posthoc_r3_stratification.py --synthetic-demo
python scripts/p3_posthoc_r4_marginal_and_mirror.py --synthetic-demo
python scripts/p3_posthoc_r5_headline_validation.py --synthetic-demo
```

Unfrozen `DEV` and exploratory scripts accept optional environment overrides when external reference cohorts live outside the default locations:
- `WEFT_ROOT` *(default: `/home/oliver/code/WEFT`)* — External PCAWG / 1000G / `hg19` reference data root.
- `WEFT_SCRATCH_DIR` *(default: `./scratch`)* — Local Petljak / Zou / OK-Seq dataset directory.
- `WEFT_RADON_SCRIPTS` *(exploratory `v03_exp_radon_apobec_hairpins.py` only)* — Path to `07_weft_radon/scripts`.
