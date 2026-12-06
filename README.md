# `WEFT-Repair`

**Symmetry-decomposed higher-order sequence epistasis separates DNA lesion mechanics from post-lesion repair in somatic cancer and germline genomes.**

> **Promoted from `weft-hillclimb` Track `03_weft_repair`** after clearing external statistical audits `AUDIT 1`, `AUDIT 2`, `VAULT_FINAL` Pre-Unseal Check, and **`AUDIT 3: GO for promotion`** ([`docs/audit/AUDIT_LOG_TRACK03_ARCHIVE.md`](docs/audit/AUDIT_LOG_TRACK03_ARCHIVE.md)).
> **27 / 27** pre-registered confirmatory decisions passed across three disjoint splits (`DEV` 9/9 → `VAL_DEV` 9/9 → `VAULT_FINAL` 9/9), with byte-exact independent auditor reproduction of `VAL_DEV` and `VAULT_FINAL`.

---

## 1. Core Methodological Primitive (`scripts/weft_phys.py`)

`WEFT-Repair` decomposes the 9-df 2-body nucleotide interaction space ($V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$) into **exact orthogonal symmetry subspaces** under reverse-complement (`RC`) and diagonal/off-diagonal exchange, without deep-learning training:

- **`RC-even` (6 df) & 3-df B-DNA Mechanics (`ΔG`, `Roll`, `Twist`):** Duplex-symmetric base-step energetics and helical geometry (algebraically orthogonal to `RC-odd` to `< 6.9e-16`). Captures lesion/duplex-mechanics signals (e.g., germline `(-5,-4)` and `(-5,-3)` flanks).
- **`RC-odd` (3 df) & `off` (6 df):** 3′-directional, strand-asymmetric epistatic coupling orthogonal to symmetric duplex energetics. Captures post-lesion synthesis / repair asymmetries (e.g., APOBEC `SBS13 C>G` vs `SBS13 C>A` / `SBS2 C>T` at `(+2,+3)`, and germline `VCN` transversions vs transitions).

---

## 2. Confirmed Three-Split Results (**27 / 27 PASS**, Scoped Under `T03-S32`)

All 9 primary hypotheses were pre-registered before unsealing `VAL_DEV` and `VAULT_FINAL`, using Holm-Bonferroni family-wise $\alpha = 0.05$ within each family (Family 1: 5 somatic tests; Family 2: 4 germline tests). `VAULT_FINAL` is **burned** after its single one-shot execution.

### Family 1 — Somatic APOBEC (`PCAWG discovery` → `PCAWG validation` → independent `nonPCAWG` WGS `hg19`)

| Test | Contrast & Inference | `DEV` (`PCAWG disc`, 91 donors) | `VAL_DEV` (`PCAWG val`, 81 donors) | **`VAULT_FINAL` (`nonPCAWG` WGS, 307 samples)** | `VAULT_FINAL` Holm `p` |
|---|---|---|---|---|---|
| **H1a** | `SBS13 C>G vs SBS13 C>A` `(+2,+3)`, frozen `b_23`, CR1+$t$ | `K_inf=14` donors, $\hat\gamma=+0.9259\pm0.0729$ | `K_inf=12` donors (`K_eff=3.40`, `11/12 >0`, exact `p=4.883e-4`), $\hat\gamma=+0.8242\pm0.0639$ | **`K_inf=78` samples (`K_eff=19.18`, `71/78 >0`), $\hat\gamma=+0.6375\pm0.0278$ (`CI [+0.5823, +0.6928]`), MC sign-flip `p <= 4.998e-4` (`B=2000` floor), `t_77=22.971`** | **`5.058e-36`** |
| **H1b** | `SBS13 C>A vs SBS2 C>T` `(+2,+3)`, one-sided $\gamma < +0.25$ | `K_inf=14` donors, $\hat\gamma=-0.1027\pm0.0736$ | `K_inf=12` donors, $\hat\gamma=-0.0055\pm0.0638$ | **`K_inf=77` samples (`K_eff=18.32`), $\hat\gamma=+0.1052\pm0.0259$ (`CI [+0.0536, +0.1567]`)** — strictly $\gamma < +0.25$ with a small detectably positive component on `nonPCAWG` | **`1.681e-7`** |
| **H2a** | `SBS13 vs SBS2` `(+2,+3)` `T_cond(RC_odd_3df \| RC_even_6df)`, **unclustered model $\chi^2_3$** | `T = 253.94` | `T = 307.54` | **`T = 798.25`** | **`4.14e-172`** |
| **H2b** | `SBS13 vs SBS2` `(+2,+3)` `T_cond(off_6df \| diag_3df)`, **unclustered model $\chi^2_6$** | `T = 414.44` | `T = 408.20` | **`T = 1399.65`** | **`1.439e-298`** |
| **H3** | OK-Seq HeLa RFD (fixed `lag_sign = +1`), donor/sample jackknife CR1, TOST $\|\Delta\gamma\| < 0.30$ | $\Delta\gamma=+0.1006\pm0.0921$ | $\Delta\gamma=-0.1407\pm0.0715$ | **`307` samples (`1.54×` lag), $\Delta\gamma=-0.0356\pm0.0366$ (`CI [-0.1074, +0.0361]`, `secondary_2s_p_zero = 0.3301`)** — strictly $\|\Delta\gamma\| < 0.30$ bounded | **`5.046e-13`** |

> **Scope & Magnitude Disclosures (`T03-S32`):**
> - `H1a` direction replicates decisively across all three splits, while magnitude is split-dependent (`0.93 → 0.82 → 0.64`; `VAULT_FINAL` CI excludes `DEV`); lead with `VAULT_FINAL` (`+0.64`) for effect size.
> - `H1b` establishes strictly $\gamma(\text{C>A vs C>T}) < +0.25$, with a small detectably positive component on `nonPCAWG` (`+0.105`, CI `[+0.054, +0.157]`).
> - In `nonPCAWG`, the cluster unit is the **sample** (`307` retained samples; `149` PCAWG overlaps, `13` low-accuracy `< 0.70`, and `114` `SBS43..60 > 5%` [conservatively including MMR `SBS44`] excluded; `1,198,399` hg19 ref matches vs `46` mismatches).

### Family 2 — 1000G 30x Germline (**Same Individuals, Three Independent Chromosomes**: `chr22` → `chr18` → `chr20`)

| Test | Contrast & 50-kb Block Sandwich Statistic | `DEV` (`chr22`) | `VAL_DEV` (`chr18`) | **`VAULT_FINAL` (`chr20`, 785,829 SNVs, 1,225 blocks)** | `VAULT_FINAL` Holm `p` |
|---|---|---|---|---|---|
| **H4a** | `(-5,-4)` 2:1 local GC+tri ctrl, `T_sand(dG+Roll+Twist, 3 df)` & `RC-even > RC-odd` | `T_3 = 18.49` | `T_3 = 44.26` | **`T_3 = 22.66` (`RC-even 42.18 > RC-odd 7.51`)** | **`4.765e-5`** |
| **H4b** | `(-5,-3)` 2:1 local GC+tri ctrl, `T9_sand` & `RC-even > RC-odd` | `T9 = 55.28` | `T9 = 103.27` | **`T9 = 105.98` (`RC-even 89.67 > RC-odd 26.55`)** | **`3.857e-18`** |
| **H5a** | `VCN C>G vs C>T` `(+2,+3)`, conditional `Z_odd \| RC_even6` | `Z = +6.20` | `Z = +6.72` | **`Z = +7.05`** | **`5.493e-12`** |
| **H5b** | `VCN C>A vs C>T` `(+2,+3)`, conditional `Z_odd \| RC_even6` | `Z = +4.87` | `Z = +8.84` | **`Z = +6.95`** | **`7.488e-12`** |
| *(Sec.)* | `VCN C>G vs C>A` `(+2,+3)` (non-confirmatory) | `+0.67` | `-1.47` (`p=0.1415`) | **`+0.27` (`p = 0.7886`)** — *not significant (no equivalence margin)* | — |

*(Exploratory `DEV`-only analyses included in `scripts/` — `Petljak 2022` & `Zou 2021` KO clone transfers, somatic `v02b`, and `07_weft_radon` LOO-Radon hairpins — are archived for transparency and are explicitly fenced outside the 9 promoted confirmatory claims.)*

---

## 3. Frozen Artifacts & Cryptographic Provenance

| Artifact | Locked SHA256 |
|---|---|
| `scripts/v03_val_dev_confirmatory.py` | `1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee` |
| `scripts/v04_vault_final_confirmatory.py` | `dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6` |
| `results/v01_frozen_dev_sbs2_sbs13_template.json` | `9e0430e2142707ea6eea415b6133047acf1531fe4a064fb074828a731f58befe` |

Run the standalone parity & SHA verifier:
```bash
python3 scripts/verify_vault_final_parity.py
```

---

## 4. Repository Layout

- `src/weft_repair/` — Installable Python package (`phys.py`, `inference.py`, `paths.py`, `cli.py`).
- `tests/` — Unit, algebraic-invariant, inference, and parity test suite.
- `scripts/` — Core symmetry engine (`weft_phys.py`), frozen confirmatory runners (`v03_val_dev_confirmatory.py`, `v04_vault_final_confirmatory.py`), `DEV` & exploratory KO scripts (`v01_*`, `v02_*`, `v03_exp_*`, `v04_validate_*`), and parity verifiers (`verify_vault_final_parity.py`, `verify_audit1_pass2_parity.py`).
- `results/` — Unedited confirmatory outputs (`v03_val_dev_confirmatory.{json,log}`, `v04_vault_final_confirmatory.{json,log}`), frozen `DEV` template (`v01_frozen_dev_sbs2_sbs13_template.json`), and `DEV`/exploratory JSONs.
- `splits/SPLIT_PROTOCOL.md` — Dated pre-registration, SHA256 locks, and vault seal provenance.
- `docs/audit/` — Complete external audit trail (`HANDOFF_03_WEFT_REPAIR_*.md` + verbatim `AUDIT_LOG_TRACK03_ARCHIVE.md`).
- `docs/track_brief/03_weft_repair.md` — Original track brief.
- `STATUS.md` & `LAB_NOTEBOOK.md` — Full chronological research log (Entries 001–008).
- `scratch/` *(gitignored)* — Local staging directory for external OK-Seq / Petljak / Zou datasets.

---

## 5. Installation, Verification & Environment Overrides

Install the package in editable mode (offline-safe, preserving all frozen confirmatory scripts):
```bash
pip install --no-build-isolation --no-deps -e .
```

Run the unit & parity test suite and CLI verifier:
```bash
python -m unittest discover -s tests -v
weft-repair-verify
```

Unfrozen `DEV` and exploratory scripts accept optional environment overrides when external reference cohorts live outside the default locations:
- `WEFT_ROOT` *(default: `/home/oliver/code/WEFT`)* — External PCAWG / 1000G / `hg19` reference data root.
- `WEFT_SCRATCH_DIR` *(default: `./scratch`)* — Local Petljak / Zou / OK-Seq dataset directory.
- `WEFT_RADON_SCRIPTS` *(exploratory `v03_exp_radon_apobec_hairpins.py` only)* — Path to `07_weft_radon/scripts`.
