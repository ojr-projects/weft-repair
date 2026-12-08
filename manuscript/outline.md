# Manuscript Narrative Outline (`manuscript/outline.md`)

> **Mode C Stage M1 Deliverable** (`docs/MANUSCRIPT_PROTOCOL.md` §2).  
> Unified flagship manuscript integrating:
> - **Stage 0 (`weft_v1_discovery/`, `rust/`, `splits/pcawg_v1/`):** `WEFT v1.0.0` exploratory/external-replication somatic discovery prologue,
> - **Stage 1 & Phase 3 (`src/weft_repair/`, `scripts/`, `results/`):** Pre-registered `WEFT-Repair` (`27/27` core + `27/43` Phase 3 across `11` Holm families, `AUDIT 1–4`),
> - **Stage 2 (`polbar/`):** Pre-registered `WEFT-PolBar` (`AUDIT 1–3` VERIFIED).

---

## Working Title Options
1. **Orthogonal Symmetry Decomposition Resolves Duplex DNA Mechanics from Post-Lesion Repair Epistasis Across Human Tumors, Germline Genomes, and Yeast** *(biological + mathematical lead)*
2. **Symmetry-Decomposed Higher-Order Epistasis Separates Lesion Mechanics from Post-Lesion Repair Under Cryptographic Multi-Split Validation** *(methodological + anti-leakage lead)*

## Abstract Blueprint (~200 words, Normal Scientific Register)
- **Gap:** Standard 96-channel trinucleotide signatures, position-independent order-1 models, and narrow ($\pm 2\text{ bp}$) motif tables miss the majority of long-range ($\pm 15\text{ bp}$) epistatic structure around point mutations, while unstructured multi-position contingency tables conflate duplex DNA physics, single-strand lesion structure, post-lesion repair synthesis, and additive signature mixtures.
- **Innovation:** We introduce an exact anchored $4^k$ log-linear interaction scanner (`weft`) paired with a parameter-free $V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$ symmetry decomposition separating reverse-complement-even (`RC-even`, 6 df, capturing duplex `ΔG`/`Roll`/`Twist` energetics) from reverse-complement-odd (`RC-odd`, 3 df) and off-diagonal (`off`, 6 df) directional epistasis orthogonal to duplex mechanics (`< 6.9e-16`), alongside formal nested additive-mixture falsification.
- **Anti-Leakage Rigor (1–2 crisp sentences):** All primary hypotheses were pre-registered and SHA256-locked prior to single one-shot execution across disjoint held-out validation (`PCAWG` + `1000G chr18`) and sealed vault cohorts (`nonPCAWG` WGS + `1000G chr20`, plus unburned `POG570`, trio DNMs, normal tissues, and causal yeast knockouts).
- **Headline Findings:** Across cancer signatures, out-of-sample `(+2,+3)`/`(-3,-2)` structure generalizes across `6/7` major classes (`WEFT-PolBar`), classifies unseen tumors (`AUC 0.83–0.96` vs `0.49–0.53`), and rejects calibrated additive mixtures primarily in `SBS17b` (`obs_R = 1.047` vs `0.683`) and coupled `SBS13`/`SBS2`. Biophysically, `(-5,-4)`/`(-5,-3)` germline epistasis resides in `RC-even` (`1000G`, `deCODE 2025` DNMs, `HGDP chr21`, `Moore 2021`), whereas `(+2,+3)` `RC-odd` cleanly separates APOBEC `SBS13 C>G` from `SBS13 C>A`/`SBS2 C>T` (`H1a` `VAULT_FINAL` $\hat\gamma = +0.6375$, `p_holm = 5.058e-36`; `POG570` $\hat\gamma = +0.6529$, `p_holm = 1.793e-21`) independently of DNA hairpins and replication-fork directionality (`|Δγ| < 0.30` TOST across all four OK-Seq lineages), replicates in pre-neoplastic crypts/urothelium, and transfers directionally into *S. cerevisiae* `mph1Δ` (`+0.2452`, `5/5`) in a pattern consistent with post-Ung1 abasic bypass.

---

## 1. Introduction (Normal Quantitative Genomics Register — Concise, Zero AI Meta-Talk)
1. **Why Trinucleotide Spectra & Additive Context Models Saturate:** `SBS` signatures and order-1 models (`pmsignature`, `±2 bp` `mutation_motif`) pool distinct physical stages into marginal base frequencies; empirically, long-range ($\pm 15\text{ bp}$) epistatic structure carries diagnostic signatures invisible to additive models.
2. **Three Coupled Confounders in Higher-Order Sequence Tables:**
   - *Symmetry mixing:* Unstructured $4^2$ (`9 df`) tests mix duplex-symmetric B-DNA lesion/insertion mechanics (`(-5,-4)`, `(-5,-3)`) with strand-directional post-lesion synthesis/repair (`(+2,+3)`).
   - *Mixture mimicking:* Pooling two additive (`M2`) processes across heterogeneous trinucleotides or tumors induces spurious marginal pairwise correlations via Simpson's paradox.
   - *Data leakage & post-hoc selection:* Exhaustive $4^k$ multi-offset scans risk adaptive overfitting unless statistical operators are derived out-of-vault and evaluated on frozen, cryptographically locked held-out cohorts.
3. **Unified Contributions:**
   - **Software & Discovery Engine (`rust/` `weft`):** Fast exact $4^k$ Amari-IPF + stratified $S \times 2 \times 2 \times 4^k$ `dd` engine + Westfall–Young/GPD FWER scanner (`< 1 s` per scan).
   - **Exact $V_4$ Symmetry Algebra (`scripts/weft_phys.py` / `src/weft_repair/`):** Parameter-free orthogonal decomposition splitting `RC-even` (6 df incl. SantaLucia $\Delta G^\circ$, Olson `Roll`/`Twist`) from `RC-odd` (3 df).
   - **Pre-Registered Cross-Cohort & Causal Proof:** Strictly demarcated across Stage-0 discovery (`WEFT v1`), pre-registered `WEFT-PolBar` (`AUDIT 1–3`), and pre-registered `WEFT-Repair` (`27/27` core + `27/43` Phase 3 across `11` Holm families).

---

## 2. Results (Clean Biological & Statistical Narrative — Strictly Segregated Evidence Tiers)

> *Note for Drafting (M3):* Keep Results strictly scientific and readable like a standard *Nature Genetics* / *Nature Methods* / *Genome Research* paper. Explicitly distinguish Stage-0 exploratory scans (§2.1) from pre-registered confirmatory cohorts (§§2.2–2.4) and preserve the shared-cohort non-double-counting disclosure (`PRE_MERGE_DETAILS.md`) and all `T03-S32`, `A4-S1..S11`, and `T11-S23..S32` guardrails.

### 2.1 Stage-0 Discovery Prologue: Long-Range Epistasis Beyond Narrow Windows (`weft_v1_discovery/`)
- *Explicit provenance label:* Exploratory discovery + external `nonPCAWG` WGS replication scan (`WEFT v1.0.0`, prior to confirmatory `WEFT-PolBar`/`WEFT-Repair` pre-registration).
- **Null calibration:** Synthetic `E6` sweeps + `19` PCAWG control cohorts (`mean lambda_2 = 0.9931`) + `17` independent-caller `nonPCAWG` WGS cohorts (`0/17` order-1 and `0/17` order-2 FWER, `SBS1 vs SBS5_C` WGS negative control = `0/0` hits).
- **Pan-cancer blind spot of existing models:** Locked 50/50 PCAWG donor split (`1,831` donors: `920` disc / `911` val) confirms `244/275` (`88.7%`) order-2 pairs and `12/12` (`100%`) order-3 triples (`SBS2`, `SBS7a`, `SBS17a`, `SBS17b`); **`244/244` (`100%`) are missed by `pmsignature`** (`0%` recovery) and **`237/244` (`97.1%`) lie outside `mutation_motif` (`±2 bp`)** (`141` are non-adjacent gapped pairs). Cross-cohort replication in zero-overlap `nonPCAWG` WGS achieves **`252/275` (`91.6%`)** (`median 16-cell r = 0.9201`).
- **APOBEC Mechanistic Decoupling + `POLE` Prologue:**
  - Upstream `(-4,+2)` 3-nt hairpin stem titration (`L0 -> L5+`: `1.00× -> 3.80×/3.96×` PCAWG, `3.34×/3.06×` `nonPCAWG`) and 3-way `(-4,-3,+2)` gating (`-3=T` neutral `OR=1.09` at `stem3=0` -> `2.23×/2.36×` at `stem3 >= 3`), absent in `SBS1`/`SBS5_C`.
  - Stratified factorial `dd` (`SBS2 vs SBS13`) proves `(+2,+3)`..`(+6,+7)` divergence persists cleanly on **strictly linear (`stem3=0 & stem4=0`), single-`TCA` DNA** (`r = +0.9467` linear vs hairpin in `nonPCAWG` WGS).
  - `POLE` (`SBS10a vs SBS5_C` WES) uncovers a 5'/3' asymmetry: upstream `-6..-2` is order-1 additive while all `5` epistatic `dd` hits (`(+2,+3)`..`(+5,+6)`) sit 3'-downstream — motivating `WEFT-PolBar`'s pan-signature bilateral `(+2,+3)`/`(-3,-2)` investigation.

### 2.2 Pan-Signature Generalization & Calibrated Anti-Mixture Falsification (`WEFT-PolBar`, `AUDIT 1–3`)
- **Operator & Pre-Registered Pipeline:** Introduce the parameter-free `V_4 = R^3 \otimes R^3` decomposition (`RC-even` 6 df vs `RC-odd` 3 df) and out-of-sample Poisson log-likelihood gain `M3` (additive + pairwise `(+2,+3)`/`(-3,-2)`) over `M2` (additive + pentanucleotide `Opp[32,4,4]`).
- **Shared-cohort disclosure (`PRE_MERGE_DETAILS.md`):** Explicitly note that `WEFT-PolBar` and `WEFT-Repair` (`§2.3`) evaluate the same three dataset splits (`PCAWG DEV/VAL_DEV`, `nonPCAWG VAULT_FINAL`, `1000G chr22/18/20`) under two independent pre-registrations, plus shared COSMIC v3 signature extraction (`T11-S32`), and must not be double-counted as separate cohorts.
- **Pan-Signature & Germline Transfer (`H1a`, `H1c`, `H2`, `H4`):**
  - `H1a`: `6/7` major classes replicate out-of-sample in `VAULT_FINAL` (`SBS17b T>G`, `SBS7a p23/m32`, `SBS13 C>G`, `SBS2 C>T`, `SBS1 C>T`; `90/90` nestedness checks `0` failures).
  - `H1c`: `5/5` single-trinucleotide contexts (`CTT>G`, `TCC>T`, `TCA>G`) replicate out-of-sample (persistence above `M2`, not anti-mixture).
  - `H2`: Frozen `DEV` directional templates classify unseen tumors (`gamma_te` AUC `0.83–0.96`: `0.9593` `SBS17b vs SBS5`, `0.8938` `SBS17b vs SBS40`, `0.8275` `SBS13 vs SBS5`, `0.9194` `SBS7a vs SBS2`) while `M2`-reweighted controls remain at chance (`0.49–0.53`).
  - `H4`: Frozen `PCAWG DEV SBS5` directions transfer out-of-sample across `1000G chr22 -> chr18 -> chr20` (`5/5` `> +5.0` nats; noting `T>G__p23` vs `mixG = -10.81` restricts `H4` strictly to `M3 > M2`).
- **Calibrated Anti-Mixture Falsification (`H1b` — `3/3` PASS) & Honest Triage:**
  - Frame **`H1b` strictly as two independent single-study signals (`T11-S27`, `T11-S32`)**:
    1. *Primary Non-APOBEC Anchor:* **`SBS17b T>G__p23`** (`32` samples dominated by `20` stomach `pfg...T` + `9` oesophagus; `alpha95 = 0.6833`, **`obs_R = 1.0473` CI `[1.0205, 1.0767]` vs `max_exp = 0.6825`**, exceeding all `32` synthetic mixture draws `max_draw = 0.7714`).
    2. *Secondary Coupled APOBEC Signal:* **`SBS13 C>G__p23`** (`57` samples, `90%` breast / `51` `PD...a`; `1.0399 [1.0084, 1.0906]` vs `0.7300`) and strict subset **`SBS2 C>T__p23`** (`25/25` subset of `SBS13`, `0.9577 [0.8339, 1.0454]` vs `0.6514`, CI lower bound `0.8339 < 0.8430` max draw).
  - Preserve **all three `T11-S32` anti-mixture qualifiers**, cite Fable **`E28`/`E29`** floor-aware power and empirical false-pass rates (`2.5–6.5%` / `0.5–1.0%`), and highlight our open failures/withdrawals: **`SBS40 C>A__p23`** withdrawn for adequate-power non-replication (`3/5` folds at `K=203, N=45,222`), **`SBS7a`** purity/diagnostic caveats (`VAL_DEV m32 0.709` non-retention), and **`H3`** withdrawn post-`VAL_DEV` (`rho = 0.621 -> 0.325, p = 0.113`).

### 2.3 Physical Decomposition (`RC-even` Mechanics vs `RC-odd` Repair) Across Germline, Trio DNMs & Four Cancer Cohorts (`WEFT-Repair` `27/27` + `P3-A` + `P3-B`)
- **Two Orthogonal Regimes in Human Germline & Selection-Free Trio DNMs (`1000G` + `P3-A`):**
  - Across `1000G` (`chr22 -> chr18 -> chr20`, **12/12 PASS** across three independent autosomes), `deCODE 2025` trio DNMs (`206,639` SNVs, **4/4 PASS** incl. `mother vs father dd` null & `non-oNCO` replication), and `HGDP 929 chr21` (`310,079` unpolarised `REF->ALT` SNVs incl. `AC == 1` singletons, **4/4 PASS**; plus directional alignment & pooled transversion `Z=+2.88` in underpowered `CEPH 2019` `N=9,372` `0/4`):
  - **Upstream `(-5,-4)` & `(-5,-3)` epistasis is duplex-symmetric `RC-even`** and captured by fixed 3-df B-DNA mechanics (`ΔG`, `Roll`, `Twist`: `1000G chr20 T_3 = 22.66`, `RC-even 42.18 > RC-odd 7.51`; `deCODE T_3 = 34.64`, `RC-even 52.02 > 13.00`; `HGDP T_3 = 27.07`).
  - **Downstream `(+2,+3)` `VCN` transition-vs-transversion splitting (`C>G`/`C>A` vs `C>T`) is cleanly `RC-odd` orthogonal to `RC-even6`** (`1000G chr20` `Z = +7.05 / +6.95`, `deCODE` `+2.73 / +4.50`, `HGDP` `+4.34 / +4.75`; non-confirmatory `C>G vs C>A` null in germline `+0.27`).
- **Somatic APOBEC Causal Triangle & Multi-Lineage Replication-Fork Independence (`PCAWG` + `nonPCAWG` + `POG570`):**
  - Across **`PCAWG DEV` (`91` donors)** → **`PCAWG VAL_DEV` (`81` donors)** → **`nonPCAWG VAULT_FINAL` (`307` samples, cluster unit = sample)**, all **5/5** somatic hypotheses pass (**15/15 PASS**):
    - **`H1a` (`SBS13 C>G vs SBS13 C>A` `(+2,+3)`):** Replicates directionally across every split (`+0.9259 -> +0.8242 -> +0.6375 ± 0.0278`, `VAULT_FINAL K_inf = 78, K_eff = 19.18, 71/78 > 0`, `p_holm = 5.058e-36`; leading with `+0.64` for magnitude under `T03-S32`).
    - **`H1b` (`SBS13 C>A vs SBS2 C>T` `(+2,+3)`):** Bounded strictly below `< +0.25` (`-0.1027 -> -0.0055 -> +0.1052 ± 0.0259`, `p_holm = 1.681e-7`, revealing a modest non-zero component ~1/6 of `H1a` in `nonPCAWG` consistent with `DEV`-only `Petljak REV1_intact` findings).
    - **`H2a`/`H2b`:** Massive unclustered model $\chi^2$ enrichment in `RC-odd|RC-even` (`T = 798.25`, `p_holm = 4.14e-172`) and `off|diag` (`T = 1399.65`, `p_holm = 1.439e-298`).
    - **`H3` (`OK-Seq` RFD, TOST `|Δγ| < 0.30`):** Despite `1.54×` lagging-strand enrichment, `Δγ` is tightly bounded near zero (`-0.0356 ± 0.0366`, CI `[-0.1074, +0.0361]`, `p_holm = 5.046e-13`).
  - **Independent Metastatic Validation (`POG570`, Track `P3-B`):** Unburned cohort (`199` retained donors / `296,955` APOBEC SNVs) achieves **5/5 PASS** in post-unblinding corrected `v2_strandfix` (`H1a +0.6529 ± 0.0385`, `p_holm = 1.793e-21`; `H1b +0.0630 ± 0.0374`; `H2a 815.86`; `H2b 1211.12`; `H3_constitutive` `1.952×` lag/lead, `Δγ = -0.0496 ± 0.0567`, **`p_holm = 9.008e-6`**; alongside transparently archived `v1` `4/5`), with **all four individual OK-Seq lineages (`IMR90`, `GM06990`, `K562`, `HeLa_S3`) independently passing TOST `|Δγ| < 0.30`**, `YTCA` & `RTCA` both replicating `(+2,+3)` (`+0.6930` / `+0.5934`), and matched RNA-seq (`94` donors) showing steady-state expression null. *(Also cite `Petljak 2022`/`Zou 2021` strictly fenced as `DEV`-only supporting exploration.)*

### 2.4 Pre-Neoplastic Normal Epithelium & Cross-Kingdom Causal Yeast Genetics (`P3-C` + `P3-E`)
- **Pre-Neoplastic Human Epithelium (`P3-C`, `9/16` PASS):**
  - `Wang 2023` normal small-intestine crypts (`3/4` PASS: `H1a +0.4152`, `p_holm = 0.001212`; `H2a 18.64`, `H2b 45.67`; disclosing `1.3:1` `C>G:C>A` `SBS18` co-occurrence causing `H1b` FAIL and direct `C>G vs C>T +0.8593`).
  - `Lawson 2020` normal bladder urothelium (`3/4` PASS: `H1a +0.5334`, `t_9` `p_holm = 0.01326`, fragile `K_inf = 10`, exact sign-flip `p = 0.06445`; direct `C>G vs C>T +0.7446`, exact `p = 0.001953`).
  - `Abascal 2021` NanoSeq (`0/4` PASS at `N = 10,597`, `H4a T_3 = 8.76` `p_holm = 0.1304`; post-hoc cross-autosome `CR1` inconclusive).
  - `Moore 2021` pan-body LCM-WGS (`3/4` PASS: `H4b 33.23`, `H5a +3.10`, `H5b +3.02`, `TV vs CT +3.70`), framed strictly with `A4-S2`: `89.5%` of raw calls stem from `3` donors (`K_eff = 2.77`, shared with `Wang 2023`) and residual germline leakage is not excluded.
- **Cross-Kingdom Causal Yeast Genetics & Human B-Cell AID Boundaries (`P3-E`, `5/10` PASS):**
  - **`Puzon 2026` Yeast APOBEC (`5/5` PASS):** Frozen `(+2,+3)` switch shows directional cross-kingdom transfer at reduced magnitude in `mph1Δ TCN` (`E1a +0.2452 ± 0.0646`, `p_holm = 0.001078`; `E1b C>G vs C>A +0.8099 ± 0.3370`, `p_holm = 0.01155`; `E1c 28.58`; `E1d 30.33`; `E1e mph1Δ C>G vs ung1Δ C>T +0.1577 ± 0.0598`, `p_holm = 0.01142`, Welch `p_1s = 0.006112`). **`UNG1` stage dissection (`A4-S1`):** `E1b` is **consistent with** `(+2,+3)` acting downstream of Ung1 excision (`ung1Δ` abolishes transversions `2 C>G / 3 C>A`), while `mph1Δ C>T vs ung1Δ C>T` (`-0.0530 ± 0.0347, p_2s = 0.134`) and `WT C>T vs ung1Δ C>T` (`-0.0186, p_2s = 0.600`) show no detectable excision depletion (underpowered for small mass shifts).
  - **`Taylor 2013` (`0/2`) & `Machado 2022` B-Cell AID (`0/3`):** Wide CIs (`E2a [-0.87, +0.59]`, `E3a [-5.43, +6.37]`, `E3c [-0.48, +0.20]`) encompass yeast/human APOBEC effect sizes — explicitly reported as **not detected and inconclusive at this `N`** (`A4-S1`), while noting positive-control non-AID `VCN` signal in `Machado` (`H5a`/`H5b` marginal & post-hoc conditional) and unclustered yeast `A3A+A3B` (`T_odd = 14.24`).

---

## 3. Discussion (Standard Scientific Register)
1. **Two Orthogonal Biophysical Channels Behind Flanking Sequence Context:** Why `RC-even` (`ΔG`/`Roll`/`Twist` at `-5,-4`/`-5,-3`) and `RC-odd` (`(+2,+3)` post-lesion repair/synthesis bifurcation) reflect fundamentally distinct physical symmetries of double-stranded DNA damage vs single-strand template/translesion bypass.
2. **Distinguishing Genuine Sequence Epistasis from Additive Signature Mixtures:** Why `SBS17b` provides a clean non-APOBEC anti-mixture anchor alongside coupled breast APOBEC (`SBS13`/`SBS2`), and how explicit negative findings (`SBS40`, `H3`, `NanoSeq`, `Taylor`, `Machado`) delineate detection limits vs specificity.
3. **Why Replicative Strand Abundance (`OK-Seq` RFD) Is Independent of Conditional Repair Epistasis:** `1.54×–1.95×` lagging-strand rate bias alters lesion incidence without changing conditional `(+2,+3)` nucleotide choice during abasic bypass (`H3` TOST `|Δγ| < 0.30`).
4. **Software Utility (`rust/` + `weft-repair`):** Bringing fast discovery (`weft`) together with parameter-free confirmatory symmetry & anti-mixture inference in a single tested release.

---

## 4. Methods (Normal Technical Methods Enclosed by Procedural AI Hillclimbing & Anti-Leakage Governance)

### 4.1 Procedural Method Derivation, Multi-Track Convergence & Anti-Leakage Governance *(Framing Enclosure)*
- **Honest Provenance of Mathematical Discovery:** Rather than pretending the exact $V_4$ operator and multi-stage statistical estimators appeared *ex nihilo*, we explicitly document the procedural pipeline by which they were derived: starting from the `WEFT v1.0.0` fast anchored scanner, an LLM agent (**Gemini Neon**) performed iterative mathematical and statistical hillclimbing over **discovery-only (`DEV`) data** across **three initially independent research tracks** (`WEFT v1` somatic discovery, `03_weft_repair` mechanistic/repair decomposition, and `11_weft_polbar` pan-signature polarity/anti-mixture testing). Because all three tracks converged onto the identical parameter-free $V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$ (`RC-even` 6 df vs `RC-odd` 3 df) algebraic orthogonalization and complementary datasets, we unified them under one shared confirmatory architecture.
- **Anticipating Reviewer Skepticism ("AI Slop", Adaptive Overfitting, Goodharting & Sandbagging):** AI-assisted discovery pipelines legitimately provoke concern over adaptive p-hacking (`Dwork et al., 2015`), fragile bespoke heuristics ("AI slop"), Goodharting thresholds on leaked validation data, or selective suppression ("sandbagging") of negative runs. We counter these failure modes structurally via five verifiable, cryptographic mechanisms rather than post-hoc assurances:
  1. **Physical Three-Split Vaults & Cryptographic Freeze (`DEV → VAL_DEV → VAULT_FINAL`):** Iterative hillclimbing was physically restricted to `DEV` (`PCAWG discovery`, `1000G chr22`). Every confirmatory runner (`v03`, `v04`, `P3A`–`P3E`, `PolBar run_val_dev_audit2.py` / `run_vault_final_audit3.py`) required pre-committed parameter files, SHA256-locked scripts/inputs, and `--confirm-*` one-shot execution guards without `--out-path` mutation.
  2. **Adversarial Read-Only Statistical Auditing (`Claude Fable`):** A separate model family operated strictly read-only on `git archive` snapshots and workspace outputs, issuing binding `NO-GO` stops (`WEFT-Repair AUDIT 1` Passes 1–3; `PolBar AUDIT 1` Passes 1–2; `AUDIT 4 CONDITIONAL GO`), `[BLOCKING]` / `[WORDING]` steers (`T03-S1..S32`, `A4-S1..S11`, `T11-S1..S32`), independent clean-tree SHA256 reproductions, and filesystem `ctime == mtime` nanosecond checks.
  3. **Anti-Sandbagging & Complete Negative-Result Ledger:** To demonstrate zero suppression of failures or bugs: `PolBar H3` is preserved as tested and withdrawn after `VAL_DEV` (`rho = 0.325`); `SBS40 C>A__p23` is reported as an adequate-power `VAULT_FINAL` failure (`3/5` folds); `P3-B v1` (with its strand-indexing bug) is preserved intact alongside post-unblinding `v2_strandfix`; `CEPH` (`0/4`), `NanoSeq` (`0/4`), `Taylor` (`0/2`), and `Machado` (`0/3`) nulls are reported verbatim as underpowered/inconclusive boundaries; `Moore 2021` 3-donor concentration (`89.5%`, `K_eff=2.77`) and `CR1` dust-floor degeneracies (`proband_cluster_cr1`, `donor_cluster_cr1`, secondary `Taylor`/`Puzon` dust arms) are audited and exposed via [`results/p3_posthoc_audit4_repro.json`](../results/p3_posthoc_audit4_repro.json).
  4. **Parameter-Free Closed-Form Algebra & Automated Parity:** The core operator uses zero learned weights (`< 6.9e-16` orthogonality between `RC-odd` and SantaLucia/Olson `RC-even`), and **426 automated checks** (`57/57 + 105/105 + 179/179 + 85/85`) plus **32 Rust/Python unit and CLI tests** lock doc numbers directly to committed JSON outputs.
  5. **Explicit Non-Independence Disclosure:** Jointly documents `WEFT-Repair` / `WEFT-PolBar` shared cohorts and joint COSMIC v3 label provenance (`T11-S32`).
- *Transition sentence:* Having bounded the discovery-to-confirmation lifecycle above, the remainder of Methods (§§4.2–4.7) specifies the exact mathematical formulations, statistical estimators, QC pipelines, and software reproducibility details in standard standalone form.

### 4.2 Fast Anchored $4^k$ IPF & Stratified `dd` Scanner (`rust/`)
- Exact multi-marginal IPF (`G^2` Amari divergence), stratified $S \times 2 \times 2 \times 4^k$ common-interaction `dd` eliminating Simpson pooling bias, continuous Fisher-score auditing, and Westfall–Young + GPD tail permutation calibration (`Knijnenburg 2009`).

### 4.3 Exact Orthogonal $V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$ Symmetry Algebra & Physical Projection (`scripts/weft_phys.py`)
- Explicit basis construction ($RC$-even `6 df`, $RC$-odd `3 df`, `diag` `3 df`, `off` `6 df`), embedding of fixed empirical SantaLucia $\Delta G^\circ$ + Olson `Roll`/`Twist` `3-df` subspace inside `RC-even`, conditional Schur complement projections (`T_cond(RC_odd | RC_even)`, `T_cond(off | diag)`), and pre-`pinv` rank-0/eigenvalue guards (`MIN_EIG_FLOOR = 1e-12`, `PINV_RCOND = 1e-3`).

### 4.4 `WEFT-PolBar` Bilateral Models (`M2`, `M3`), Out-of-Sample `gamma_te`, & Calibrated Mixture Oracles
- `Opp[32, 4, 4]` pentanucleotide opportunity normalization, 5-fold cluster CV `dLL(M3 - M2)`, why `H2` uses held-out directional `gamma_te`, nested `mix_G` audit (`0` failures across `89`/`90` checks), and `brentq` runtime-calibrated `mix_add_rceven_vs_flat` & `mix_opposite_additive` purity-retention oracles under locked `M >= 7, K_eff >= 3.0` (`E26`–`E29`).

### 4.5 Cluster-Robust Inference (`CR1`), 50-kb Block Sandwich, `TOST`, & Multiplicity Control
- Analytic `CR1` + delete-1 jackknife + `t_{K-1}` + exact $2^K$ ($K \le 20$) / MC sign-flip; relative + IEEE-754 dust floor (`h_k > 1e-12 * max(h_k)`, `h_k > 1e-14`) added post-`AUDIT 4` cleanly without mutating Phase 3 JSONs; `50-kb` block sandwich on germline autosomes; `TOST` `|Δγ| < 0.30`; family-wise Holm-Bonferroni ($\alpha = 0.05$).

### 4.6 Cohort Acquisition, Harmonized QC Funnels & Shared-Cohort Ledger
- Concise structured table covering every cohort across Stage 0, `WEFT-Repair` core, `WEFT-PolBar`, and Phase 3 (`PCAWG`, `nonPCAWG`, `1000G chr22/18/20`, `deCODE 2025`, `CEPH 2019`, `HGDP 929 chr21`, `POG570`, `OK-Seq`, `Wang 2023`, `Lawson 2020`, `Abascal 2021 NanoSeq`, `Moore 2021`, `Puzon 2026`, `Taylor 2013`, `Machado 2022`, plus fenced `DEV`-only `Petljak 2022` / `Zou 2021`).

### 4.7 Code Availability, Environment, & Cryptographic Verification Commands
- Exact single-repo verification recipe (`cargo test --release`, `examples/run_demo.py`, `weft-repair-verify`, `verify_phase3_parity.py`, `verify_polbar_archive_parity.py`, `unittest`).
