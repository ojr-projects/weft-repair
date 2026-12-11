# Lab Notebook — `03_weft_repair` (`WEFT-Repair`)

> **Exclusive log for Chat 3 (`workspaces/03_weft_repair/`).** Sibling chats may read this freely; only Chat 3 writes here.
> Log every iteration (`v0.1`, `v0.2`, ...), `weft-phys` null/power checks, `SBS2 vs SBS13` dissection, 2-hour `SBS5`/`1000G chr22` Kill Gate A-0, `Petljak ΔUNG/ΔREV1` causal tests, fresh internal code-review fixes, and "Stone's Throw" checks.

---

## Entry 000 — 2026-12-04 — Workspace Initialized
- Ready to build `v0.1` zero-download `weft-phys` projector + cached PCAWG `SBS2 vs SBS13` + 2-hour 6-class `SBS5`/`1000G chr22` Kill Gate A-0 (`workspaces/03_weft_repair/scripts/`).
- Hard fence: Short-read gnomAD germline non-B indels (`Mystery C`) are explicitly DROPPED.

---

## Entry 001 — 2026-12-04 — `[03_weft_repair] v0.1` — Exact $V_4$/RC-Parity Engine, PCAWG `DEV` 3-Way Causal Triangle, & Kill Gate A-0 (`SBS5` + `1000G chr22`)

> **[HISTORICAL LOG — PARTIALLY SUPERSEDED BY ENTRY 004 (`AUDIT 1`, Pass 2–3)]:** Superseded phrases below include `"REV1/Polζ primer-template grip"` (`T03-S11`), `"DEAD NULL"` -> `"not positive"` (`T03-S6`), `"algebraically guaranteed"` / `"spans ALL B-DNA"` (`T03-S9`), `"4.65×"` unfactored (`T03-S18`), and unclustered `T9`/in-sample `Z_1df` labels (`T03-S6`/`S7`). See Entry 004 and `STATUS.md` for current verified claims.

- **Split Seal Locked First (`splits/SPLIT_PROTOCOL.md`):**
  - Locked SHA256 hashes of `pcawg_donor_split_v1.tsv` (`854ecdf...`), PCAWG `discovery` cohorts (`SBS2`, `SBS13`, `SBS5_C`), and `1000G chr22` (`chr22_a3_bench.tsv.gz`).
  - `VAL_DEV` (PCAWG `validation`, `1000G chr18`) and `VAULT_FINAL` (`nonPCAWG WGS`, `1000G chr20`) physically sealed with first-line path & aliquot parser guards in every real-data script.

- **Scripts & Artifacts:**
  - `workspaces/03_weft_repair/scripts/weft_phys.py`
  - `workspaces/03_weft_repair/scripts/v01_synth_weft_phys.py` -> `results/v01_synth_weft_phys.json`
  - `workspaces/03_weft_repair/scripts/v01_pcawg_sbs2_vs_sbs13_dev.py` -> `results/v01_pcawg_sbs2_vs_sbs13_dev.json`, `results/v01_frozen_dev_sbs2_sbs13_template.json`
  - `workspaces/03_weft_repair/scripts/v01_killgate_a0_sbs5_and_chr22.py` -> `results/v01_killgate_a0_sbs5_and_chr22.json`

- **1. Mathematical Upgrades & Algebraic Verification (`weft_phys.py` + `v01_synth_weft_phys.py`):**
  - **Algebraic Correction to `tracks/03_weft_repair.md` §1A:** Inside the 3-df diagonal sector $\mathcal{V}_2^{\text{diag}} = \mathrm{span}\{e_{RR}, e_{SS}, e_{KK}\}$, $v_{\text{id}} = \frac{1}{\sqrt{3}}(e_{RR}+e_{SS}+e_{KK})$ and $v_{\text{WC}} = \frac{1}{\sqrt{3}}(-e_{RR}+e_{SS}-e_{KK})$ have exact cosine similarity **$-1/3$** (not $0$), because identity and WC are disjoint 4-cell indicators in a 16-cell table. An exact orthonormal frame anchored on $v_{\text{WC}}$ is $\{v_{\text{WC}}, \frac{1}{\sqrt{6}}(e_{RR}+2e_{SS}+e_{KK}), \frac{1}{\sqrt{2}}(e_{RR}-e_{KK})\}$.
  - **Exact Reverse-Complement (dsDNA Duplex) Parity Theorem:** Under $(a,b) \mapsto (\bar b, \bar a)$, $\mathcal{V}_2$ splits orthogonally into:
    - $\mathcal{V}_2^{\text{RC-even}}$ (6 df): $\{e_{RR}, e_{SS}, e_{KK}, \tfrac{e_{RK}+e_{KR}}{\sqrt{2}}, \tfrac{e_{RS}-e_{SR}}{\sqrt{2}}, \tfrac{e_{SK}-e_{KS}}{\sqrt{2}}\}$ (eigenvalue $+1$), which spans **ALL** double-stranded B-DNA stacking/helical step parameters.
    - $\mathcal{V}_2^{\text{RC-odd}}$ (3 df): $\{\tfrac{e_{RK}-e_{KR}}{\sqrt{2}}, \tfrac{e_{RS}+e_{SR}}{\sqrt{2}}, \tfrac{e_{SK}+e_{KS}}{\sqrt{2}}\}$ (eigenvalue $-1$), on which **all 5 published B-DNA biophysical tables** (`SantaLucia dG`, `Olson Roll/Twist/Slide/Flex`) have norm `< 6.9e-16`! Any significant signal in $\mathcal{V}_2^{\text{RC-odd}}$ is algebraically guaranteed to be a **strand-polar / ssDNA / directional enzyme contact**. *(Also proved pure `YR - RY` is strictly Order-1 additive `= (chi_R(b) - chi_R(a))/2`, zero Order-2 residual, and removed it from `BIOPHYS_TABLES`.)*
  - **Exact Profiled Fisher Info & Conditional Subspace Tests:** Fast 7-param harmonic-weight `dd` Fisher matrix matches the full 64x64 55-nuisance Schur complement to **`2.66e-14`**. Added `conditional_subspace_test` ($T_{B|B_\perp} = T_9 - T_{B_\perp}$, verified exact to `2.22e-16`) to separate marginal vs conditional subspace contributions under non-diagonal $I$.
  - **Adversarial Null Calibration & Small-$N$ Rescue (`v01_synth_weft_phys.json`):**
    - Stratified 2-sample (`R=2000`, 4 heterogeneous strata with strong CpG/WC background + Order-1 shifts): all 7 subspaces hold $\lambda \in [0.994, 1.076]$, $\text{FPR}_{0.05} \in [0.048, 0.0585]$; oracle-fail unstratified test inflates to $\lambda = 1.147$, $\text{FPR}_{0.05} = 0.0965$.
    - Factorial `dd` (`R=1000`, cancelling a massive shared $0.7 v_{\text{WC}}$ hairpin): all 7 subspaces hold $\lambda \in [0.990, 1.032]$, $\text{FPR}_{0.05} \in [0.044, 0.062]$.
    - Kirchhoff 7-step overlapping Markov window (`R=400`): `joint_7df` $\lambda = 0.973$, `pooled_1df` $\lambda = 1.033$ (oracle-fail no-Order1-orth $\lambda = 1.104, \text{FPR}_{0.05} = 0.0925$).
    - **Small-$N$ Power Rescue (realistic `cos = 0.92` frozen template, $\|\theta\|_2 = 0.55$):** $N_{80\%}$ drops from `8,209` (9-df @ 378 pairs) to `4,295` (1-df frozen @ 21 pairs, `1.91x`) and **`1,764`** (1-df frozen single 1-sided, **`4.65x`**; at $N=1{,}600$, power jumps from `1.5%` to `79.0%`).

- **2. Mystery B Dissection — PCAWG `DEV` `SBS2 vs SBS13` (`v01_pcawg_sbs2_vs_sbs13_dev.json`):**
  - **Subspace Geometry of `(+2,+3)` (`dd`, $T_9 = 385.42$, $p < 10^{-75}$):**
    - `V4_off_6df`: marginal $T = 359.09$ (`93.2%`), **conditional $T_{\text{cond}}(\text{off}|\text{diag}) = 314.77$ ($p = 5.6\times 10^{-65}$)** vs `V4_diag_3df`: marginal $70.65$, conditional $26.33$ ($p = 8.1\times 10^{-6}$).
    - **`V4_rc_odd_3df` (pure strand-polar enzyme contact!):** marginal $T = 200.28$ (`52.0%`), **conditional $T_{\text{cond}}(\text{RC\_odd}|\text{RC\_even}) = 193.25$ ($p = 1.2\times 10^{-41}$)**; `V4_rc_even_6df`: marginal $192.17$, conditional $185.14$ ($p = 2.8\times 10^{-37}$). Similarly `(+2,+4)` ($T_9 = 72.82$) is `68.3%` `RC-odd`.
    - B-DNA 3-df `dG + Roll + Twist` explains only `23.3%` marginal ($T=89.66$, $T_{\text{cond}}=30.43$) — proving dsDNA duplex mechanics is strictly secondary to strand-polar recognition (`e_RS = +0.4378, e_RK = -0.2990`: `5'-TT-3'` $+0.343$, `5'-GT-3'` $-0.255$, `5'-AT-3'` $-0.190$, `5'-GC-3'` $+0.176$ in `SBS13 - SBS2`).
    - Kirchhoff 6-step joint `+2..+8` test: $T_{54} = 728.27$ ($p = 7.5\times 10^{-119}$).
  - **Confounders Eliminated on Day 1:**
    - **`A3A (YTCA)` vs `A3B (RTCA)` mixture KILLED:** `YTCA` $T_9^{\text{fg}} = 186.59$ ($Z_1 = +13.17$), `RTCA` $T_9^{\text{fg}} = 72.73$ ($Z_1 = +8.38$), $\cos(\text{YTCA}, \text{RTCA}) = +0.9172$. Survives in non-hairpin linear DNA (`YTCA_nonhp` $Z_1 = +10.72$, `RTCA_nonhp` $Z_1 = +7.59$) and in `YTCT`/`RTCT` ($Z_1 = +13.40 / +7.26$).
    - **Direct Contact vs Markov Chain (`WEFT-Skeleton` check):** `(+2,+4)|(+3)` retains `74.8%` of its 9-df $T_9$ ($87.64 \to 65.53, p = 1.1\times 10^{-10}, \cos = 0.923$); `(+2,+3)|(-2)` retains `98.8%` ($487.07 \to 481.23, \cos = 0.9995$).
    - **Held-Out 5-Fold Canonical-Chrom CV `ΔLL` (in-fold standardized, META_PLAN Rule 7):** Strictly above `M2` (trinuc + 28-pos Order-1 + window composition cubics `GC/G/T/3mer` + `stem3/stem4`): `(+2,+3)` alone adds **`+363.7 bits`**; 6 adjacent steps `+2..+8` add **`+476.3 bits`**.
  - **THE 3-WAY CAUSAL TRIANGLE (`SBS2 C>T` [57,219] vs `SBS13 C>A` [4,528, UNG+A-rule] vs `SBS13 C>G` [38,188, UNG+REV1], `donor x tri`-stratified!):**
    - **`SBS13(C>G)` vs `SBS2(C>T)`:** $T_9 = 682.78$, $Z_1 = +25.86$, $\gamma = +0.7701 \pm 0.0298$, $\cos = +0.986$.
    - **`SBS13(C>A)` vs `SBS2(C>T)` (isolates UNG2 excision!):** **$T_9 = 12.53$ ($p = 0.185$, NULL!)**; dropping top-2 `C>A` donors: **$T_9 = 9.14$ ($p = 0.42$, $Z_1 = +0.10$, $\gamma = +0.0086 \pm 0.0883$ — DEAD NULL!)**.
    - **`SBS13(C>G)` vs `SBS13(C>A)` (exact UNG2 cancellation; isolates REV1 vs A-rule AP bypass!):** **$T_9 = 241.10$, $Z_1 = +15.02$, $\gamma = +0.9259 \pm 0.0617$, $\cos = +0.959$**; dropping top-2 `C>A` donors: **$T_9 = 97.66$, $Z_1 = +9.00$, $\gamma = +0.8558 \pm 0.0951$, $\cos = +0.899$**; pure `P >= 0.95`: $\gamma = +1.0486 \pm 0.0809, \cos = +0.975$; pure `YTCA`: $\gamma = +1.0784 \pm 0.0957, \cos = +0.949$!
    - **Mechanism:** In C-strand coordinates, a translesion polymerase reads the template 3'→5' (`+8 -> +2`) immediately before bypassing the AP site (`0`). `+2..+8` is the **REV1/Pol$\zeta$ primer-template grip** governing `C>G` vs `C>A` AP-site routing!
  - **Donor & Cohort Robustness:** **25/25** high-count `DEV` donors same positive sign; donor-cluster bootstrap (`B=300`) **$Z_{\text{cluster}} = +22.0$** ($\gamma = +0.5717 \pm 0.0260$); leave-top-5-donors-out $T_9 = 251.13$; replicates across all 5 major `DEV` cancer types (`Breast`, `Head-SCC`, `Panc-Endocrine`, `Panc-AdenoCA`, `Eso-AdenoCA`, $\cos \in [0.88, 0.99]$); identical in genic ($\gamma = +0.549$) vs intergenic ($\gamma = +0.597$) and high- vs low-VAF.

- **3. Kill Gate A-0 — PCAWG `DEV` `SBS5` (6-Class Non-CpG + 50-bp GC-Matched) & `1000G chr22` (`v01_killgate_a0_sbs5_and_chr22.json`):**
  - **`SBS5` PASSED & SHARPENED `2.3x–4.4x` IN TRANSVERSIONS (vs harmonic `n_eff` `KL_2` of legacy pooled `SBS5_C = 0.853 mnats`):**
    - `SBS5 C>T`: **NULL** (`max_T9 = 21.15`, `0` FWER hits, `0.573 mnats`).
    - `SBS5 C>G`: **`max_T9 = 138.50`** (`+2,+3`, `2` FWER<0.01 pairs, `3.733 mnats` = **`4.38x`** legacy!), `95.8%` `RC-even`, `v_id` $Z=+7.85$, `dG+Roll+Twist` `44.3%`.
    - `SBS5 C>A`: **`max_T9 = 112.14`** (`+2,+3`, `2` FWER<0.01 pairs, `3.059 mnats` = **`3.59x`** legacy!), `91.1%` `RC-even`, `v_id` $Z=+8.65$, `dG+Roll+Twist` `67.1%`.
    - `SBS5 T>A`: **`max_T9 = 100.57`** (`-3,-2`, `5` FWER<0.01 pairs, `2.665 mnats` = **`3.12x`** legacy!), `(+2,+3)` `80.8%` `RC-even`, `61.6%` `dG+Roll+Twist`.
    - `SBS5 T>G`: **`max_T9 = 76.06`** (`+2,+3`, `3` FWER<0.01 pairs, `1.970 mnats` = **`2.31x`** legacy!) — intrigue: **`cos(SBS5 T>G (+2,+3), SBS13-vs-SBS2 (+2,+3)) = +0.9033`** and `54.5%` `RC-odd`!
    - Real-genome unpaired ctrl-vs-ctrl nulls: **`0/6` classes with ANY FWER<0.05 hit** (`lambda ∈ [0.87, 0.95]`, `max_T9 ∈ [21.5, 29.0]`).
  - **`1000G DEV chr22` `±3..±8` (Class-Stratified, True Non-CpG, Beyond `Baymer 9-mer` + 20-pos Order-1, 50-kb Block-Sandwich VIF `1.10–1.12`):**
    - Exact geometric opposite of `SBS13`: **`72%–95%` `RC-even` (dsDNA duplex mechanics)**!
    - `(-5,-4)` ($T_9 = 54.4$, $T_{50\text{kb}} = 43.1$): `92.7%` `RC-even`, **`90.0%` captured by 3-df `SantaLucia dG + Olson Roll + Twist` ($T_3 = 48.9$)**!
    - `(-6,-5)` ($T_9 = 48.9$, $T_{50\text{kb}} = 44.4$): `75.8%` `RC-even`, **`69.4%` captured by 3-df `dG + Roll + Twist` ($T_3 = 34.0$)**!
    - `(-5,-3)` ($T_9 = 62.4$, $T_{50\text{kb}} = 53.6$): `79.1%` `RC-even`, `77.9%` `V4_diag`, `cos_RC_pal = +0.695` with `(+3,+5)`.

- **4. Fresh Internal Code & Data Integrity Review (`a5e8f708-4b3c-489a-9f62-ed171d7d07f1`):**
  - Verified exact coordinates, strand-folding, off-by-1, IPF signs, and two-vault guards (`0` errors; Part A vs Part C `theta_4x4` cosine = `0.99958`).
  - Caught & fixed directly: (1) `chr22` `pooled_nonCpG` class-pooling inflation -> exact class-stratified sum + 50-kb block-sandwich; (2) `26,373` unflagged CpG `C>A`/`C>G` transversions on `chr22` -> `true_cpg` filter; (3) per-file `chrom_map` & transductive scaling in CV -> canonical chrom IDs + in-fold scaling; (4) `432` non-TCN `SBS13(C>T)` + `26` `SBS2(C>A)` rows in `SBS13_all`/bootstrap -> canonical `m_sbs13_transv` + `donor x tri` causal triangle; (5) added `conditional_subspace_test` ($T_{\text{cond}}$), fixed degenerate `"p_one_sided_pos"` key, damped `kirchhoff` IRLS; (6) harmonic `n_eff` `KL_2` + unpaired `SBS5` null; (7) exact `cos = 0.92` `b_frozen` in `v01_synth_weft_phys.py`.
  - All 3 scripts re-run cleanly after fixes; all numbers above come strictly from the regenerated JSONs.

- **Decision / Next Step (`v0.2`):**
  - **STRONG ADVANCE TO `v0.2`!** The `REV1 vs A-rule` 3-way causal triangle + `RC-odd` vs `RC-even` geometric dichotomy between `SBS13` (strand-polar enzyme contact) and `1000G chr22`/`SBS5 C>A/C>G` (dsDNA B-DNA mechanics) is an extraordinary `v0.1` foundation.
  - Next (`v0.2`): Test our frozen 1-df PCAWG `DEV` `(+2,+3)` template on **`Petljak et al. (Nature 2022)`** `WT` / `ΔUNG` / `ΔREV1` / `ΔAPOBEC3B` clones (direct causal KO proof!), add `RFD` + `REV1`/`UNG` tumor expression on `DEV`, and benchmark low-df biophysical rescue on **`Zou et al. (2021)`** BER/MMR KO clones.

---

## Entry 002 — 2026-12-04 — `[03_weft_repair] v0.2` — Zero-Peeking Causal KO Validation (`Petljak 2022`), Small-$N$ KO Rescue (`Zou 2021`), & PCAWG `DEV` `RFD` Polarity

> **[HISTORICAL LOG — PARTIALLY SUPERSEDED BY ENTRY 004 (`AUDIT 1`, Pass 2–3)]:** Superseded claims & pre-rerun numbers below include `"UNG2 is causally necessary and sufficient"` (`T03-S11`), `"REV1_KO ... 23.8% ... preserve the full (+2,+3) shift"` (`T03-S15`/`S17`), `"dead null"` (`T03-S6`), `"6× / 6.0×"` rescue (`T03-S13`), `"0/11"` `ATP2B4` (`T03-S14`), `"confirms universal polarity"` (`T03-S10`), and pre-rerun `128,761`/`193` counts (`T03-S15`). See Entry 004 and `STATUS.md` for current verified claims.

- **Zero-Peeking & Vault Seal Discipline:**
  - All `Petljak 2022` and `Zou 2021` tests used **exclusively** 1-df templates frozen from PCAWG `discovery` (`DEV`) prior to touching KO data.
  - `VAL_DEV` (PCAWG `validation`, `1000G chr18`) and `VAULT_FINAL` (`nonPCAWG WGS`, `1000G chr20`) remained 100% sealed (verified by independent reviewer `932b6602`, including Xena pre-filtering `dev_samples` before `fetch`).

- **Scripts & Artifacts:**
  - `workspaces/03_weft_repair/scripts/v02_petljak_causal_ko.py` -> `results/v02_petljak_causal_ko.json`
  - `workspaces/03_weft_repair/scripts/v02_zou2021_lowdf_rescue.py` -> `results/v02_zou2021_lowdf_rescue.json`
  - `workspaces/03_weft_repair/scripts/v02_pcawg_dev_rfd_and_expr.py` -> `results/v02_pcawg_dev_rfd_and_expr.json`

- **1. `Petljak et al. (Nature 2022)` Causal KO & Gain-of-Function Validation (`128,761` de novo SNVs across `193` non-red daughter clones, `100.0%` `hg19` Ref match, deduplicated per cell line):**
  - **6/6 frozen PCAWG `DEV` `+2..+7` templates replicate** in REV1-intact clones (`WT + A3B_KO + SMUG_KO`, `90` clones):
    - `(+2,+3)`: $T_9 = 262.37$, $Z_1 = +15.79$, $\gamma = +0.846 \pm 0.054$, $\cos = +0.965$ (within-clone bootstrap $Z_{\text{clone}} = +14.12$).
    - `(+6,+7)`: $Z_1 = +6.93$, $\cos = +0.931$; `(+2,+4)`: $Z_1 = +6.42$, $\cos = +0.891$; `(+4,+5)`: $Z_1 = +3.64$; `(+3,+4)`: $Z_1 = +3.54$; `(+5,+6)`: $Z_1 = +3.35$.
    - `WT` alone (`48` clones): `clone x tri` $Z_1 = +6.41$ ($\gamma = +0.724 \pm 0.113$, $\cos = +0.806$, $Z_{\text{clone}} = +7.62$); replicates in 4/4 UNG-proficient cell lines (`BT-474` $Z = +10.56$, `MDA-MB-453` $Z = +11.62$, `HT-1376` $Z = +3.60$ [9-df blind], `JSC-1` $Z = +3.18$ [9-df blind]).
  - **Pure endogenous `APOBEC3A` (`A3B_KO`) replicates the exact 3-way triangle:**
    - `C>G vs C>T`: $T_9 = 164.94, Z_1 = +12.50, \gamma = +0.819 \pm 0.066, \cos = +0.967$.
    - `C>G vs C>A`: $T_9 = 48.02, Z_1 = +5.52, \gamma = +0.709 \pm 0.129, \cos = +0.653$.
    - `C>A vs C>T`: **dead null** ($Z_1 = +0.35, \gamma = +0.042 \pm 0.121$).
  - **Symmetric Loss-of-Function (`UNG2_KO`) + Gain-of-Function (`UNG-GFP`) Causal Routing Proof:**
    - **`UNG2_KO` (`96.6%` `C>T`):** `UNG2_KO` total `TCN` vs isogenic `WT+A3B_KO C>T`-only gives **$Z_1 = +3.85$ ($p = 5.9\times 10^{-5}$, $\gamma = +0.216 \pm 0.056$, $\cos = +0.621$, cross-arm clone bootstrap $Z_{\text{clone}} = +3.11$)** — 9-df WEFT is blind (`T9 = 30.15`), while `UNG2_KO` total vs `WT+A3B_KO` pooled is cleanly **null** ($Z_1 = -1.15, Z_{\text{clone}} = -0.99$)! Identical in `BT-474 UNG2_KO vs SMUG_KO C>T` ($Z_1 = +3.80, Z_{\text{clone}} = +3.86$) vs `SMUG_KO` pooled ($Z_1 = +0.45$, null), and positive in both `BT-474` ($Z = +3.22$) and `MDA-MB-453` ($Z = +2.06$) individually.
    - **`UNG-GFP` gain-of-function in naturally UNG-deficient `BC-1`:** Restoring `UNG-GFP` turns on `C>G vs C>T` ($Z_1 = +2.37, p = 0.0089$) and `C>G vs C>A` ($Z_1 = +2.49, p = 0.0064$) AND **reciprocally depletes `C>T`** (`UNG-GFP C>T vs WT C>T`: $Z_1 = -2.07, \gamma = -0.308 \pm 0.149$).
    - **`SMUG_KO` specificity control:** Intact `C>G vs C>T` ($Z_1 = +7.76, \gamma = +1.282 \pm 0.165, \cos = +0.881$).
  - **Key Mechanistic Revision from `REV1_KO`:** `REV1_KO` clones in both `BT-474` and `MDA-MB-453` retain `23.8%` `C>G` (`488` dedup SNVs) and preserve the full `(+2,+3)` `C>G vs C>T` shift ($Z_1 = +3.72, p = 1.0\times 10^{-4}, \gamma = +0.836 \pm 0.225, \cos = +0.726$; `BT-474` $Z = +2.40$, `MDA-MB-453` $Z = +2.19$; `dd vs WT` $Z = +0.09, p = 0.54$). Moreover, non-`TCN` (`VCN`) `C>G vs C>T` in `Petljak` clones also shows a positive projection ($Z_1 = +2.83, \cos = +0.608$). Thus **`UNG2` is causally necessary and sufficient** to route deaminated `TCN` into the `+2..+8` `C>G` bypass switch, whereas **`REV1` alone is NOT strictly required** — pointing to a shared AP-site `C>G` bypass/extension polymerase grip (`Polζ`/`REV3L`/`POLD3` or redundant TLS polymerases) downstream of `UNG2`.

- **2. `Zou et al. (Nature Cancer 2021)` Small-$N$ KO Rescue Benchmark (`20,980` repeat-masked SNVs, `100.0%` `hg19` match, 3:1 50-bp GC+tri controls):**
  - Across `35` pan-cancer `DEV` (`SBS18`, `MMR_MSI_C`, `MMR_MSI_T`) template pairs on `N = 512–3,176` KO clones:
    - 9-df whole-window WEFT (`189`-pair FWER): **`2 / 35` hits** (94% blind).
    - Zero-peeking 1-df frozen PCAWG `DEV` projector: **`12 / 35` hits (`10` rescued — `6.0×` more discoveries!)**: `OGG1` (`N=606`: `(+2,+3)` $Z=+3.51, p_{\text{perm}}=2.0\times 10^{-3}$; `(-3,-2)` $Z=+3.06$), `MSH6_T` (`N=1,904`: 4/5 pairs), `MSH6_C` (`N=3,176`: `(-3,-2)` $Z=+2.46$), `MLH1_T` (`N=676`: `(+2,+5)` $Z=+3.98, \cos=+0.88$), `PMS2_T` (`N=1,169`: 3/5 pairs), `EXO1_T` (`N=512`: `(+2,+4)` $Z=+2.51, \cos=+0.79$).
  - Exact within-stratum permutations (`B=500`) confirm textbook `N(0,1)` calibration (`perm_null_sd_Z ∈ [0.94, 1.04]`).
  - `ATP2B4` control: **`0 / 11` false positives** on `MMR_MSI` (`0/6`) and non-`C>A` `SBS18` (`0/5`), while its `72.5%` `C>A` subset genuinely recovers ambient-O2 iPSC culture `SBS18` at $N=305$ (`(+2,+3)` $Z=+3.83, p_{\text{perm}}=2.0\times 10^{-3}$).

- **3. PCAWG `DEV` OK-Seq `RFD` Leading vs. Lagging + Xena Expression (`99,935` canonical `DEV` APOBEC SNVs):**
  - Empirical lagging-strand enrichment verified (`1.489×` lagging/leading at `HeLa |RFD| >= 0.25`).
  - `(+2,+3)` replicates **identically on both lagging (`Z1 = +17.06, gamma = +0.742 ± 0.044, cos = +0.951, RC_odd = 59.3%`) and leading (`Z1 = +11.82, gamma = +0.645 ± 0.055, cos = +0.982, RC_odd = 53.8%`) templates** (lag-vs-lead `dd`: `HeLa` $Z = +1.43, p = 0.154$; `HeLa+GM` masked consensus $Z = +0.98, p = 0.326$; `C>G vs C>A` lagging $\gamma = +0.915$ vs leading $\gamma = +1.085$). Rules out lagging-strand-only Okazaki processing and confirms universal `3'->5'` template-strand bypass polarity!
  - PCAWG `DEV` Xena RNA-seq covers only `n = 11` APOBEC donors (severely underpowered, 5/11 donors missing one class; all $p > 0.05$, reported honestly as inconclusive).

- **4. Fresh Internal Code & Data Integrity Review (`932b6602-9150-4210-9fc0-fc7efce8cf37`):**
  - Caught & fixed 3 P1 bugs directly: (1) `Petljak` `parse_table_s1` sample-swap overwrite (`JSC-1_B.22` restored to `WT` 48/48 clones); (2) `GM06990_RFD.bw` `-2.0` missing-data sentinel (`8.8%` of genome) masked to `NaN`; (3) sparse-table IPF convergence (`max_iter=400, tol=1e-9`) & `rcond=1e-3` in `weft_phys.py` (dropping sparse $n\approx 40$ `T9` blowups from `57/300` to `0/300`, `ATP2B4_T` `null_fp005: 18 -> 0`).
  - Added sibling-clone dedup, exact `within_clone`/`cross_arm` clone bootstraps (`Petljak`), exact within-stratum hypergeometric permutations + `C>A` vs `C>T+C>G` subtype split (`Zou`). All scripts re-run cleanly.

- **Decision / Stone's Throw Pause:**
  - `v0.2` has cleared every major biological and statistical gate (`Petljak` LOF+GOF causal proof, `Zou` `6×` small-$N$ rescue, `RFD` template polarity, `SBS5` + `chr22` `RC-even` vs `RC-odd` geometric dichotomy). Ready for either a brief Stone's Throw check on `DEV` or immediate freeze & self-submission of **`docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_1.md`** to Claude Fable for **`AUDIT 1`** (prior to touching `VAL_DEV`!).

---

## Entry 003 — 2026-12-04 — `[03_weft_repair] v0.2b` — Stone's Throw Generalization Exploration & Initial Freeze for `AUDIT 1`

> **[HISTORICAL LOG — SUPERSEDED BY ENTRY 004 (`AUDIT 1`, Pass 2–3)]:** The `"Universal Human Pyr>G Law"` framing (`T03-S3`), `"exact-0.0-APOBEC"` wording & `D=765/694` specimen-vs-donor labels (`T03-S7`), marginal `Z_odd` (`T03-S4`), and ad-hoc Pass-1 cluster/sandwich numbers (`T03-S2`) below are **SUPERSEDED** by Entry 004 (`v02b` overhaul with committed `donor × tri`, conditional `Z_odd|RC_even6` & `Z_odd|all8`, donor-cluster & 50-kb sandwich SEs, and complete contrast families). See Entry 004 and `STATUS.md` for current verified claims.

- **Hypothesis Tested (Stone's Throw Pause):** Prompted by `Petljak REV1_KO` retaining `23.8%` `C>G` with intact `(+2,+3)` ($\gamma = +0.84$) and `Petljak VCN C>G vs C>T` ($Z = +2.83$), tested whether our frozen PCAWG `DEV` `SBS13-vs-SBS2` `(+2,+3)` strand-polar motif (`b_full` split into orthogonal `b_rc_odd` and `b_rc_even`) generalizes across non-APOBEC somatic `C>G`, shared nascent-dCMP-insertion `T>G` (`Pyr>G`), and human germline `1000G DEV chr22`.
- **Script & Artifact:** `workspaces/03_weft_repair/scripts/v02b_dev_cg_generalization.py` -> `results/v02b_dev_cg_generalization.json` (`N = 5,096,474` unique non-CpG non-repeat PCAWG `DEV` SNVs + `1000G DEV chr22` true non-CpG SNVs).
- **Headline Generalization Findings (all exact-0.0-APOBEC / exact-0.0-SBS17 donors verified by reviewer `1d792053`):**
  - **Zero-APOBEC PCAWG `DEV` `VCN` `C>G vs C>T` (`D = 765` donors, `820k vs 97k`):** $T_9 = 356.4$, $Z_{\text{full}} = +16.35$ (donor-clust `+11.71`, $\cos = +0.83$), `Z_odd | RC_even_6df = +5.82` (donor-clust `+5.62`). Replicates in pure `SBS5 VCN` ($Z_{\text{full}} = +12.29$) and `SBS40 VCN` ($Z_{\text{full}} = +4.75$).
  - **Zero-APOBEC, Zero-SBS17 PCAWG `DEV` `T>G` (`D = 694` donors):**
    - `T>G vs T>A` (`337k vs 177k`): $T_9 = 220.9$, $Z_{\text{full}} = +9.76$ (donor-clust `+4.39`), **`Z_odd | RC_even_6df = +12.06` (donor-clust `+6.52`, `Z_even = +2.10` — dominated by pure `RC-odd`!)**; pure `SBS5 T>G vs T>A` $Z_{\text{odd}} = +4.47$; pure `SBS40 T>G vs T>A` $Z_{\text{odd}} = +4.83$.
    - `T>G vs T>C` (`573k vs 177k`): $T_9 = 456.7$, $Z_{\text{full}} = +17.35$ (donor-clust `+9.64`, $\cos = +0.76$), `Z_odd | RC_even_6df = +6.00` (donor-clust `+4.27`). Including `SBS17b` amplifies this to $Z_{\text{full}} = +42.66, Z_{\text{odd}|\text{even}} = +34.20, \cos = +0.90$!
  - **Human Germline `1000G DEV chr22` (`751–752` 50-kb blocks):**
    - `VCN C>G vs C>T` (`89k vs 28k`): $T_9 = 138.8$, $Z_{\text{full}} = +9.46$ (50-kb sand `+8.75`, $\cos = +0.82$), **`Z_odd | RC_even_6df = +5.98` (50-kb sand `+5.87`)**.
    - `ALL T>G vs T>C` (`84k vs 25k`): $T_9 = 69.2$, $Z_{\text{full}} = +6.81$ (50-kb sand `+6.62`, $\cos = +0.75$), **`Z_odd | RC_even_6df = +3.60` (50-kb sand `+3.59`)**.
- **Pre-Freeze Internal Review (`1d792053-b97c-4cf8-b696-0d5697c8805c`):** **PASS — 0 bugs found.** Independently verified zero held-out access, exact coordinates (`5,000/5,000` MAF `ctx[10]==ref`), exact `b_odd @ b_even = 1.6e-18`, exact conditional `Z_odd | RC_even_6df`, donor-clustered & 50-kb block-sandwich robustness, and exact `0.0` `SBS2+SBS13`/`SBS17` in filtered specimens.
- **Decision:** **FREEZE `v0.2b` CANDIDATE & SELF-SUBMIT FOR CLAUDE FABLE `AUDIT 1`** (`docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_1.md`). Hold `VAL_DEV` (`PCAWG validation` + `1000G chr18`) and `VAULT_FINAL` (`nonPCAWG` + `1000G chr20`) sealed until `AUDIT 1` clears!


---

## Entry 004 — `AUDIT 1`, Pass 2 Remediation (`v0.2b-pass2`, `T03-S1`–`T03-S19`) — 2026-12-04

- **Trigger:** Claude Fable `AUDIT 1`, Pass 1 (`T03-S1`–`T03-S11`, verdict **NO-GO**) + Follow-Up Addendum (`T03-S12`–`T03-S19`, commit `8071914`). O.J.R. authorized Pass-2 remediation on all 19 steers with 4 scoped partial waivers (`T03-S5` somatic `umap k50`/RT/isochore/`ΔLL` since somatic `v02b` stays `DEV`-only exploratory; `T03-S8` new real-data oracle-fail; `T03-S10` Xena snapshot since `n=11` RNA-seq is dropped per `T03-S11`; `T03-S18` re-tuning synthetic oracle-fails to `>0.30`).
- **Engine & Protocol Fixes:**
  1. **`weft_phys.py` (`T03-S12`):** Moved `eigvals[-1] <= MIN_EIG_FLOOR (1e-12)` guard *before* `np.linalg.pinv` in both `score_and_fisher_2sample` and `score_and_fisher_factorial_dd`, and harmonized `PINV_RCOND = 1e-3` across all 4 functions (`score_and_fisher_*`, `project_subspace_test`, `conditional_subspace_test`). Confirmed `2.86 × 10^12` sparse-table explosion is eliminated while preserving exact `< 6.9e-16` / `2.66e-14` / `2.22e-16` algebraic identities.
  2. **`splits/SPLIT_PROTOCOL.md` (`T03-S1`, `S10`, `S19`):** Locked SHA256 checksums + canonical URLs/DOIs for Petljak, Zou, and OK-Seq BigWig inputs; committed the **`WEFT v1` Burned-Claims Ledger** (explicitly marking `SBS2 vs SBS13` unfactored `T9` on PCAWG `validation` and `nonPCAWG` as burned/non-confirmatory) and a **strictly non-burned 6-hypothesis `VAL_DEV` pre-registration plan (H1–H6)**.
- **Script Reruns & Key Corrections (Strictly `DEV` Only; `VAL_DEV` & `VAULT_FINAL` 100% Untouched):**
  - **`v01_synth_weft_phys.py` (`T03-S18`):** Kirchhoff 7-step null bumped to `R = 2,000` (`joint_7df λ = 0.9949, FPR = 0.0535`; `pooled_1df λ = 1.0284, FPR = 0.0550`); exact factorization saved (`4.653× = 1.323× [9→1 df] × 2.771× [378→1 pairs] × 1.270× [2→1 tail]`).
  - **`v01_pcawg_sbs2_vs_sbs13_dev.py` & `v01_killgate_a0_sbs5_and_chr22.py` (`T03-S6`, `S7`, `S8`):** Added causal-triangle donor-cluster bootstraps (`SBS13 C>G vs C>A`: `Z_cluster_insample = +12.60`, `T_cond(RC_odd|even) = 130.36`; drop top-2 `Z_cluster = +11.78`, `T_cond = 42.33`; `C>A vs C>T`: `Z_cluster = -1.37`, `T_cond = 4.84`); saved `SBS5` sharpening ratios (`0.672×` `C>T`, `2.310×–4.376×` transversions) in JSON and labeled `SBS5` ctrl-vs-ctrl as a calibration check.
  - **`v02_petljak_causal_ko.py` (`T03-S15`, `S16`, `S17`, `S19`):** Verified `S1`/`S8` SHA256s; saved `cohort_totals` (`194` clones, `125,930` SNVs); added conditional `T_cond(RC_odd|even)` & `T_cond(RC_even|odd)` to every contrast; added missing clone bootstraps (`REV1_KO Z_clone = +4.21`, `REV1_intact C>A vs C>T Z_clone = +3.12`, `REV1_intact repeat-masked Z_clone = +8.57`, `UNG-GFP C>G vs C>T +2.25 / C>G vs C>A +1.92 / C>T vs WT -3.00 / pooled vs pooled -0.75`, and all 6 `+2..+7` pairs `Z_clone ∈ [+3.23, +14.12]`). Disclosed `REV1_KO` `dd vs WT` 95% CI `[-0.5126, +0.5878]` and `RC-odd` attenuation (`T_cond(RC_odd|even) = 3.18, p = 0.365` vs `WT` `23.45`), `UNG2_KO vs WT`-only `Z_clone = +1.07`, and `NEG_CTRL_VCN` `100% RC-even` (`T_cond(RC_odd|even) = 0.54, p = 0.910`).
  - **`v02_zou2021_lowdf_rescue.py` (`T03-S12`, `S13`, `S14`, `S15`, `S19`):** Verified `ZOU_SUBS` SHA256; interleaved `unpaired_ctrl_null` across chromosomes & thresholded on `p_T9` (`df_eff > 0`) with explicit `N >= 300` asymptotic-9-df reliability flag; withdrew `"6.0×"` in favor of matched-$\alpha$ rescue (`2.00×–2.67×` 1-sided / `1.50×–2.00×` 2-sided across 35 bio pairs); reported pre-specified `ATP2B4` (`2/11`, `SBS18 (+2,+3) Z = +3.999`, `8/8` subclones) and direct `OGG1 vs ATP2B4` null (`Z = -0.239, p = 0.811`) plus subclone LOSO consistency (`OGG1 (+2,+3) loso_min = +2.78`, `MSH6_T (2,4) +3.51`, `PMS2_T (2,4) +2.22`, `MLH1_T (2,5) +2.28`).
  - **`v02_pcawg_dev_rfd_and_expr.py` (`T03-S10`, `S11`):** Verified BigWig SHA256s; saved `lag_sign = +1` & OK-Seq convention verification; added 95% CIs on `Δγ_lag-lead` (`[-0.0376, +0.2388]` HeLa; `[-0.0922, +0.2777]` Consensus) & `T_cond(RC_odd|even)`; removed live Xena call (`n=11` RNA-seq dropped from claims).
  - **`v02b_dev_cg_generalization.py` (`T03-S2`, `S3`, `S4`, `S5`, `S7`):** Full overhaul with `donor × tri` stratification, donor-cluster bootstrap SEs (`B=200`), `tri × GC-quintile`, exact `Z_odd | RC_even6` AND `Z_odd | all8`, 50-kb block sandwich + `tri × 1-Mb` / `tri × GC-quintile` on `chr22`, complete contrast families (`C>A vs C>T`, `T>A vs T>C`), and 2-sided Holm/BH multiplicity control. Withdrew `"universal Pyr>G / dCMP-insertion"` framing; restated honestly as a transition (`C>T`/`T>C`) vs transversion (`C>G`/`C>A`, `T>G`) `RC-odd` separation outside APOBEC, retaining somatic `v02b` as `DEV`-only exploratory and pre-registering only `chr18` germline `VCN C>G` & `C>A vs C>T` for `VAL_DEV`.
- **Parity Verification (`T03-S15`):** Committed `scripts/verify_audit1_pass2_parity.py` (historical note `T03-S27`: Pass-2 verifier was a JSON regression check against typed literals; upgraded in Pass 3 & `AUDIT 2` to also token-check `STATUS.md`, handoffs, and `v03_val_dev_confirmatory.json`).


---

## Entry 005 — `AUDIT 1`, Pass 3 & Pass 4 Protocol Lock (`v03_val_dev_confirmatory.py`, `T03-S20`–`T03-S26`) — 2026-12-04

- **Pass 3 (`e846ccd`) & Claude Fable Verdict:** All Pass-1/Pass-2 steers (`S1`–`S24`) were verified and cleared, all `DEV` JSONs reproduced bit-for-bit from `git archive e846ccd`, and `VAL_DEV` was confirmed physically sealed. Only **one gating steer (`T03-S25`)** remained: upgrading H3's TOST equivalence SE from model SE (`0.0705`) to donor-cluster conservative SE (`max(se_model, se_donor_jackknife_cr1)`), plus optional `T03-S26` one-shot hygiene riders.
- **Pass 4 Diff-Only Fixes (`v03_val_dev_confirmatory.py`, re-locked `SHA256: 1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee`):**
  1. **`T03-S25` (H3 donor-cluster CR1 SE):** Implemented exact delete-1 donor jackknife over all $K = 91$ donors in the `dd` (`se_donor_jackknife_cr1 = 0.0921` vs `se_model = 0.0705`, `se_conservative = 0.0921`). On `DEV`: $\Delta\gamma = +0.1006 \pm 0.0921$, 95% CI `[-0.0799, +0.2811]`, TOST $|\Delta\gamma| < 0.30$ **`p_holm = 0.01519` (PASS)**.
  2. **`T03-S26` (all 7 hygiene riders):** Exact $2^K$ donor sign-flip enumeration when $K_{\text{inf}} \le 20$ (`H1a` exact $2^{14}$ `p = 6.104e-5`), co-reported `K_eff` (`4.9` / `4.76`) & `n_pos_donors` (`14/14` / `6/14`), analytic CR1 docstring fix, one-sided H1b wording (`γ < +0.25`), safe `K_inf < 2` pre-registered FAIL dict, one-shot no-overwrite guard + runtime SHA256 logging of `MAF_GZ`/`PROB_CSV`/`vcf_gz` on execution, and explicit `"unclustered_model_chi2"` tag on H2a/H2b.
  3. **`DEV` Dry-Run (`results/v03_dev_dryrun_confirmatory.json`, `124.04s`):** **9/9 pre-registered tests PASS** (`H1a`, `H1b`, `H2a`, `H2b`, `H3`, `H4a`, `H4b`, `H5a`, `H5b`).
- **Status:** Ready for diff-only `AUDIT 1`, Pass 4 clearance -> one-shot `VAL_DEV` unseal via `v03_val_dev_confirmatory.py --split val_dev --confirm-audit1-go`.


---

## Entry 006 — `VAL_DEV` One-Shot Confirmatory Replication (**9 / 9 PASS**) & `AUDIT 2` Submission — 2026-12-04

- **Authorization:** Claude Fable `AUDIT 1`, Pass 4 (`AUDIT_LOG.md` L1322–1382, verdict **GO** at `9c816cb`, `v03_val_dev_confirmatory.py` `SHA256: 1eec3f695b29b1b6ce0f2e4e7d866b0218afdd2da8464991593bb1ed0a59d7ee`) + explicit O.J.R. authorization.
- **Execution (One-Shot, Unedited):** Ran `python3 -u workspaces/03_weft_repair/scripts/v03_val_dev_confirmatory.py --split val_dev --confirm-audit1-go` (`47.8s`). Committed `results/v03_val_dev_confirmatory.json` and `results/v03_val_dev_confirmatory.log` unedited. Runtime SHA256s match `DEV` bit-for-bit (`MAF 64727fff...`, `PROB_CSV 4c4939f0...`); `1000g_30x_chr18.annotated.vcf.gz` recorded as `a7e90d65b28bb1bed82f757458d032126651fe866212e8712f934fe8b0d0fcfb`. **`VAULT_FINAL` (`nonPCAWG`, `chr20`) remains 100% physically sealed.**
- **Results (9 / 9 Pre-Registered Primary Tests PASS at Holm-Bonferroni $\alpha = 0.05$ within each family):**
  - **Family 1 — PCAWG `validation` (`81` disjoint donors, `96,336` canonical APOBEC SNVs) — 5 / 5 PASS:**
    - **H1a (`SBS13 C>G vs SBS13 C>A` `(+2,+3)`):** exact $2^{12}$ donor sign-flip **`p_signflip = 4.883e-4`** (`11/12` donors positive, `K_inf = 12`, `K_eff = 3.40`); $\hat\gamma = +0.8242 \pm 0.0639$ (`t_11 = 12.899`, `p_1s_t = 2.758e-8`, **`p_holm = 8.274e-8`**; unclustered `T9 = 179.79`, `T_cond(RC_odd|even) = 88.23`, `p = 5.254e-19`) — **PASS**.
    - **H1b (`SBS13 C>A vs SBS2 C>T` `(+2,+3)`, one-sided $\gamma < +0.25$):** `K_inf = 12`, `T9 = 9.79`, `T_cond = 2.92`, $\hat\gamma = -0.0055 \pm 0.0638$ (`CI [-0.1460, +0.1350]`, `p_upper_lt_025_t = 1.039e-3`, **`p_holm = 0.002078`**; establishes strictly $\gamma < +0.25$) — **PASS**.
    - **H2a (`T_cond(RC_odd_3df | RC_even_6df)`, unclustered model $\chi^2_3$):** `T = 307.54`, **`p_holm = 9.304e-66`** — **PASS**.
    - **H2b (`T_cond(off_6df | diag_3df)`, unclustered model $\chi^2_6$):** `T = 408.20`, **`p_holm = 2.410e-84`** — **PASS**.
    - **H3 (`OK-Seq HeLa RFD`, fixed `lag_sign = +1`, TOST $|\Delta\gamma| < 0.30$):** `81` donors, `1.437×` lagging enrichment, $\Delta\gamma = -0.1407 \pm 0.0715$ (`se_jack = 0.0673`, 95% CI `[-0.2808, -0.0006]`), lower-margin TOST **`p_tost = p_holm = 0.01293`** — **PASS** *(sign reversed vs `DEV` `+0.1006`, between-split `z ≈ 2.07`, nominal CI excludes 0; claim strictly limited to $|\Delta\gamma| < 0.30$ bounded)*.
  - **Family 2 — 1000G 30x `chr18` (same individuals, independent chromosome; `1,097,437` PASS repeat-masked non-CpG SNVs, `1,496` 50-kb blocks) — 4 / 4 PASS:**
    - **H4a (`(-5,-4)` biophysical `dG+Roll+Twist`):** `T_3_sand = 44.26` (**`p_holm = 1.329e-9`**), `T_cond(RC_even|odd) = 58.59 > T_cond(RC_odd|even) = 3.95` — **PASS**.
    - **H4b (`(-5,-3)` palindromic):** `T9_sand = 103.27` (**`p_holm = 1.028e-17`**), `T_cond(RC_even|odd) = 100.85 > T_cond(RC_odd|even) = 11.91` — **PASS**.
    - **H5a (`VCN C>G vs C>T` `(+2,+3)`):** `Z_odd|RC_even6_sand = +6.72` (**`p_holm = 3.692e-11`**) — **PASS**.
    - **H5b (`VCN C>A vs C>T` `(+2,+3)`):** `Z_odd|RC_even6_sand = +8.84` (**`p_holm = 3.955e-18`**) — **PASS**.
    - *(Secondary non-confirmatory `VCN C>G vs C>A`: `Z_sand = -1.47, p = 0.1415` — not significant, no pre-registered equivalence margin.)*
- **Decision:** Freeze and submit [`docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_2.md`](../../docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_2.md) to Claude Fable for **`AUDIT 2`** -> **`AUDIT 2` VERDICT: GO** (conditional on `VAULT_FINAL` pre-unseal check; `docs/audit/AUDIT_LOG.md` L1505–1610; zero `[BLOCKING]` steers; 3 `[WORDING]` steers `T03-S28`–`S30` resolved above and in `STATUS.md`).


---

## Entry 007 — Post-`AUDIT 2` Exploratory LOO-Radon Hairpin Check (`DEV`) & `VAULT_FINAL` Pre-Registration (`v04_vault_final_confirmatory.py`) — 2026-12-04

- **`AUDIT 2` Clearance:** Claude Fable issued **`AUDIT 2`: GO** (conditional on `VAULT_FINAL` pre-unseal check; `docs/audit/AUDIT_LOG.md` L1505–1610; zero `[BLOCKING]` steers; 3 `[WORDING]` steers `T03-S28`–`S30` resolved in `STATUS.md` and Entry 006 above).
- **Exploratory Post-`AUDIT 2` Cross-Feed Check (`07_weft_radon` LOO-Radon Hairpin Operator, `DEV` ONLY):**
  - Ran `scripts/v03_exp_radon_apobec_hairpins.py` -> `results/v03_exp_radon_apobec_hairpins.json` (`34.04s`, PCAWG `discovery` ONLY; zero `VAL_DEV`/`VAULT_FINAL` I/O).
  - Under `markov_buf = 1`, confirmed selection-free `A3A (YTCA)` ssDNA hairpin closure (`Z_WC = +3.89`, loop centers `c = 28/29`) vs `A3B (RTCA)` (`Z_WC = -2.35`).
  - Crucially for `WEFT-Repair`: `SBS2 vs SBS13` differential hairpin (`dd`) across `s = 3..10` is tiny (`|Z| <= 1.52` at `mb = 1`), confirming that upstream ssDNA hairpin geometry is shared between `SBS2` and `SBS13` and does not confound our `+2..+8` `RC-odd` post-lesion repair asymmetry.
- **Pre-Unseal `nonPCAWG` WGS Schema Bridge Validation (`DEV` & `VAL_DEV` ONLY — Zero `VAULT_FINAL` I/O):**
  - Inspected parent schema `/home/oliver/code/WEFT/benchmarks/a1_nonpcawg_extract.py` (read-only) and ran `scripts/v04_validate_nonpcawg_schema_on_pcawg.py` -> `results/v04_nonpcawg_schema_validation_on_pcawg.json` (`98.68s`).
  - Emulated `nonPCAWG` WGS pipeline (Bayes posterior `P >= 0.70` + `Accuracy >= 0.70` + `sum(SBS43..60) <= 5%` + `hg19` 21-bp uppercase soft-mask + `min_dist >= 10 bp`) matches official PCAWG posteriors at **`recall = 1.000`**, **`precision = 0.9655`** (`DEV`) / **`0.9464`** (`VAL_DEV`), and reproduces `H1a` $\hat\gamma = +0.9177$ vs $+0.9259$ (`DEV`) and $+0.8014$ vs $+0.8242$ (`VAL_DEV`), `K_inf = 14 / 12`, `H1b = -0.0999 / +0.0111`, `H2a = 240.22 / 292.55`, `H2b = 397.06 / 400.41`.
- **Frozen `VAULT_FINAL` Pre-Registration (`v04_vault_final_confirmatory.py`):**
  - Locked `scripts/v04_vault_final_confirmatory.py` (`SHA256: dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6`) in `splits/SPLIT_PROTOCOL.md` §3C & §6 (keeping `v03_val_dev_confirmatory.py` `1eec3f69...` byte-identical).
  - Verified: (1) `--split vault_final` without `--confirm-audit2-preunseal-go` fails immediately with `SEALED`; (2) `--split dev` and `--split val_dev --confirm-audit1-go` reproduce `v03_dev_dryrun_confirmatory.json` and `v03_val_dev_confirmatory.json` with **0 JSON differences** (excluding `runtime_sec`); (3) `verify_audit1_pass2_parity.py` passes **105/105**.
- **Status:** Ready for Claude Fable pre-unseal check (`docs/audit/HANDOFF_03_WEFT_REPAIR_VAULT_PREUNSEAL.md`) prior to one-shot `VAULT_FINAL` execution (`AUDIT 3`).


---

## Entry 008 — `VAULT_FINAL` One-Shot Confirmatory Replication (**9 / 9 PASS**) & `AUDIT 3` Submission — 2026-12-04

- **Authorization:** Claude Fable `VAULT_FINAL` Pre-Unseal Check (`docs/audit/AUDIT_LOG.md` L1699–1743, verdict **GO** at `e5e9b5e`, `v04_vault_final_confirmatory.py` `SHA256: dd04cabee5ccd609eac7fc8e2d2fd4c1fa8a6ccd320a5457d10d75f4813eaff6`) + explicit O.J.R. authorization.
- **Execution (One-Shot, Unedited, Zero `--out-path`):** Ran `python3 -u workspaces/03_weft_repair/scripts/v04_vault_final_confirmatory.py --split vault_final --confirm-audit2-preunseal-go 2>&1 | tee workspaces/03_weft_repair/results/v04_vault_final_confirmatory.log` (`61.97s`). Committed `results/v04_vault_final_confirmatory.json` and `results/v04_vault_final_confirmatory.log` unedited, with zero subsequent reads of `nonPCAWG` or `chr20`. Runtime input SHA256s recorded in JSON: `WGS_Other.20180413.simple.gz` (`38a5bb23...`), `nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv` (`8dcb1f15...`), `sigProfiler_SBS_signatures_2019_05_22.csv` (`511dc55b...`), `1000g_30x_chr20.annotated.vcf.gz` (`60fef2bb...`).
- **Results (9 / 9 Pre-Registered Primary Tests PASS at Holm-Bonferroni $\alpha = 0.05$ within each family — 27 / 27 across `DEV` -> `VAL_DEV` -> `VAULT_FINAL`):**
  - **Family 1 — `nonPCAWG` WGS `hg19` (`307` external samples [cluster unit = sample], `367,933` canonical APOBEC SNVs) — 5 / 5 PASS:**
    - `qc_counts`: `n_excluded_pcawg_overlap = 149`, `n_excluded_low_accuracy_lt070 = 13`, `n_excluded_artifact_sig_gt5pct = 114` *(conservatively includes MMR `SBS44`)*, `n_ref_ok = 1,198,399`, `n_ref_mismatch = 46`.
    - **H1a (`SBS13 C>G vs SBS13 C>A` `(+2,+3)`):** `K_inf = 78` samples (`K_eff = 19.18`, **`71/78` samples positive**), `T9 = 587.48`, `T_cond(RC_odd|even) = 204.07` (`p = 5.56e-44`), $\hat\gamma = +0.6375 \pm 0.0278$ (`t_77 = 22.971`, **`p_holm = 5.058e-36`**, MC sign-flip `B=2000` `p = 4.998e-4`, 95% CI `[+0.5823, +0.6928]`) — **PASS**.
    - **H1b (`SBS13 C>A vs SBS2 C>T` `(+2,+3)`, one-sided $\gamma < +0.25$):** `K_inf = 77` samples (`K_eff = 18.32`, `47/77 > 0`), $\hat\gamma = +0.1052 \pm 0.0259$ (95% CI `[+0.0536, +0.1567]`, **`p_upper_lt_025_t = p_holm = 1.681e-7`**; establishes strictly $\gamma < +0.25$; note modest positive non-zero component `p_2s = 1.177e-4`, ~1/6 of `H1a`, consistent with `Petljak 2022` `REV1_intact C>A vs C>T`) — **PASS**.
    - **H2a (`T_cond(RC_odd_3df | RC_even_6df)`, unclustered model $\chi^2_3$):** `T = 798.25`, **`p_holm = 4.14e-172`** — **PASS**.
    - **H2b (`T_cond(off_6df | diag_3df)`, unclustered model $\chi^2_6$):** `T = 1399.65`, **`p_holm = 1.439e-298`** — **PASS**.
    - **H3 (`OK-Seq HeLa RFD`, fixed `lag_sign = +1`, TOST $|\Delta\gamma| < 0.30$):** `307` samples, `1.54×` lagging enrichment (`137,161` lag vs `89,067` lead), $\Delta\gamma = -0.0356 \pm 0.0366$ (`se_jack = 0.0362`, 95% CI `[-0.1074, +0.0361]` straddling 0), **`p_tost = 2.523e-13`**, **`p_holm = 5.046e-13`**, `secondary_2s_p_zero = 0.3301` — **PASS**.
  - **Family 2 — 1000G 30x `chr20` (third same-individual, independent chromosome; `785,829` PASS repeat-masked non-CpG SNVs, `1,225` 50-kb blocks) — 4 / 4 PASS:**
    - **H4a (`(-5,-4)` biophysical `dG+Roll+Twist`):** `T_3_sand = 22.66` (**`p_holm = 4.765e-5`**), `T_cond(RC_even|odd) = 42.18 > T_cond(RC_odd|even) = 7.51` — **PASS**.
    - **H4b (`(-5,-3)` palindromic):** `T9_sand = 105.98` (**`p_holm = 3.857e-18`**), `T_cond(RC_even|odd) = 89.67 > T_cond(RC_odd|even) = 26.55` — **PASS**.
    - **H5a (`VCN C>G vs C>T` `(+2,+3)`):** `Z_odd|RC_even6_sand = +7.05` (**`p_holm = 5.493e-12`**) — **PASS**.
    - **H5b (`VCN C>A vs C>T` `(+2,+3)`):** `Z_odd|RC_even6_sand = +6.95` (**`p_holm = 7.488e-12`**) — **PASS**.
    - *(Secondary non-confirmatory `VCN C>G vs C>A`: `Z_sand = +0.27, p = 0.7886` — not significant, no pre-registered equivalence margin.)*
- **`T03-S31` Disclosures Completed:** (1) exact one-shot run without `--out-path` + unedited JSON/log committed; (2) `nonPCAWG` cluster unit is **sample** (multi-sample donor multiplicity not separately parsed to avoid re-opening `nonPCAWG`); (3) `ARTIFACT_SIGS = SBS43..60` conservatively includes MMR `SBS44`; (4) pre-unseal bridge used EM-inferred $W$ (`DEV` in-sample `0.9655`, `VAL_DEV` out-of-sample `0.9464`) while `VAULT_FINAL` used real COSMIC v3 CSV (`511dc55b...`), all `qc_counts` reported (Bayes key count not separately serialized by `v04`); (5) `SPLIT_PROTOCOL.md` §6 updated to cite Claude Fable's `scratchpad/smoke_v04.py`.
- **Decision:** Freeze and submit [`docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_3.md`](../../docs/audit/HANDOFF_03_WEFT_REPAIR_AUDIT_3.md) to Claude Fable for final **`AUDIT 3`** confirmation & promotion clearance!


---

## Entry 009 — Track `P3-A`: Selection-Free Human Trio DNMs & Independent-Individual Germline (`deCODE 2025`, `CEPH 2019`, `HGDP 929 chr21`) — 2026-12-06

- **Pre-Registration:** Committed and pushed prior to execution in [`splits/P3A_GERMLINE_PREREG.md`](splits/P3A_GERMLINE_PREREG.md) (commit `df56b39`, `2026-12-06 15:53:11 UTC`), locking `scripts/p3a_germline_dnm_hgdp_confirmatory.py` (`SHA256: ee8c00cb7146b891f82d16a619ed1bd0ffebee3444a3f11c908f595f4b3517aa`), `results/v01_frozen_dev_sbs2_sbs13_template.json` (`9e0430e2...`), and all 5 input SHA256s in `scratch/p3a_germline/`.
- **Execution (One-Shot):** `python -u scripts/p3a_germline_dnm_hgdp_confirmatory.py --confirm-prereg 2>&1 | tee results/p3a_germline_dnm_hgdp_confirmatory.log` (`441.81s`, zero reference mismatches across all three cohorts).

### Primary Confirmatory Results (**8 / 12 PASS** across 3 Families; Holm-Bonferroni $\alpha = 0.05$ within each family)

| Family | Cohort (Build, `N` non-CpG SNVs, `n_ref_mismatch`) | `H4a` `(-5,-4)` `T_3_sand` (`RC-even > odd`, `p_holm`) | `H4b` `(-5,-3)` `T9_sand` (`RC-even > odd`, `p_holm`) | `H5a` `VCN C>G vs C>T` `Z_sand` (`p_holm`) | `H5b` `VCN C>A vs C>T` `Z_sand` (`p_holm`) | Family Verdict |
|---|---|---|---|---|---|---|
| **`P3A-1`** | `deCODE 2025` DNMs (`GRCh38`, `206,639`, `0` mis) | `34.64` (`52.02 > 13.00`, **`5.812e-7`**) | `43.30` (`42.82 > 3.53`, **`5.697e-6`**) | `+2.73` (**`0.00635`**) | `+4.50` (**`1.383e-5`**) | **4 / 4 PASS** |
| **`P3A-2`** | `CEPH 2019` DNMs (`hg19`, `9,372`, `0` mis) | `1.43` (`7.98 > 3.24`, `1.0`) | `3.70` (`4.24 > 1.89`, `1.0`) | `+1.52` (`0.3849`) | `+1.82` (`0.276`) | **0 / 4 PASS** |
| **`P3A-3`** | `HGDP 929 chr21` (`GRCh38`, `310,079`, `0` mis) | `27.07` (`31.62 > 3.26`, **`1.136e-5`**) | `59.34` (`42.48 > 18.31`, **`7.172e-9`**) | `+4.34` (**`1.446e-5`**) | `+4.75` (**`6.096e-6`**) | **4 / 4 PASS** |

### Pre-Registered Secondary Findings & Honest Caveats
1. **`deCODE 2025` Parent-of-Origin & Mechanisms:**
   - Both `maternal` (`20,269` SNVs) and `paternal` (`80,490` SNVs) DNMs show positive `VCN (+2,+3)` `RC-odd` scores (`H5a`: `+0.79` mat / `+1.74` pat; `H5b`: `+2.32, p = 0.0202` mat / `+3.78, p = 1.575e-4` pat), and the direct `mother vs father` 2×2 factorial `dd` is null (`CG vs CT` `T9_dd = 5.02, p = 0.8325, Z_dd = +0.60`; `CA vs CT` `T9_dd = 3.54, p = 0.9389, Z_dd = +0.57`), indicating shared maternal/paternal post-lesion `RC-odd` epistasis.
   - `non-oNCO` (`180,605` SNVs) cleanly retains `H5a` (`Z = +2.29, p = 0.0220`) and `H5b` (`Z = +3.83, p = 1.286e-4`); `oNCO ±5 kb` (`26,034` SNVs) is consistent in sign (`Z = +1.37` / `+1.62`, pooled transversions `Z = +1.90, p = 0.0571`).
   - Removing the `min_dist >= 10 bp` proband filter leaves results virtually unchanged (`209,379` SNVs; `H5a Z = +2.57`, `H5b Z = +4.60`).
   - *Technical disclosure:* `proband_cluster_cr1` is **not evaluable** (`h5a` `K_eff = 2.87e-14`, `h5b` `K_eff = 5.04e-14`) due to per-chromosome `(proband × chrom × tri)` stratification inside `add_chromosome` combined with unpatched `h_arr > 0.0` dust admission; the 50-kb block sandwich remains the valid primary inference.
2. **`CEPH 2019` Power & Pooled Transversion Check:**
   - With `9,372` usable DNMs (22× smaller than `deCODE 2025`), `CEPH 2019` is underpowered for the 4-test Holm family (`0/4`), though all 4 point estimates match direction (`RC-even > RC-odd` on `H4a`/`H4b`, `H5a Z = +1.52`, `H5b Z = +1.82`), and pre-registered pooled transversions `VCN (C>G + C>A) vs C>T` reach `Z_sand = +2.88` (`p = 0.003961`).
3. **`HGDP 929 chr21` Singleton (`AC == 1`) vs. Common (`AF >= 0.05`):**
   - `AC == 1` singletons (`137,694` SNVs across 929 unrelated individuals) preserve all four signals (`H4a T_3 = 15.14, p = 0.00170`; `H4b T9 = 37.80, p = 1.891e-5`; `H5a Z = +2.84, p = 0.00448`; `H5b Z = +2.26, p = 0.02354`). Note that `HGDP` `REF->ALT` is not ancestral-polarised (`A4-S11`), so `P3A-3` serves as confirmation in independent individuals on an unused chromosome (`chr21`), anchored biologically by the rare `AC == 1` singleton subset.
   - Common variants (`AF >= 0.05`, `36,855` SNVs) retain attenuated `H4a` (`8.66`), `H4b` (`19.90`), and `H5b` (`+2.18`), while `H5a` attenuates to `-0.61` (`p = 0.5412`, `CG vs CA` `Z = -2.08`), consistent with gBGC/selection dilution at high allele frequency and smaller `N`.
4. **Scientific Conclusion:** Replicates Family 2 in selection-free human trio DNMs (`deCODE 2025` **4/4 PASS**) and in 929 independent individuals on an unused chromosome (`HGDP chr21` **4/4 PASS**). *(Note: committed `p3a_germline_dnm_hgdp_confirmatory.json` contains 9 bare `Infinity` tokens from sparse `CEPH` secondary checks.)*


---

## Entry 010 — Track `P3-B`: Unburned Donor-Resolved Somatic WGS (`POG570`) + Multi-Lineage OK-Seq RFD + Matched RNA-seq (**4 / 5 PASS**) — 2026-12-06

- **Pre-Registration:** Committed and pushed prior to execution in [`splits/P3B_POG570_PREREG.md`](splits/P3B_POG570_PREREG.md) (`9de1751`, chromosome-streaming memory-optimization amendment `2f88b66`, `scripts/p3b_pog570_somatic_confirmatory.py` `SHA256: 2f115a0da2e404d53225bf707f756d9c375fe3d8839cfbf61ad9c5448be26c02`).
- **Execution (One-Shot):** `python -u scripts/p3b_pog570_somatic_confirmatory.py --confirm-prereg 2>&1 | tee results/p3b_pog570_somatic_confirmatory.log` (`448.31s`).
- **QC & Attribution (`hg19`, `569` donors):** `8,142,477` raw rows -> `3,404,015` `hg19` ref matches vs **`0` ref mismatches** (`4,032,160` repeat-masked, `69,415` `min_dist < 10 bp` dropped). Per-donor COSMIC v3 NNLS retained **`199 / 569`** donors (`369` excluded for true sequencing-artifact `SBS43,45..60 > 5%` [excluding `SBS44`], `1` `< 0.70` accuracy), yielding **`296,955`** Bayes-attributed APOBEC SNVs (`C>T = 153,156`, `C>G = 126,593`, `C>A = 17,206`).

### Primary Confirmatory Results (`Family P3B-1`, Holm-Bonferroni $\alpha = 0.05$ across 5 tests — **4 / 5 PASS**)

| Test | Contrast & Inference | Result | Holm `p` | Verdict |
|---|---|---|---|---|
| **H1a** | `SBS13 C>G vs SBS13 C>A` `(+2,+3)`, donor×tri, CR1+$t_{47}$ | `K_inf = 48` (`K_eff = 17.66`, `36/48 > 0`), $\hat\gamma = +0.1418 \pm 0.0364$ (`CI [+0.0685, +0.2150]`, `t_47 = 3.891`, MC `p = 0.001999`) | **`0.0003132`** | **PASS** |
| **H1b** | `SBS13 C>A vs SBS2 C>T` `(+2,+3)`, one-sided $\gamma < +0.25$ | `K_inf = 46` (`K_eff = 17.39`, `26/46 > 0`), $\hat\gamma = +0.0669 \pm 0.0328$ (`CI [+0.0008, +0.1330]`, `p_2s = 0.04755`) | **`1.959e-6`** | **PASS** |
| **H2a** | `SBS13 vs SBS2` `(+2,+3)` `T_cond(RC_odd_3df \| even)`, unclustered $\chi^2_3$ | `T = 334.99` (`177` donor×tri strata) | **`1.059e-71`** | **PASS** |
| **H2b** | `SBS13 vs SBS2` `(+2,+3)` `T_cond(off_6df \| diag)`, unclustered $\chi^2_6$ | `T = 383.09` (`177` donor×tri strata) | **`6.025e-79`** | **PASS** |
| **H3_constitutive** | `>= 3/4` OK-Seq (`IMR90`/`GM06990`/`K562`/`HeLa_S3`), TOST $\|\Delta\gamma\| < 0.30$ | `110` donors, `lag/lead = 0.992×` (`58,137` vs `58,597`), $\Delta\gamma = +0.2093 \pm 0.0787$ (`se_jack = 0.0787`, `CI [+0.0551, +0.3635]`, `p_zero = 0.007813`) | `0.1245` | **FAIL** |

### Secondary / Mechanistic Findings & Honest Disclosures
1. **Why `H3_constitutive` Missed & Individual-Lineage OK-Seq RFD:**
   - All 4 individual lineages show consistent positive lag-minus-lead $\Delta\gamma$ (`+0.11` to `+0.22`) and near-1:1 `lag/lead` ratios (`0.979×–0.998×`, far lower than PCAWG/nonPCAWG `1.49×–1.54×` due to lower APOBEC purity / broader background in `POG570`):
     - `IMR90` (normal diploid fibroblast): $\Delta\gamma = +0.1093 \pm 0.0537$ (`p_tost = 1.933e-4`, `p_zero = 0.04188`)
     - `HeLa_S3`: $\Delta\gamma = +0.1175 \pm 0.0456$ (`p_tost = 3.118e-5`, `p_zero = 0.00993`)
     - `K562`: $\Delta\gamma = +0.1872 \pm 0.0539$ (`p_tost = 0.01816`, `p_zero = 5.147e-4`)
     - `GM06990`: $\Delta\gamma = +0.2162 \pm 0.0542$ (`p_tost = 0.06093`, `p_zero = 6.563e-5`)
   - Requiring `>= 3/4` constitutive agreement cuts SNVs (`~58k/58k` vs `~90k/91k`), inflating `se_jack` to `0.0787`, while the positive shift (`+0.2093`, `p_zero = 0.0078`) pushes the upper CI to `+0.3635` past the `±0.30` TOST margin.
2. **Diagnosing `H1a` Magnitude Attenuation (`0.93 -> 0.82 -> 0.64 -> 0.14`) & `YTCA`/`RTCA`:**
   - In `POG570`, `H1a` direction replicates cleanly (`36/48` positive, `p_holm = 3.13e-4`), but magnitude drops to `+0.1418` (`Breast` `+0.1398` [`22` donors], `Non-Breast` `+0.1441` [`26` donors]).
   - Crucially, restricting strictly to canonical APOBEC trinucleotides doubles `H1a` (`YTCN` $\hat\gamma = +0.2829 \pm 0.0559$, `t_45 = 5.059`, `p_1s = 3.784e-6`; `RTCN` $\hat\gamma = +0.2737 \pm 0.0770$, `t_44 = 3.553`, `p_1s = 4.615e-4`), with **null `YTCN vs RTCN` `dd`** (`gamma_dd = +0.0156 ± 0.0400, Z = +0.39, p = 0.6964`; script omitted `+1 == A` filter), confirming purine/pyrimidine `-2` invariance and that dilution in non-canonical `TCN` background explains much of `POG570`'s lower `v1` `H1a` amplitude.
   - **Zero-NNLS Pure-`TCN` Fallback (`145` donors, `1,004,222` `TCN` SNVs):** Confirms all directional/subspace findings without COSMIC NNLS (`H1a` $\hat\gamma = +0.1009 \pm 0.0198, p = 5.272e-7$; `H1b` $\hat\gamma = +0.1097 \pm 0.0242, p_{\text{upper}} = 1.952e-8$; `H2a` `355.14`, `H2b` `387.13`).
3. **Matched Tumor RNA-seq (`94` donors with `>= 50` APOBEC SNVs; `48` `H1a`-informative):**
   - `UNG`, `REV3L`, `APOBEC3A`, `APOBEC3B` steady-state tumor mRNA TPM do not significantly modulate `H1a` $\hat\gamma_k$ or routing (`UNG` `rho = +0.0033`, `REV3L` `rho = +0.0489`). Only modest unadjusted correlations appear (`PRIMPOL` `rho = -0.2936, p = 0.00408`; `SMUG1` `rho = -0.2805, p = 0.00617`; `POLH` `rho_gamma = -0.3577, p = 0.01256`; `REV1` `rho_gamma = -0.2910, p = 0.04476`; `log2(A3A/A3B)` median-split `dd` `Z = -2.17, p = 0.0297`, `T_cond_RC_odd = 3.47, p = 0.3245`).


---

## Entry 010b — Track `P3-B` (`v2_strandfix`): `POG570` Corrected Minus-Strand Replication (**5 / 5 PASS**) — 2026-12-06

- **Root Cause & Post-Unblinding Corrected Rerun:** `v2_strandfix` is a **post-unblinding corrected rerun** (not a one-shot pre-registered run; the as-first-executed `v1` count is `4/5`, making Phase 3 `26/43` on initial execution vs `27/43` after fix). Inspecting `v1` (`9a8d849`) diagnosed a minus-strand bug on line 627 (`ric = (rb == "G")` instead of `ric = False`) from the failed `v1` `H3` (`0.992×` `lag/lead` ratio). That bug left minus-strand `G` mutation 20-bp flank windows un-reverse-complemented and failed to negate their RFD signs. Fixed `ric = False` + added strand-orientation unit assertion in `--dry-run-synth`, amended [`splits/P3B_POG570_PREREG.md`](splits/P3B_POG570_PREREG.md) (`83c926b`, `SHA256: 6ad44c09df92c61ddf306214c51f83eab7069499fb1aee3b75d1c93764f30918`), and ran `v2_strandfix` into `results/p3b_pog570_somatic_confirmatory_v2_strandfix.{json,log}` (`452.65s`; `v1` outputs retained untouched for audit provenance). *(Note: `per_donor_gamma` inside `YTCN_H1a`/`RTCN_H1a` admits dust donor scalars including `37862`, `18844`, `31369`.)*
- **Primary Confirmatory Results (`Family P3B-1`, Holm-Bonferroni $\alpha = 0.05$ across 5 tests — **5 / 5 PASS**):**

| Test | Contrast & Inference | `v2_strandfix` Result | Holm `p` | Verdict |
|---|---|---|---|---|
| **H1a** | `SBS13 C>G vs SBS13 C>A` `(+2,+3)`, donor×tri, CR1+$t_{47}$ | `K_inf = 48` (`K_eff = 17.67`, **`42/48 > 0`**), **$\hat\gamma = +0.6529 \pm 0.0385$** (`CI [+0.5754, +0.7304]`, `t_47 = 16.945`, MC `p = 0.0004998`) | **`1.793e-21`** | **PASS** |
| **H1b** | `SBS13 C>A vs SBS2 C>T` `(+2,+3)`, one-sided $\gamma < +0.25$ | `K_inf = 46` (`K_eff = 17.43`, `25/46 > 0`), $\hat\gamma = +0.0630 \pm 0.0374$ (`CI [-0.0122, +0.1382]`, `p_2s = 0.09864`) | **`9.008e-6`** | **PASS** |
| **H2a** | `SBS13 vs SBS2` `(+2,+3)` `T_cond(RC_odd_3df \| even)`, unclustered $\chi^2_3$ | `T = 815.86` (`177` donor×tri strata) | **`6.3e-176`** | **PASS** |
| **H2b** | `SBS13 vs SBS2` `(+2,+3)` `T_cond(off_6df \| diag)`, unclustered $\chi^2_6$ | `T = 1211.12` (`177` donor×tri strata) | **`9.37e-258`** | **PASS** |
| **H3_constitutive** | `>= 3/4` OK-Seq (`IMR90`/`GM06990`/`K562`/`HeLa_S3`), TOST $\|\Delta\gamma\| < 0.30$ | `110` donors, **`lag/lead = 1.952×`** (`77,188` vs `39,546`), $\Delta\gamma = -0.0496 \pm 0.0567$ (`se_jack = 0.0567`, `CI [-0.1607, +0.0615]`, `p_zero = 0.3817`) | **`9.008e-6`** | **PASS** |

- **Secondary Replication & Concordance:**
  - **All 4 OK-Seq lineages independently pass `|Δγ| < 0.30` TOST** (`1.55×–1.62×` lagging enrichment, all CIs straddling 0): `IMR90` (normal diploid fibroblast) `-0.0245 ± 0.0505` (`p_tost = 2.502e-8`), `GM06990` `+0.0767 ± 0.0438` (`p_tost = 1.682e-7`), `K562` `-0.0383 ± 0.0514` (`p_tost = 1.816e-7`), `HeLa_S3` `-0.0124 ± 0.0410` (`p_tost = 1.203e-12`).
  - **`H1a` matches `nonPCAWG` `VAULT_FINAL` (`+0.6375`) almost identically (`+0.6529`)** across both `Breast` (`+0.6237 ± 0.0512`, `20/22 > 0`) and `Non-Breast` (`+0.6903 ± 0.0518`, `22/26 > 0`), across both `YTCN` (`+0.6930 ± 0.0487, p = 5.825e-19`) and `RTCN` (`+0.5934 ± 0.0653, p = 4.725e-12`; `YTCN vs RTCN dd` `+0.0740 ± 0.0345, Z = +2.14, p = 0.032, T_odd = 4.94, p = 0.176`; script omitted `+1 == A` filter), and in zero-NNLS pure-`TCN` fallback (`145` donors, `1,004,222` SNVs: `H1a` `+0.4414 ± 0.0271, p = 9.973e-35`, `H1b` `+0.1898 ± 0.0175, p_upper = 3.799e-4`, `H2a` `802.34`, `H2b` `1320.45`).
  - **RNA-seq (`94` donors):** Steady-state donor `rho_gamma` is null (`UNG +0.099, p = 0.503`; `REV1 +0.047, p = 0.752`; `REV3L -0.027, p = 0.858`); `UNG` high-vs-low median-split `dd` shows `T_cond_RC_odd = 11.46, p = 0.00947` (`Z = +1.87, p = 0.0617`).


---

## Entry 011 — Track `P3-C`: Histologically Normal Epithelial APOBEC, Single-Molecule Duplex (`NanoSeq`), & Pan-Body LCM-WGS (**9 / 16 Primary PASS**) — 2026-12-06

- **Pre-Registration:** Committed and pushed prior to execution in [`splits/P3C_NORMAL_TISSUE_PREREG.md`](splits/P3C_NORMAL_TISSUE_PREREG.md) (`36bae39`, `2026-12-06 16:46:21 UTC`), locking [`scripts/p3c_normal_tissue_confirmatory.py`](scripts/p3c_normal_tissue_confirmatory.py) (`SHA256: e73cdfe63d1312fc82f43477c1d42dbe0685f07a78f3563743fcd8b9205a3a74`), `results/v01_frozen_dev_sbs2_sbs13_template.json` (`9e0430e2...`), and all 11 input SHA256s across `scratch/p3c_normal/`, `scratch/p3b_pog570/`, and `scratch/okseq_rfd/`.
- **Execution (One-Shot):** `python -u scripts/p3c_normal_tissue_confirmatory.py --confirm-prereg 2>&1 | tee results/p3c_normal_tissue_confirmatory.log` (`315.25s`, **`0` `hg19` reference mismatches across all 4 cohorts**: `302,009` + `71,455` + `13,189` + `161,549` ref matches vs `0` mismatches; `0` overlapping donors between `P3C-1A` and `P3C-1B`; *post-run donor audit disclosure:* `Wang 2023` shares `3` donors [`PD28690`, `PD43850`, `PD43851` inside `PD42565/PD43851`] with `Moore 2021` and `2` donors [`PD34200`, `PD37449`] with `Abascal 2021` across disjoint organs/contrasts — `Small intestine` was excluded from `Moore`, leaving zero organ or somatic-mutation overlap).

### Primary Confirmatory Results (**9 / 16 PASS** across 4 Cohorts; Holm-Bonferroni $\alpha = 0.05$ within each cohort)

1. **Family `P3C-1` (Normal-Tissue APOBEC `TCW` `(+2,+3)`, donor-deduped, frozen `DEV` `b_23`, `CR1 + t`):**
   - **`P3C-1A` (`Wang 2023` Normal Small Intestine Crypt WGS, `57` `APOBEC_positive` Normal crypts / `21` donors, `9,967` `TCW` SNVs [`C>T=4,334`, `C>G=3,222`, `C>A=2,411`]) — 3 / 4 PASS:**
     - `H1a` (`C>G vs C>A`): `K_inf = 21` (`K_eff = 6.97`, `14/21 > 0`), $\hat\gamma = +0.4152 \pm 0.1102$ (`CI [+0.1853, +0.6451]`, `t_20 = 3.767`, **`p_holm = 0.001212`**, MC `p = 0.004498`) — **PASS** *(caveat: `C>G:C>A = 3,222:2,411 = 1.3:1` vs `6.1:1` Lawson / `7.4:1` POG570, so most `C>A` is non-APOBEC `SBS18`; not a same-lesion causal triangle — rest interpretation on `Bio-NNLS` and direct `C>G vs C>T`)*.
     - `H1b` (`C>A vs C>T < +0.25`): $\hat\gamma = +0.3895 \pm 0.1143$ (`p_holm = 0.8818`) — **FAIL** (upfront-disclosed `SBS18` `C>A` contamination in normal small intestine `TCW`).
     - `H2a` (`T_cond(RC_odd | even)`): `18.64` (unclustered model $\chi^2_3$, **`p_holm = 0.0009729`**) — **PASS**.
     - `H2b` (`T_cond(off | diag)`): `45.67` (unclustered model $\chi^2_6$, **`p_holm = 1.381e-7`**) — **PASS**.
   - **`P3C-1B` (`Lawson 2020` Normal Bladder Urothelium WGS, `17` APOBEC-active WGS biopsies [`SBS2+SBS13 >= 50` fixed after seeing cohort counts] / `10` donors, `7,656` `TCW` SNVs [`C>T=3,233`, `C>G=3,803`, `C>A=620`]; `579 WES` excluded) — 3 / 4 PASS:**
     - `H1a` (`C>G vs C>A`): `K_inf = 10` (`K_eff = 4.37`, `6/10 > 0`), $\hat\gamma = +0.5334 \pm 0.1735$ (`CI [+0.1409, +0.9258]`, `t_9 = 3.075`, **`p_holm = 0.01326`**, exact $2^{10}$ sign-flip **`p = 0.06445`**; `df = K_eff - 1` gives `p_1s = 0.0233`, Holm `~0.047`) — **PASS (fragile; always cite sign-flip `p`)**.
     - `H1b` (`C>A vs C>T < +0.25`): $\hat\gamma = +0.1413 \pm 0.1870$ (`CI [-0.2817, +0.5643]`, `p_holm = 0.2877`) — **FAIL** (point estimate well below `+0.25`, underpowered at `K_inf = 10`).
     - `H2a` (`T_cond(RC_odd | even)`): `27.24` (unclustered model $\chi^2_3$, **`p_holm = 1.571e-5`**) — **PASS**.
     - `H2b` (`T_cond(off | diag)`): `36.96` (unclustered model $\chi^2_6$, **`p_holm = 7.184e-6`**) — **PASS**.

2. **Family `P3C-2` (Single-Molecule Duplex & Pan-Body Endogenous, `hg19` autosomes, `valid51` repeat-masked non-CpG, 50-kb block sandwich):**
   - **`P3C-2A` (`Abascal 2021` NanoSeq `<5e-9` Duplex WGS, `67` samples / `37` donors [`K_eff = 17.15`], `10,597` pass non-CpG SNVs) — **0 / 4 PASS** (modest `N` power ceiling; locked `donor_cluster_cr1` is not evaluable due to per-chrom split + dust):**
     - `H4a` `(-5,-4)`: pre-registered **`T_3_sand = 8.76` (`p = 0.03259`, `p_holm = 0.1304`)** (`T9_sand = 19.15, p = 0.02391`; `RC-even 21.50 > RC-odd 12.03`); post-hoc cross-autosome `donor_cr1` ([`results/p3_posthoc_audit4_repro.json`](results/p3_posthoc_audit4_repro.json)) gives `h5a p_2s = 0.0627`, `h5b p_2s = 0.3556`, `tv_vs_ct p_2s = 0.1079`.
     - `H4b` (`5.51, p = 1.0`), `H5a` (`n_CG = 530`, `Z = +0.75, p = 1.0`), `H5b` (`n_CA = 1,052`, `Z = -0.67, p = 1.0`), pooled `VCN TV vs CT` (`Z = +0.44, p = 0.6595`) underpowered at `N = 10.6k`.
   - **`P3C-2B` (`Moore 2021` Pan-Body LCM-WGS excl. `Small intestine`, `508` biopsies / `14` donors / `16` organs — **89.5% of raw calls [`353,327/394,843`] come from 3 donors [`PD28690` `54.4%`, `PD42565/PD43851` `20.3%`, `PD43850` `14.8%`; inverse-Herfindahl `K_eff = 2.77`, `results/p3_posthoc_audit4_repro.json`], the exact same 3 donors shared with `Wang 2023` [`P3C-1A`]; not donor-independent of `P3C-1A`, and residual germline leakage cannot be excluded**; `111,683` pass non-CpG SNVs) — 3 / 4 PASS:**
     - `H4a` `(-5,-4)`: `T9_sand = 17.61` (`p = 0.03998`), `T_3_sand = 6.05` (`p_holm = 0.1091`, `RC-even 11.31 > RC-odd 8.57`) — **FAIL**.
     - `H4b` `(-5,-3)`: `T9_sand = 33.23` (**`p_holm = 0.000488`**, `T_3 = 12.83`, `RC-even 27.64 > RC-odd 9.72`) — **PASS**.
     - `H5a` (`VCN C>G vs C>T`): `Z_sand = +3.10` (**`p_holm = 0.005892`**, `alpha = +0.2204 ± 0.0712`) — **PASS**.
     - `H5b` (`VCN C>A vs C>T`): `Z_sand = +3.02` (**`p_holm = 0.005892`**, `alpha = +0.1513 ± 0.0501`) — **PASS**.

### Secondary Findings & Scientific Resolution
1. **Direct APOBEC `C>G vs C>T` & Biological COSMIC NNLS Sensitivity (`P3C-1`):**
   - `P3C-1A` (`Wang 2023` Normal Small Intestine `TCW`): direct `C>G vs C>T` reaches **$\hat\gamma = +0.8593 \pm 0.1031$** (`20/21 > 0`, `t_20 = 8.331`, `p_1s = 3.098e-8`, MC `p = 0.0004998`); `Bio-NNLS p >= 0.70` sensitivity (`13` donors, `1,363` `C>G` vs `1,396` `C>T`) gives **$\hat\gamma = +0.9493 \pm 0.1675$** (`t_12 = 5.666`, `p_1s = 5.226e-5`, exact $2^{13}$ `p = 0.003052`).
   - `P3C-1B` (`Lawson 2020` Normal Bladder WGS `TCW`): direct `C>G vs C>T` reaches **$\hat\gamma = +0.7446 \pm 0.0972$** (`9/10 > 0`, `t_9 = 7.661`, `p_1s = 1.561e-5`, exact $2^{10}$ `p = 0.001953`); `Bio-NNLS p >= 0.70` gives `+0.8044 ± 0.1036` (`7/8 > 0`, `p_1s = 5.497e-5`).
   - Pooled `P3C-1` (`31` disjoint normal donors, `17,623` `TCW` SNVs): `H1a` = `+0.4492 ± 0.0949` (`p_1s = 2.473e-5`), `H2a` = `43.45` (`p = 1.976e-9`), `H2b` = `74.65` (`p = 4.527e-14`), direct `C>G vs C>T` = **`+0.8021 ± 0.0686` (`29/31 > 0`, `t_30 = 11.694`, `p_1s = 5.31e-13`)**, and constitutive multi-lineage OK-Seq RFD `H3` gives **`lag/lead = 1.757×`** (`1.568×` small intestine; `1.993×` bladder) with `Δγ = +0.2234 ± 0.2280` (`p_zero = 0.3272`).
   - In `P3C-1B` Normal Bladder, `YTCW` (`+0.8899 ± 0.1164`, `10/10 > 0`) exceeds `RTCW` (`+0.4273 ± 0.1895`, `dd` `+0.4307 ± 0.2140, Z = +2.01, p = 0.0441`; script omitted `+1 == A` filter — post-hoc true `YTCA vs RTCA` in [`results/p3_posthoc_audit4_repro.json`](results/p3_posthoc_audit4_repro.json) yields `+1.0481 ± 0.1769` vs `+0.5529 ± 0.2688`, `dd Z = +1.60, p = 0.1097`, not nominally `< 0.05`).
2. **Normal Somatic Endogenous `VCN` (`P3C-1A` & `P3C-2B Internal_NonUV_Somatic`):**
   - `P3C-2B` internal non-UV normal somatic organs (`Internal_NonUV_Somatic`, `95,947` SNVs, excluding `Skin`, `Testicle`, `Small intestine`; still dominated by the same 3 donors shared with `Wang 2023`) show `H4b` (`T9_sand = 33.25, p = 0.0001206`, `RC-even 31.30 > 6.23`), `H5a` (`Z = +2.76, p = 0.005769`), `H5b` (`Z = +2.42, p = 0.01561`), and pooled `VCN TV vs CT` (`Z = +3.09, p = 0.002023`), while negative control `VCN CG vs CA` stays null (`Z = +0.57, p = 0.5686`). `P3C-1A` all-Normal-crypt endogenous (`164,076` SNVs) confirms `H4a` (`T_3 = 14.12`), `H4b` (`T9 = 45.21`), `H5b` (`Z = +3.89, p = 0.0001012`), and pooled `VCN TV vs CT` (`Z = +3.47, p = 0.000512`).
   - **Scientific Conclusion:** Shows that both core `WEFT-Repair` phenomena — `(+2,+3)` `RC-odd` APOBEC (`C>G vs C>A/T` in `P3C-1`, `P3C-1A`/`1B` 3/4 each) and endogenous `VCN (+2,+3)` `RC-odd` (`H5a`/`H5b` in `P3C-2B`) — operate in histologically normal somatic epithelia (subject to `P3C-1A` `SBS18` `C>A`, `P3C-1B` `K_eff=4.37` fragility, and `P3C-2B` 3-donor concentration / germline-leakage caveats). `NanoSeq` (`P3C-2A`) is `0/4` underpowered at `N = 10.6k`.


---

## Entry 012 — Track `P3-E` (Option A): Causal Yeast APOBEC Genetics (`Puzon 2026`, `Taylor 2013`) & Human B-Cell AID Cohort (`Machado 2022`) — 2026-12-06

- **Pre-Registration:** Committed and pushed prior to execution in [`splits/P3E_CAUSAL_YEAST_AID_PREREG.md`](splits/P3E_CAUSAL_YEAST_AID_PREREG.md) (`64d54c1`, column-B header-offset patch amendment `bc8e8b0`), locking [`scripts/p3e_causal_yeast_aid_confirmatory.py`](scripts/p3e_causal_yeast_aid_confirmatory.py) (`SHA256: 3f68bcef260e81551bc670cb7cbb7115efcbbf56220da8e4019882c746c4258c`), frozen `DEV` templates, and all 5 inputs in `scratch/p3e_causal/`.
- **Execution (One-Shot):** `python -u scripts/p3e_causal_yeast_aid_confirmatory.py --confirm-prereg 2>&1 | tee results/p3e_causal_yeast_aid_confirmatory.log` (`57.78s`, **`0` reference mismatches across all 3 cohorts**: `Puzon 100,055 / 100,055` exact `sacCer3` + 21-bp `CONTEXT[40:61]` matches, `Taylor 7,399 / 7,399` `sacCer3` matches, `Machado 360,403 / 360,403` `hg19` matches).

### Primary Confirmatory Results (Holm-Bonferroni $\alpha = 0.05$ within each Family)

1. **`P3E-1` — `Puzon et al. (PNAS 2026)` Yeast APOBEC (`mph1Δ` / `WT` / `ung1Δ`, `sacCer3`) — 5 / 5 PASS (directional cross-kingdom transfer at reduced magnitude):**
   - **`E1a` (`mph1Δ TCN C>G vs C>T`, `29` clones):** `12,626` `C>T` vs `8,107` `C>G`, `K_inf = 29` (`K_eff = 25.80`, `24/29 > 0`), **$\hat\gamma = +0.2452 \pm 0.0646$** (`CI [+0.1130, +0.3774]`, `t_28 = 3.799`, **`p_holm = 0.001078`**, MC `p = 0.0004998`; vs `+0.65..+0.93` in human cohorts) — **PASS**.
   - **`E1b` (`mph1Δ TCN C>G vs C>A`, `29` clones):** `604` `C>A` vs `7,953` `C>G`, `K_inf = 29` (`K_eff = 23.62`, `17/29 > 0`), **$\hat\gamma = +0.8099 \pm 0.3370$** (`CI [+0.1196, +1.5002]`, `t_28 = 2.403`, **`p_holm = 0.01155`**, MC `p = 0.01749`; weakest pass in family) — **PASS**.
   - **`E1c` (`T_cond(RC_odd_3df | RC_even_6df)`):** `28.58` (unclustered model $\chi^2_3$, **`p_holm = 1.375e-5`**) — **PASS**.
   - **`E1d` (`T_cond(off_6df | diag_3df)`):** `30.33` (unclustered model $\chi^2_6$, **`p_holm = 0.0001362`**) — **PASS**.
   - **`E1e` (`UNG1` Stage-Dissection: `mph1Δ TCN C>G` vs `ung1Δ TCN C>T`, `46` clones):** `52,847` vs `8,107`, $\hat\gamma = +0.1577 \pm 0.0598$ (`t_45 = 2.638`, **`p_holm = 0.01142`**, two-sample Welch jackknife `df_WS = 31.71, p_1s = 0.006112` in [`results/p3_posthoc_audit4_repro.json`](results/p3_posthoc_audit4_repro.json), `T_cond(RC_odd | even) = 35.85, p = 8.039e-8`, `T_cond(off | diag) = 41.48, p = 2.331e-7`) — **PASS**.

2. **`P3E-2` — `Taylor et al. (eLife 2013)` Multi-Deaminase Yeast (`BY4741`, `7,274` kept SNVs) — 0 / 2 PASS (`not detected; inconclusive at this N`):**
   - **`E2a` (`AID* + A3G*` pooled, `1,233` vs `322`, `81` clones):** $\hat\gamma = -0.1395 \pm 0.3650$ (CI `[-0.87, +0.59]`, `t_80 = -0.382`, `T_cond(RC_odd|even) = 0.07, p = 0.9953`, `p_holm = 1.0`) — **FAIL (not detected)**.
   - **`E2b` (`AID*` alone, `801` vs `217`, `40` clones):** $\hat\gamma = -0.1275 \pm 0.5656$ (CI `[-1.27, +1.02]`, `t_39 = -0.225`, `T_cond(RC_odd|even) = 0.75, p = 0.8618`, `p_holm = 1.0`) — **FAIL (not detected)**.

3. **`P3E-3` — `Machado et al. (Nature 2022)` Human B-Cell AID (`hg19`, `7` donors, `8,771` `Memory B WRC` & `60,201` `Non-AID WRC`) — 0 / 3 PASS (`not detected; inconclusive at this N`):**
   - **`E3a` (`Memory B IG WRC C>G vs C>T`, `172` vs `94`, `6` donors):** $\hat\gamma = +0.4723 \pm 2.2954$ (CI `[-5.43, +6.37]`, `t_5 = 0.206`, `T_cond_RC_odd = 2.03, p = 0.5652`, `p_holm = 1.0`) — **FAIL (uninformative at this `N`)**.
   - **`E3b` (`Memory B` genome-wide `WRC C>G vs C>A`, `2,439` vs `1,229`):** `50-kb` sandwich $\hat\gamma = -0.1709 \pm 0.1741$, `Z_sand = -0.98` (`p_2s = 0.3263`, `p_holm = 1.0`; post-hoc `p1_hat=1` one-sided stratum fix `Z_sand = -0.9895` in `p3_posthoc_audit4_repro.json`; donor `CR1` `K_inf=5`, `-0.1709 ± 0.1482`) — **FAIL**.
   - **`E3c` (`Memory B` vs `Non-AID Controls` `2×2 dd` on `WRC C>G vs C>T`, `7` donors):** `counts = [40900, 6544, 5090, 1234]`, $\hat\gamma_{\text{dd}} = -0.1415 \pm 0.1402$ (CI `[-0.48, +0.20]`, `t_6 = -1.009`, `T_cond_RC_odd = 5.48, p = 0.1396`, `p_holm = 1.0`) — **FAIL**.

### Mechanistic Dissection & Power / Specificity Notes (`A4-S1`, `A4-S10`)
1. **`UNG1` Causal Stage Dissection (`P3E-1` Stage-2 Nuance):**
   - Deleting `UNG1` in yeast abolishes AP-site formation (`ung1Δ`: `52,847` `min_dist >= 10 bp`-filtered `TCN C>T` vs `2` `C>G` / `3` `C>A`). First, **`E1b` (`mph1Δ C>G vs C>A`, `+0.8099 ± 0.3370, p_holm = 0.01155`) is consistent with `(+2,+3)` acting downstream of uracil excision** because both transversion arms require `Ung1` excision. Second, comparing surviving `TCN C>T` mutations between excision-proficient and `ung1Δ` cells shows no significant excision-driven depletion: `mph1Δ C>T vs ung1Δ C>T` $\hat\gamma = -0.0530 \pm 0.0347$ (CI `[-0.1229, +0.0169]`, `p_2s = 0.134`, `p_1s_neg = 0.067`, `T_odd = 6.35, p = 0.0957`) and `WT C>T vs ung1Δ C>T` $\hat\gamma = -0.0186 \pm 0.0354$ (`p_2s = 0.600`, `T_odd = 3.33, p = 0.3436`) — though neither `C>T` comparison is powered to exclude small mass-conservation shifts (`~ -0.096` / `-0.009`). Together with `E1e` (`mph1Δ C>G` vs `ung1Δ C>T`: `+0.1577 ± 0.0598, p_holm = 0.01142`), this is **consistent with** post-UNG1 abasic-site REV1 bypass driving the `(+2,+3)` `RC-odd` switch.
   - `mph1Δ vs WT` `dd` on `TCN C>G vs C>T` is null (`gamma_dd = -0.1509 ± 0.2247, p = 0.5037`); `WT` alone (`+0.349 ± 0.297, p = 0.123, 439 C>G`), `mph1Δ YTCA` (`+0.146, p = 0.106`), and `mph1Δ RTCA` (`+0.022, p = 0.453`) are individually non-significant; `no_10bp_filter` (`+0.2394` / `+0.8225`) and `COMPLEX_ID == "."` (`+0.2473` / `+0.8275`) leave results virtually unchanged. Extended `+2..+7` human-template transfer also hits `(+2,+4)` ($\hat\gamma = +0.2613, p = 0.0092$), `(+3,+4)` (`T_odd = 37.90, p = 2.97e-8`), `(+5,+6)` (**$\hat\gamma = +0.3139 \pm 0.0519$, `25/29 > 0`, `p_1s = 8.02e-7`**), and `(+6,+7)` (`T_odd = 17.51, p = 5.55e-4`). *(Note: secondary checks `WT_TCN_CG_vs_CA` [`K_eff=0.0`], `mph1_VCN_CG_vs_CA` [`K_eff=0.0`], and `mph1_VCN_CG_vs_CT` [`K_inf=22, K_eff=1.52, gamma=-4.82`] are dust-corrupted / near-degenerate and non-evaluable.)*
2. **Power & Positive-Control Context for `P3E-2` & `P3E-3` (`A4-S1`):**
   - Because the wide CIs on `E2a` (`[-0.87, +0.59]`), `E2b` (`[-1.27, +1.02]`), `E3a` (`[-5.43, +6.37]`), and `E3c` (`[-0.48, +0.20]`) still encompass the `E1a` (`+0.245`) and/or human APOBEC effect sizes, these nulls are **not detected and inconclusive at this `N`**, not evidence of biological absence.
   - Inside `Taylor 2013` (`P3E-2`), yeast **`A3A + A3B`** (`N = 185 vs 39`) fails on the primary `CR1` metric ($\hat\gamma = +0.5544 \pm 1.162$, `p_1s = 0.318`, CI `[-1.80, +2.91]`) and is significant only on the unclustered omnibus `T_cond(RC_odd|even) = 14.24` (`p = 0.00259`).
   - Inside `Machado 2022` (`P3E-3`), the same cohort's `Non-AID` lymphocyte controls (`Naive B`/`T`/`HSC`, excl. `Treg`) test a separate endogenous hypothesis on `VCN` (replicating on marginal `b_odd` [`H5a Z = +2.61`, `H5b Z = +8.82`] and post-hoc conditional `b_odd | RC_even6` [`Z = +2.785, p_2s = 0.00536`; `Z = +7.927, p_2s = 2.242e-15`] in `p3_posthoc_audit4_repro.json`), while Memory B `IG` without the 10-bp filter (`WRC_cond` `T_odd = 1.26, p = 0.738`; `WRC_CG_vs_CT` `T_odd = 0.95, p = 0.814`), 2-kb clustered SHM hotspots (`N = 787`, `T_odd = 5.93, p = 0.115`), and `non-IG WRC` (`CG vs CA` `Z = -0.99`) remain non-significant (low AID power at this `N` / mostly non-AID background genome-wide).
   - **Scientific Conclusion:** The frozen `(+2,+3)` `RC-odd` switch exhibits **directional cross-kingdom transfer at reduced magnitude** from human tumors to *S. cerevisiae* (`mph1Δ` `TCN`, **5/5 PASS**), in a pattern **consistent with** post-Ung1 bypass (`E1b`), whereas `AID`/`A3G` in yeast (**0/2**) and `Memory B` `AID` in human lymphocytes (**0/3**) were **not detected and are inconclusive at this `N`**.


---

## Entry 013 — `AUDIT 4` (`CONDITIONAL GO`) Steer Closure (`A4-S1`–`A4-S11`) & Relative Dust-Floor Patch — 2026-12-08

- **Audit Verdict:** Claude Fable issued **`AUDIT 4: CONDITIONAL GO`** ([`docs/audit/AUDIT_LOG_AUDIT_4_PHASE3.md`](docs/audit/AUDIT_LOG_AUDIT_4_PHASE3.md), commit `33b05e8`): `27/43` reproduced independently across 11 Holm families (`57/57 + 105/105 + 132/132` parity + `ctime = mtime` to the nanosecond across all 10 Phase 3 result/log files), zero frozen `AUDIT 1–3` modifications, and zero critical bugs.
- **Blocking & Wording Steers Closed (`A4-S1`–`A4-S11`):**
  1. **`A4-S1` (`P3-E` boundary & `E1b` framing):** Removed `"specificity boundary"` / `"evidence of absence"` claims on `E2`/`E3` (now `"not detected; inconclusive at this N"`) and changed `"proving"` to `"consistent with"` for `E1b` post-UNG1 action.
  2. **`A4-S2` (`P3C-2B` 3-donor concentration):** Documented exact donor shares (`89.49%` of raw calls from `PD28690` [`54.36%`], `PD42565/PD43851` [`20.34%`], `PD43850` [`14.79%`]; `K_eff = 2.774`), identical to the 3 donors shared with `Wang 2023` (`P3C-1A`), and disclosed residual germline leakage as a non-excluded contributor to `H5a`/`H5b`.
  3. **`A4-S3` (Post-hoc artifact):** Authored and executed [`scripts/p3_posthoc_audit4_repro.py`](scripts/p3_posthoc_audit4_repro.py) -> [`results/p3_posthoc_audit4_repro.json`](results/p3_posthoc_audit4_repro.json) (`94.43s` initial / `100.07s` `v21`-aligned final) reproducing all post-hoc figures programmatically (`allow_nan=False`), leaving all committed confirmatory `results/p3*.json` files untouched.
  4. **`A4-S4`–`A4-S11` (Wording & Provenance):** Labelled `P3-B v2` as a post-unblinding corrected rerun (`26/43` as first executed vs `27/43`), documented `P3C-1A` `1.3:1` `C>G:C>A` (`SBS18`), always cite `P3C-1B` sign-flip `p = 0.06445`, labelled `H2a`/`H2b`/`E1c`/`E1d` unclustered model $\chi^2$, marked `proband_cluster_cr1` & `donor_cluster_cr1` as `"not evaluable"` (and enumerated all dust-affected secondaries), led `NanoSeq` with `0/4` & `T_3` (`p = 0.03259, Holm = 0.1304`), framed `P3E-1` as directional transfer at reduced magnitude, clarified `24` unique locked files (`32` entries; FASTAs not hash-locked; `HGDP REF->ALT` unpolarised), and updated `verify_phase3_parity.py`.
- **Conditionally Approved Dust-Floor Patch (`src/weft_repair/inference.py`):** Hardened `cr1_cluster_1df` with relative + IEEE-754 floors (`h_k > 1e-12 * max(h_k)` and `h_k > 1e-14`) plus unit test `test_cr1_cluster_1df_relative_dust_floor` (`tests/test_inference.py`), without altering any committed `results/p3*.json`; post-hoc cross-autosome `NanoSeq` `donor_cr1` (`h5a +1.0138, p_2s = 0.0627`; `h5b +0.3995, p_2s = 0.3556`; `tv_vs_ct +0.6431, p_2s = 0.1079`) recorded in `p3_posthoc_audit4_repro.json`.
- **Gate Status:** Ready to advance to **Phase 2 / Mode C (`M1`–`M7`)**.


---

## Entry 014 — Unified Flagship Merge: `WEFT v1` Engine/Prologue + `11_weft_polbar` + `WEFT-Repair` — 2026-12-08

- **Objective:** Consolidate three compatible lineages into `weft-repair` as the single self-contained flagship paper & software repository prior to Mode C (`M1`–`M7`), without altering any existing frozen confirmatory script, result, split, or audit file, and without mutating `/home/oliver/code/WEFT` or `/home/oliver/code/weft-hillclimb`.
- **Absorbed from `11_weft_polbar` (`weft-hillclimb` handoff `PRE_MERGE_DETAILS.md`, commit `a940fe7`):**
  1. Copied byte-identical `scripts/` (`13` files, preserving `weft_phys_ref.py` `1fa3e4d3...` intentionally distinct from `scripts/weft_phys.py` `d061fdb4...`), `results/` (`16` files including `vault_final_audit3_prerun_digests.txt` `c3e5dfbf...`), `splits/` (`3` files), `PRE_MERGE_DETAILS.md`, and `hg19_bilateral_opp_cache.npz` (`ee39a6b0...`) -> [`polbar/`](polbar/).
  2. Copied all 6 Track 11 handoffs (`HANDOFF_11_WEFT_POLBAR_*.md`) and verbatim `AUDIT_LOG.md` entries (`L2187–2329`, `L2496–2644`, `L2645–2742`, `L2893–3003`, `L3431–3568`, `L3920–4013` -> [`docs/audit/AUDIT_LOG_TRACK11_ARCHIVE.md`](docs/audit/AUDIT_LOG_TRACK11_ARCHIVE.md)) plus verbatim `LAB_NOTEBOOK.md` Entries 007–011 & 013–015 -> [`polbar/LAB_NOTEBOOK_TRACK11_ARCHIVE.md`](polbar/LAB_NOTEBOOK_TRACK11_ARCHIVE.md).
  3. Added standalone SHA256, JSON-finite, and decision verifier [`scripts/verify_polbar_archive_parity.py`](scripts/verify_polbar_archive_parity.py) + `test_verify_polbar_archive_parity` in [`tests/test_provenance_and_parity.py`](tests/test_provenance_and_parity.py) (**85/85 checks PASS**).
- **Absorbed Surgically from `WEFT v1.0.0` (`/home/oliver/code/WEFT`):**
  1. Standalone Rust `weft` CLI crate ([`rust/`](rust/), excluding `rust/target/`), [`python/weft_cli.py`](python/weft_cli.py), and [`examples/run_demo.py`](examples/run_demo.py).
  2. `PCAWG` 50/50 split provenance (`pcawg_donor_split_v1.tsv` `SHA256: 854ecdf2...`, `pcawg_split_v1_summary.json`, `P5_PROTOCOL.md`, `SHA256SUMS` -> [`splits/pcawg_v1/`](splits/pcawg_v1/)).
  3. Stage-0 exploratory somatic discovery prologue ([`weft_v1_discovery/`](weft_v1_discovery/), `500.7 KB` total — zero `.tsv.gz` `dd_inputs`): `e6_null_screen_audit.py` + `e6_100null_audit.json`, `bench_rust_core.py` + `rust_cli_benchmarks.json`, `p5_pcawg_*`, `a1_nonpcawg_*`, and `a2_mechanistic_doseresponse.py` / `a2_summary.json` / `A2_MECHANISTIC_RESULTS.md` with `Test 3` (`10.3-bp` nucleosome rotational phasing) excised on import. Verified zero splicing (`b1_`/`b2_`/`p7_`/`MaxEntScan`/`SpliceAI`), zero ML-auditing (`a3_`/`p6_`/`Roulette`), zero nucleosome scripts (`rotational_nucleosome_screen.py`), and zero `adventures/`/`explainer/`/`pilot/`/`paper/` files present.
- **Verification Gate (All Passing After Unified Merge):**
  - `cargo test --release`: `10` unit tests + `3` CLI integration tests PASS (`0.01s` each); `cargo build --release` OK.
  - `python examples/run_demo.py`: all 3 demo modes PASS in `0.20s`.
  - `scripts/verify_vault_final_parity.py`: **57/57** PASS; `scripts/verify_audit1_pass2_parity.py`: **105/105** PASS; `scripts/verify_phase3_parity.py`: **179/179** PASS; `scripts/verify_polbar_archive_parity.py`: **85/85** PASS.
  - `python -m unittest discover -s tests -v`: **19/19** OK.


---

## Entry 015 — Mode C Stage `M1`: Seed References, Unified Outline & Abstract Figure Briefs — 2026-12-08

- **Deliverables Created (`manuscript/`):**
  1. [`manuscript/MANUSCRIPT_CHECKLIST.md`](manuscript/MANUSCRIPT_CHECKLIST.md): Initialized from [`docs/templates/MANUSCRIPT_CHECKLIST.md`](docs/templates/MANUSCRIPT_CHECKLIST.md) with Stage `M1` checked complete.
  2. [`manuscript/references_seed.md`](manuscript/references_seed.md): `34` categorized seed citations across mutational signatures/comparators, APOBEC/repair/RFD, germline/DNMs/normal tissues, causal yeast/B-cell genetics, B-DNA mechanics, and statistical/adaptive-analysis governance (`[VERIFY_DOI_IN_M6]` tagged where exact DOI confirmation is deferred to `M6`).
  3. [`manuscript/outline.md`](manuscript/outline.md): Full unified 3-act biological/statistical narrative (`Stage 0 WEFT v1` → `WEFT-PolBar` → `WEFT-Repair` core + `P3-A/B/C/E`), enforcing shared-cohort non-double-counting and all `T03-S32`/`A4-S1..S11`/`T11-S23..S32` guardrails, with **Methods §4.1** framing the procedural AI-assisted mathematical hillclimbing across three converging tracks + antagonistic read-only `Claude Fable` auditing & anti-leakage defense against p-hacking, Goodharting, and sandbagging, while leaving Results and Methods §§4.2–4.7 in standard quantitative-genomics form.
  4. [`manuscript/FIGURE_SPEC.md`](manuscript/FIGURE_SPEC.md) (**Section 1 ONLY** per `MANUSCRIPT_PROTOCOL.md` §1): Abstract figure purposes, decisive baselines, honest visual caveats, and verified source artifact paths for Main Figures 1–5 + Extended Data Figure 1 (zero chart-type, layout, or styling prescriptions).
- **Checks:** Verified `42/42` cited artifact paths exist, zero chart-type prescriptions in `FIGURE_SPEC.md` §1, zero banned `verify_phase3_parity.py` phrases across `manuscript/*.md`, and all repo parity verifiers (`57/57`, `105/105`, `179/179`, `85/85`) + `unittest` (`19/19 OK`) passing.
- **Next Stage:** Hand off [`manuscript/FIGURE_SPEC.md`](manuscript/FIGURE_SPEC.md) to **Claude Opus for Stage `M2`** (visual design, plotting scripts, baked-in for-dummies legends, visual audit, and Section 2 delivery).


---

## Entry 016 — Mode C Stages `M3` & `M4`: Full Manuscript Draft & Independent Sense Check — 2026-12-08

- **M3 Draft ([`manuscript/draft.md`](manuscript/draft.md)):** Authored complete unified manuscript (~6,700+ words, Tables 1–2, Methods Table §4.6, `34` references) anchored panel-by-panel to Claude Opus's M2 figures (`figures/fig1_discovery`, `fig2_polbar`, `fig3_germline`, `fig4_somatic`, `fig5_normal_yeast`, `edfig1_governance`), incorporating all 20 `FIGURE_SPEC.md` §2 discrepancy reconciliations.
- **M4 Independent Clean-Context Review ([`manuscript/review_m4_neon.md`](manuscript/review_m4_neon.md)):** Spawned a fresh `research` subagent (`fe863276-0180-4fd9-a54d-342225f9bcc4`) auditing big-picture arc, biological payoff, Methods §4.1 enclosure hygiene, and figure-text alignment (`Verdict: REVISE PRIOR TO M5`).
- **M4 Substantive Fixes Integrated into `draft.md`:**
  1. Disambiguated colliding hypothesis IDs (`PolBar-H1a..H4` in §2.2 vs `Mech-H4a/b`, `VCN-H5a/b`, `APOBEC-H1a/b`, `RFD-H3`, `Yeast-E1`, `AID-E2/E3` in §§2.3–2.4) and replaced the abrupt §2.1 `POLE` bridge with `Fig. 1b`'s pan-signature `(+2,+3)` bridge into `Fig. 2`.
  2. Scrubbed internal workflow/audit codes (`AUDIT 1–4`, `Track P3-C/E`, `T03-S*`, `T11-S*`, `A4-S*`, `Fable E*`) out of Abstract/Introduction/Results/§§4.5–4.6 so they stay cleanly enclosed in Methods §4.1 and `Extended Data Fig. 1`, moved exhaustive statistics/sample-ID dumps into Results Tables 1–2, and defined `VCN`, `non-oNCO`, and `SBS17b`'s non-APOBEC biological payoff upfront.
  3. Corrected `H2b` (`T_cond(off | diag)`) so it is accurately described as off-diagonal cross-base coupling (never `"RC-odd enrichment"`), harmonized `Fig. 2c` (`M2` zero-odd additive controls), `Fig. 1d,f` stem indexing (`-3:+1` closing pair vs `(-4,+2)` stem titration), `Fig. 4` `"outcome triangle"`, `Moore` composite donor `PD42565/PD43851`, `426` parity checks / `32` tests in §4.7 vs `ED Fig. 1` omission note, and `920/911` `splits/pcawg_v1/` provenance.
- **Next Stage:** Ready for **Mode C — Stage M5** (`Claude Fable/Opus ↔ Gemini Neon` review, salt-grain triage `manuscript/m5_triage.md`, and final figure/text polish).


---

## Entry 017 — Mode C Stage `M5`: Salt-Grain Triage & Editorial/Visual Convergence (`M5-S1`–`M5-S12`) — 2026-12-08

- **Opus M5 Review & Figure Pass 5 (`9e217f2`):** Claude Opus delivered [`manuscript/review_m5_opus.md`](manuscript/review_m5_opus.md) (`5` `[BLOCKING]` steers `M5-S1`–`M5-S5`, `7` `[WORDING]` steers `M5-S6`–`M5-S12`), vendored `weft_v1_discovery/results/second_pass_closure/second_pass_closure.json` (`eb0b85b6...`), updated `Fig. 1d/e/f` & `Figs 2–5` labels, and resolved `FIGURE_SPEC.md` discrepancies #6, #9, and #11.
- **Neon Salt-Grain Triage ([`manuscript/m5_triage.md`](manuscript/m5_triage.md)) & Draft Convergence ([`manuscript/draft.md`](manuscript/draft.md)):** Adopted all `12/12` substantive steers:
  1. Switched §2.1/§4.2 from `a2_summary.json` (`3.80×`) to the closing-pair `(-3,+1)` titration in `second_pass_closure.json` (`0.98–1.00×` at 1 pair -> `4.23×/4.04×/4.13×/3.57×` at `>=5` pairs, `SBS5` `1.17×`) and the like-for-like `P >= 0.95` ladder (`1010.0 -> 458.6 -> 161.9`, `r = 0.83`), relabelling `a2`'s `r = +0.9467` comparison as `"no stem pair at (-4,+2) vs stem >= 2"` and annotating `weft_v1_discovery/README.md`.
  2. Refined `PolBar-H1a`/`H1c` unit reporting (`6/7` arms over `5/6` signatures; `5/5` arms over `3` contexts; reserving `RC-odd` strictly for `H2`/decomposition) and disclosed `PolBar-H1b` `VAL_DEV -> VAULT_FINAL` rule tightening (`2/3` `DEV`, `1/3` `VAL_DEV`, `3/3` `VAULT_FINAL`).
  3. Disambiguated pre-registered `PCAWG`/`nonPCAWG` (`1.44–1.54×` lag excess) from post-unblinding `POG570` (`1.55–1.62×` per individual `OK-Seq` lineage, `1.952×` pooled constitutive), removed mechanism over-reading on pure symmetry (`RC-even`/`RC-odd`), softened `SBS17b` and normal-tissue wording, trimmed Abstract to `~190` words, and stripped backtick code font outside Methods.
  4. Byte-identically vendored all 3 external provenance docs into [`docs/provenance/`](docs/provenance/) (`WEFT_v1_interim_audit.md`, `weft_hillclimb_TRIAGE.md`, `weft_hillclimb_IDEATION_INTAKE_2026-12-05_FABLE.md`), replaced `Freedman's paradox` with `adaptive data analysis`, and corrected the `P3-D`/`P3-F` provenance statement in §4.1.
- **Next Stage:** Ready for **Mode C — Stage M6** (Dual Independent Reference Verification by independent Opus + Neon agents & paywall triage).



---

## Entry 018 — Mode C Governance Overhaul (`MANUSCRIPT_PROTOCOL.md` §§2.1–2.2) & Fresh Subagent Audit — 2026-12-08

- **Governance Sync ([`manuscript/MANUSCRIPT_CHECKLIST.md`](manuscript/MANUSCRIPT_CHECKLIST.md)):** Synchronized with upgraded [`docs/templates/MANUSCRIPT_CHECKLIST.md`](docs/templates/MANUSCRIPT_CHECKLIST.md) (`5662b04` / `6483135`), adding §2.1/§2.2 publication prose/table/terminology gates, noting Claude Opus's on-disk `M6` citation audit ([`manuscript/refcheck_opus.md`](manuscript/refcheck_opus.md)), adding mandatory Stage `M6.5` single-PDF typesetting (`manuscript/weft_repair_manuscript.pdf`), and documenting residual `§2.2 Rule 4` display strings in `scripts/plot_fig2..5.py` for Opus's `M6.5` pass.
- **Manuscript Overhaul ([`manuscript/draft.md`](manuscript/draft.md)):**
  1. Rewrote Abstract (`213` words) and Results §§2.1–2.4 in crisp Minimap2 linear prose with explicit intuitive glosses, deferring dense matrices to **Main Tables 1–2** and **Supplementary Tables S1–S5**.
  2. Enforced **§2.2 Rule 2–4**: eliminated all body `**...**` bold emphasis (`0` hits), eliminated all backtick/monospace formatting outside `§4.7` and `Supplementary Table S5` (`0` hits), and scrubbed internal dev/split/ticket/hypothesis codes (`DEV`, `VAL_DEV`, `VAULT_FINAL`, `AUDIT`, `P3-*`, `H1a`–`H5b`, `E1a`–`E29`, `mixG`, `brentq`, `K_eff`, `p_adj`, `p_holm`, `p_tost`, `HeLa_S3`, etc.) prior to `Supplementary Table S5`'s repository crosswalk.
  3. Tuned **Methods §4.1** (`434` words) to summarize procedural AI-assisted hillclimbing across the three converging tracks and five anti-leakage/anti-sandbagging controls cleanly inside the 300–500 word budget with a crisp handoff into standalone Methods §§4.2–4.7.
- **Fresh Clean-Context Governance Audit ([`manuscript/review_m5_governance_audit.md`](manuscript/review_m5_governance_audit.md)):** Spawned an independent clean-context `research` subagent (`3813551c-bcd7-4f58-a4e3-c7b504793bba`) reading `docs/MANUSCRIPT_PROTOCOL.md` §§2.1–2.2, `manuscript/draft.md`, `manuscript/FIGURE_SPEC.md`, and the committed result JSONs (`Verdict: PASS WITH MINOR FIXES`). Closed all `7/7` must-fix items and polish suggestions:
  1. Corrected `105.98` / `33.23` (`(−5,−3)`) statistical labels from `RC-even` to `9-df` ($T_9$) in Main Table 2 and Moore Supplementary Table S4 (reporting conditional `RC-even 27.64 > RC-odd 9.72`).
  2. Clarified §4.1 audit-gate accounting: three sequential pre-unseal read-only gates (`64` directives, `21` blocking) plus one post-promotion biological-extension audit gate (`11` directives, `3` blocking) totaling `75` formal directives (`24` blocking, `4` O.J.R. waivers) alongside `19` exploratory-stage checks (`Extended Data Fig. 1`).
  3. Replaced `(dev)`/`(val)`/`(final)` and `nonPCAWG` leaks in Table S3, moved all directly verified conditional `RC-even > RC-odd` scores into S3, and replaced unglossed tokens (`parental dd` -> `parental 2×2 contrast`, `AC1` -> `singletons`, `donor CR1` -> `donor-clustered variance non-evaluable`, `MemB` -> `memory B-cell`, plus explicit `$G^2_{\mathrm{dd}}$`, `$T_3$`, `$T_9$`, `Stage 0`, `YTCN`/`RTCN`/`WRC`, and $R_{\mathrm{proj}}$ intuition glosses).
- **Opus `M6.5` Handoff (Figure Scripts Untouched Here):** Read-only scan of `scripts/plot_fig2..5.py` flagged residual `§2.2 Rule 4` display strings (`DEV`/`VAL_DEV`/`VAULT_FINAL` in `plot_fig2_polbar.py`, `plot_fig3_germline.py`, `plot_fig4_somatic.py`, and hypothesis prefixes `PolBar-`, `Mech-`, `VCN-`, `APOBEC-`, `RFD-`, `Yeast-`, `AID-` in `plot_fig2..5.py`; `plot_fig1_discovery.py` is already clean). Left untouched for Claude Opus to harmonize alongside M6.5 PDF typesetting.
- **Next Stage:** Ready for **Neon Stage `M6`** (`manuscript/refcheck_neon.md`, pairing with Opus's [`manuscript/refcheck_opus.md`](manuscript/refcheck_opus.md) to fold citation/DOI fixes prior to `M6.5`).


---

## Entry 019 — Stage-0 Pan-Cancer Atlas Handoff (`Extended Data Fig. 1` ← `WEFT v1 fig4_atlas` a–c) & Governance → `Extended Data Fig. 2` — 2026-12-08

- **Source Located in `WEFT` v1:** `/home/oliver/code/WEFT/paper/figures/fig4_atlas.png` (generated by `/home/oliver/code/WEFT/python/paper_figs/fig4_atlas.py`), specifically **Panels a–c** (3×4 common-scale `±15 bp` curved-arc interaction atlas across 11 processes + `SBS1 vs SBS5` zero-hit control; external WGS `KL_2` replication across `232` PCAWG-confirmed pairs, `log-log r = 0.908`, median `0.89×`; and `POLE` `SBS10a vs SBS5` single-site vs `5/5` downstream `+2..+6` pairs). **Panel d (`10.3-bp` nucleosome phasing / `±75 bp` `SBS17b`/`SBS28` wave) is strictly excluded** (`weft-phase` boundary).
- **Vendored Stage-0 Source Artifacts (`weft_v1_discovery/results/a1_nonpcawg/`, `28` SHA256-verified files, ~`3.0 MB`):**
  - `wgs_dd/` (`11` `.order2.tsv` files matching all `11` WGS atlas tiles + `SBS1_vs_SBS5_C` negative control).
  - `wes_dd/` (`WES_SBS10a_vs_SBS5_C.{order1.tsv,order2.tsv,summary.json}`, `o1_gpd_threshold = 11.091962`, `5/5` sig pairs in `+2..+6`).
  - `wgs_scan/` (`14` `.order2.tsv` files reproducing `n = 232` matched pairs, `log-log r = 0.908`, `median = 0.89×`, `13` unreplicated).
- **Briefs & Manuscript Updated (`manuscript/FIGURE_SPEC.md`, `manuscript/draft.md`, `manuscript/MANUSCRIPT_CHECKLIST.md`):**
  - Added new **`Extended Data Figure 1`** Section 1 brief + Opus handoff instructions (`scripts/plot_edfig1_pancancer_atlas.py` → `figures/edfig1_pancancer_atlas.{png,pdf}`, Panels a–c only), and renumbered the governance audit cycle figure to **`Extended Data Figure 2`** (`scripts/plot_edfig2_governance.py` → `figures/edfig2_governance.{png,pdf}`) across [`manuscript/FIGURE_SPEC.md`](manuscript/FIGURE_SPEC.md), [`manuscript/draft.md`](manuscript/draft.md) (§2.1, §4.1, §4.7, §6), and [`manuscript/MANUSCRIPT_CHECKLIST.md`](manuscript/MANUSCRIPT_CHECKLIST.md).
  - Kept `scripts/plot_edfig1_governance.py` and `figures/` untouched here for Claude Opus to regenerate cleanly during his figure / `M6.5` pass.


---

## Entry 020 — Governance Sync (`faa545b`/`7a359f2`) & New `Extended Data Fig. 2` (Exploratory Human-Cell Knockouts) Handoff — 2026-12-10

- **Governance Audit Against Upstream Commits `faa545b` & `7a359f2`:**
  - Verified Claude Opus's pass 6 (`8a3753a`/`390b168`) already built `Extended Data Fig. 1` (`figures/edfig1_pancancer_atlas.{png,pdf}`), moved governance → `Extended Data Fig. 2`, and scrubbed `DEV`/`VAL_DEV`/`VAULT_FINAL`/hypothesis prefixes from all `Figs 1–5` & `ED Fig. 1` plotting scripts.
  - Verified **"Shape of the Data" panorama panels (`faa545b`)** are satisfied by `Fig. 1b`, `Fig. 2d`, and `Extended Data Fig. 1a`, and **inner statistical/numerical mechanism (`7a359f2`)** is exposed visually by `Fig. 1a,c`, `Fig. 2a–c`, `Fig. 3a,c`, `Fig. 4a`, and `Fig. 5d–e`.
  - Under the **remaining interesting verified biology audit (`7a359f2`)**, O.J.R. approved elevating the exploratory human cell-line knockout benchmarks ([`results/v02_petljak_causal_ko.json`](results/v02_petljak_causal_ko.json), [`results/v02_zou2021_lowdf_rescue.json`](results/v02_zou2021_lowdf_rescue.json)) into a dedicated **`Extended Data Fig. 2`** (`edfig2_exploratory_ko`), explicitly badged `Exploratory · development-set benchmark (not pre-registered)` and preserving all `REV1_KO`, `UNG2_KO`, `ATP2B4`, and low-N caveats, while renumbering the governance audit cycle figure → **`Extended Data Fig. 3`** (`edfig3_governance`).
- **Updates Committed:**
  - [`manuscript/FIGURE_SPEC.md`](manuscript/FIGURE_SPEC.md): Added `Suite-Level Mechanism & Biology Coverage Check`, wrote the abstract brief for new `Extended Data Fig. 2`, renumbered governance brief → `Extended Data Fig. 3`, added the 3 new `faa545b`/`7a359f2` audit checkboxes to Section 2, and updated the top-of-Section-2 Opus Handoff Note (`scripts/plot_edfig2_exploratory_ko.py` + `scripts/plot_edfig3_governance.py`).
  - [`manuscript/draft.md`](manuscript/draft.md): Added exploratory human-cell knockout summary citing `Extended Data Fig. 2` in `§2.3`, shifted all 6 governance references in `§4.1` → `Extended Data Fig. 3`, and updated `§4.7` and `§6`. Re-verified `0` body bold spans, `0` stray backticks, `0` dev-token leaks, Abstract `213`w, §4.1 `434`w, and `34/34` matched citations.
  - [`manuscript/MANUSCRIPT_CHECKLIST.md`](manuscript/MANUSCRIPT_CHECKLIST.md) & [`STATUS.md`](STATUS.md): Synced with `docs/templates/MANUSCRIPT_CHECKLIST.md` (`faa545b`/`7a359f2`).


---

## Entry 021 — Governance Sync (`42dc119`: Ultra-Brief §4.1 + `Extended Data Note 1` + Competitor-Contrast Check) — 2026-12-10

- **Upstream Governance Diff (`42dc119`):** Shortened `Methods §X.1` to ~1 paragraph (`~80–120` words) breaking the complete procedural AI-hillclimbing & anti-sandbagging provenance record into dedicated **`Extended Data Note 1`**, and added the mandatory real-data competitor-improvement / head-to-head contrast plot rule (`§1.2`).
- **Updates Completed (`manuscript/draft.md`, `manuscript/FIGURE_SPEC.md`, `manuscript/MANUSCRIPT_CHECKLIST.md`, `STATUS.md`):**
  1. Condensed **Methods §4.1** in [`manuscript/draft.md`](manuscript/draft.md) to one `~112`-word paragraph pointing directly to `Extended Data Fig. 3` and `Extended Data Note 1` with a clean handoff into §4.2–§4.7, and moved the full five-control AI-governance & anti-sandbagging text verbatim into **Section 8 (`Extended Data Note 1`)**. Verified `§2.2` formatting (`0` prose `**...**` bold spans, `0` stray backticks outside `§4.7`/`Table S5`, `0` dev-token leaks before `Table S5`, `Extended Data Note 1` free of stray backticks/bold/dev leaks).
  2. Verified real-data competitor-contrast requirement (`42dc119`) is already met cleanly by `Fig. 1a,c` (`pmsignature`, `mutation_motif ±2 bp`, `±4 bp` 9-mer blind spots & `252/275` external WGS replication), `Fig. 2b,c,e` (`M2` additive & zero-odd controls, 32 synthetic mixtures), and `Extended Data Fig. 2e–f` (frozen 1-df vs 9-df across 50 KO evaluations); documented explicitly in [`manuscript/FIGURE_SPEC.md`](manuscript/FIGURE_SPEC.md) and [`manuscript/MANUSCRIPT_CHECKLIST.md`](manuscript/MANUSCRIPT_CHECKLIST.md).
- **Next Stage:** Executing independent **Neon Stage `M6`** (`manuscript/refcheck_neon.md`, paired with [`manuscript/refcheck_opus.md`](manuscript/refcheck_opus.md)) prior to folding citation fixes and handing off to Claude Opus for `M6.5` single-PDF compilation.


---

## Entry 022 — Mode C Stage `M6`: Independent Neon Reference Check & Dual Triage Merge — 2026-12-10

- **Independent Verification ([`manuscript/refcheck_neon.md`](manuscript/refcheck_neon.md)):** Spawned clean-context `self` subagent (`423aba99-ed13-46e1-8adf-4a9c2d8fa2b4`) strictly forbidden from reading [`manuscript/refcheck_opus.md`](manuscript/refcheck_opus.md) to verify all 34 references (`[1]`–`[34]`) on `2ade861` via live web/DOI/PMC lookups.
- **Consensus Findings (`Neon M6` + `Opus M6`):**
  - Resolved all 6 `[VERIFY_DOI_IN_M6]` (`[2]` PCAWG `10.1038/s41586-020-1969-6`, `[10]` Amari `10.1109/18.930911`, `[12]` Westfall & Young Wiley ISBN `978-0-471-55761-6`, `[17]` Palsson 2025 `10.1038/s41586-024-08450-5`, `[23]` Knijnenburg `10.1093/bioinformatics/btp211`, `[30]` Puzon 2026 *PNAS* **123**, e2609794123 `10.1073/pnas.2609794123`). Zero fabricated references (`34/34` real).
  - Caught wrong title & pagination on Wang *et al.* 2023 (`[26]`): actual title is *"APOBEC mutagenesis is a common process in normal human small intestine"*, *Nat. Genet.* **55**, **246–254** (not `47–58`).
  - Caught invalid Crossref DOI (`10.2307/4615733` 404; replace with `https://www.jstor.org/stable/4615733` on Holm 1979 `[33]`), plus in-text misplacements `[1–3]` (`[3]` Chan 2015 belongs on `YTCN/RTCN` at line 68, add optional Alexandrov 2013), `[2, 10, 11]` (remove `[10, 11]` from PCAWG L23; move `[10]` Amari to IPF), `[21, 22]` conflation on L66, missing bracketed refs in §4.6, and sequential renumbering slips.
- **Unique Neon Catches (`2ade861` vs Opus `a02123b`):**
  - Caught that **Cameron & Miller 2015** (`CR1` clustered variance) and **Schuirmann 1987** (`TOST` equivalence) from `references_seed.md` had been accidentally dropped when `[24]` Seplyarskiy / `[25]` Liu were inserted in §5; also flagged missing canonical **IPF** citation (**Deming & Stephan 1940** / **Darroch & Ratcliff 1972**).
  - Confirmed **Lawson *et al.* 2020** is freely readable on PubMed Central (`PMC7895240`), narrowing Category A paywall triage solely to **Pleasance *et al.* 2020** (`POG570`, *Nat. Cancer* 1, 452–468).
- **Next Step:** Await O.J.R. decision on Category A paywall item (`Pleasance 2020`), verify minor dataset attributions (`Puzon 2026 mph1Δ`, `Taylor 2013 AID*/A3G*`), fold all merged M6 citation/ordering fixes into [`manuscript/draft.md`](manuscript/draft.md) (and [`manuscript/references_seed.md`](manuscript/references_seed.md)), and hand off to Claude Opus for **Stage `M6.5`** single-PDF typesetting.


---

## Entry 023 — Stage `M6` Fixes Folded & Strict Sequential Citation Lock Ready for Opus `M6.5` — 2026-12-10

- **Merged `M6` Fold-In ([`manuscript/draft.md`](manuscript/draft.md), [`manuscript/references_seed.md`](manuscript/references_seed.md)):**
  - Resolved all 6 `[VERIFY_DOI_IN_M6]` placeholders (`[2]` PCAWG, `[11]` Amari, `[12]` Westfall & Young Wiley ISBN `978-0-471-55761-6`, `[13]` Knijnenburg, `[17]` Palsson 2025, `[33]` Puzon 2026 *PNAS* **123**, e2609794123).
  - Corrected Wang *et al.* 2023 (`[29]` in `draft.md`, `#19` in `references_seed.md`) wrong title and pagination (`"APOBEC mutagenesis is a common process in normal human small intestine"`, *Nat. Genet.* **55**, **246–254**), replaced Holm 1979 (`[39]`) non-resolving DOI with `https://www.jstor.org/stable/4615733`.
  - Restored Cameron & Miller 2015 (`[37]` `CR1`), Schuirmann 1987 (`[38]` `TOST`), and added Alexandrov 2013 (`[3]` trinucleotide signatures), Deming & Stephan 1940 (`[10]` `IPF`), and Hoopes *et al.* 2016 (`[25]` lagging-strand APOBEC).
  - Fixed all in-text attributions (`[1–3]` general spectra, `[2]` PCAWG only at §2.1, `[10–13]` on IPF/perm/GPD, `[21]` Petljak vs `[22]` Zou separated in §2.3, `[23–25]` lagging strand, `[26, 27]` OK-Seq, `[28]` Chan on `YTCN`/`RTCN`, bracketed cohort refs in §4.6), confirmed directly in [`splits/P3E_CAUSAL_YEAST_AID_PREREG.md`](splits/P3E_CAUSAL_YEAST_AID_PREREG.md) and [`scripts/p3e_causal_yeast_aid_confirmatory.py`](scripts/p3e_causal_yeast_aid_confirmatory.py) that *mph1Δ* clones originate in Puzon 2026 (`pnas.2609794123.sd03.xlsx`) and `AID*/A3G*` clones originate in Taylor 2013 (`elife-00534-supp1-v1.xlsx`), and renumbered `[1]`–`[39]` strictly sequentially by first appearance.
  - Paywall triage resolved: O.J.R. opted not to fetch paywalled `Pleasance 2020` (`POG570` somatic/RNA data already directly sequence-verified).
- **Next Stage:** Cleanly locked and handed off to **Claude Opus for Stage `M6.5`** single-PDF typesetting (`manuscript/weft_repair_manuscript.pdf`).


---

## Entry 024 — Pre-Posting Upgrade (Germline Utility, Audited Post-Hoc `YTCA`/`TCR` Controls) & `684bc78` Sync — 2026-12-11

- **Step 1 (`examples/run_germline_projection.py` + `tests/test_germline_example.py`):**
  - Added a standalone one-command CLI utility reproducing `1000G chr20` `VCN` `(+2,+3) RC-odd | RC-even6` 50-kb block-sandwich statistics bit-for-bit against [`results/v04_vault_final_confirmatory.json`](results/v04_vault_final_confirmatory.json) (`n_vcn_noncpg_c_snvs = 321,548`, `VCN_CG_vs_CT`: `alpha = 0.1507, se = 0.0214, Z = 7.05, p = 1.831e-12`; `VCN_CA_vs_CT`: `alpha = 0.1455, se = 0.0210, Z = 6.95, p = 3.744e-12`; `Ran 1 test in 0.702s OK`).
- **Step 2 (`splits/POSTHOC_TCR_YTCA_SPEC.md`, [`scripts/p3_posthoc_ytca_and_tcr.py`](scripts/p3_posthoc_ytca_and_tcr.py) → [`results/p3_posthoc_ytca_and_tcr.json`](results/p3_posthoc_ytca_and_tcr.json)):**
  - Locked pre-run rules in [`splits/POSTHOC_TCR_YTCA_SPEC.md`](splits/POSTHOC_TCR_YTCA_SPEC.md) BEFORE any transcription-strand computation. Spawned fresh internal code reviewer (`d88f215d-ef94-4d1c-a234-3db56f899d70`), resolved 5 runtime/`p3b` parity bugs (`p3b.load_cosmic_v3(p3b.COSMIC_V3_TXT)` full-precision table, `cr1` key names, `v03.TEMPLATE_JSON`, `holm_bonferroni` dict, paired 50-kb `c_vec`) plus 4 edge-case guards, and fixed `p_2s_sand` JSON serialization before final run (`278.36s`).
  - **Polarity Positive Control Gate PASS:** `non-PCAWG` `SBS7a C>T` `NTS > TS` (`ratio = 0.8035, Z = -155.75`), `SBS4 C>A` `TS > NTS` pyrimidine (`ratio = 1.4955, Z = +64.96`). Exact APOBEC SNV parity verified (`non-PCAWG`: `367,933`; `POG570`: `296,955`).
  - **Analysis A (`POG570` True `YTCA`/`RTCA`, `+1 = A` Enforced):** Both motifs replicate strongly on `SBS13 C>G vs C>A` (`YTCA`: `44` donors, `gamma = +0.8639 ± 0.0555`; `RTCA`: `44` donors, `gamma = +0.7441 ± 0.0783`; `YTCA − RTCA` `Δγ = +0.0663 ± 0.0872, p_TOST = 0.00368`) and `C>G vs C>T` (`+0.7821` / `+0.7283`), reported strictly as sequence motifs (`Petljak 2022` / `Petljak & Maciejowski 2020`).
  - **Analysis B (Transcription-Strand `TS − NTS` Conditional `Δγ` TOST `±0.30`):** Bounded within `±0.30` in `non-PCAWG` (`Δγ = -0.1498 [-0.2849, -0.0147], Holm p_TOST = 0.01468`, noting CI sits just inside `-0.30` and excludes `0`; `Genic−Intergenic` `+0.0421, p_TOST = 3.77e-7`) and `POG570` (`Δγ = -0.0624 [-0.2505, +0.1256], Holm p_TOST = 0.01329`; `Genic−Intergenic` `+0.0185, p_TOST = 3.72e-6`), and centred near zero on `SBS13 C>G vs SBS2 C>T` (`+0.0421` and `+0.0074`, `p_TOST <= 3.18e-11`). On `1000G chr20` `VCN`, transversion splitting holds strongly intergenically (`Z = +5.65 / +6.30`) and genically (`Z = +4.19 / +3.91`), with non-significant paired 50-kb `TS − NTS` differences (`p = 0.0545 / 0.410`).
- **Step 3 ([`manuscript/draft.md`](manuscript/draft.md) Overhaul + `684bc78` Process-Free Compliance):**
  - Integrated all 5 verified prior-art refs (`[8, 9]` Laursen *et al.* `arXiv:2207.02677` / `arXiv:2604.21662`, `[12]` Duan *et al.* 2018 *Genome Biol.* **19**, 132 [verified Chaorui Duan], `[13]` Liu & Samee 2023 *NAR*, `[26]` Petljak & Maciejowski 2020 *DNA Repair*) with sequential citations `[1]`–`[43]`, downgraded `SBS2` honestly in Table 1 (`subset of SBS13; CI 0.834 < max draw 0.843`), elevated `±0.30` replication invariance & shared-cohort disclosure into the Abstract, removed `Extended Data Note 1` and moved the complete negative-result/correction ledger into plain-prose `Supplementary Note 1`, enforced whole-paper `684bc78` process-free lint rules (`0` banned tokens, `0` body backticks, `0` US spellings, `246`w Abstract), and added the exact closing AI declaration (`Gemini Neon`, `Claude Fable 5.2`, `Claude Opus 5.5`).
- **Next Stage:** Claude Opus 5.5 `M6.5` Pass 2 (move `edfig1_governance` → repo-only `figures/process_governance`, renumber scientific ED Figs → `1–2`, sync `scripts/build_manuscript_pdf.py` to `684bc78`, and recompile `manuscript/weft_repair_manuscript.pdf`).


---

## Entry 025 — Round-2 Empirical Diagnostics (Mirrored 2×2, Haar Null, Clustering & Homopolymers) & Option-1 Manuscript Reframe — 2026-12-11

- **Empirical Diagnostics ([`scripts/p3_posthoc_r2_diagnostics.py`](scripts/p3_posthoc_r2_diagnostics.py) → [`results/p3_posthoc_r2_diagnostics.json`](results/p3_posthoc_r2_diagnostics.json), `519.93s`):**
  - Reviewed first by fresh internal reviewer (`5ff68de1-bb97-4d97-850a-6601f5d00434`), catching and fixing asymmetric foreground-only homopolymer masking and `40,000`/class cap parity on `1000G chr20` and `HGDP chr21`.
  - **Mirrored 2×2 (`Side × Parity`):** On germline/DNM rate contrasts, `(-3,-2)` is strongly `RC-odd` dominated (`cond RCE/RCO per df`: `0.28×` `1000G chr20`, `0.16×` `deCODE`, `0.35×` `HGDP`), refuting a simple upstream-even/downstream-odd rule; on somatic APOBEC, `(+2,+3)` `SBS13 C>G` vs `SBS2 C>T` is `5×` larger and `RC-odd` dominated (`non-PCAWG T9 = 2,428.85`, `E/O = 0.511`; `POG570 2,150.82`, `E/O = 0.413`) relative to mirrored `(-3,-2)` (`460.04` `E/O = 2.524` and `381.38` `E/O = 2.846`), with `5×` `RCO/df` drop on `SBS13 C>G vs C>A`.
  - **Haar Random 3-df Null inside 6-df `RC-even` (`10,000` draws) & 16-Cell Breakdown:** At `(-5,-4)`, `T3` (`ΔG`/Roll/Twist) captures `63.7%` in `1000G chr20` (`p_haar = 0.3106` vs null `49.7% ± 24.6%`), `74.5%` in `deCODE` (`p_haar = 0.228`), and `95.3%` in `HGDP chr21` (`p_haar = 0.0236`), led by palindromic `AT` depletion (`Z = -4.33` to `-6.10`) rather than specific thermodynamic localisation.
  - **Clustered (`kataegis`/`omikli`) vs Dispersed APOBEC & Homopolymers:** Excluding `>=4 bp` runs (`12.8–12.9%` of SNVs) leaves `SBS13 C>G vs C>A` intact (`+0.6131` external, `+0.6487` `POG570`); `SBS13 C>G vs C>A` passes `±0.30` TOST at both `≤2 kb vs >20 kb` (`Δγ = -0.0149 [-0.255, +0.225]`, `p = 0.00998` external; `+0.0949 [-0.104, +0.294]`, `p = 0.0216` `POG570`) and `10 kb`, while strict `≥3`-SNV `kataegis` `C>G vs C>T` reaches `+1.0877` in `non-PCAWG`.
- **Option-1 Reframe ([`manuscript/draft.md`](manuscript/draft.md), [`manuscript/FIGURE_SPEC.md`](manuscript/FIGURE_SPEC.md)):**
  - Retitled and anchored around **Chan, Resnick & Gordenin (2013)**, corrected abasic-site insertion chemistry (`C`→`C>G`, `T`→`C>A`, `A`→`C>T`), `3'→5'` primer–template geometry, accurate positioning against `Zhu et al. (2017)`, added 7 newly verified citations (`[1]`–`[50]`), cleaned `R³⊗R³` / register / `Supplementary Note 1` / `S1–S5`, and prepared the **Phase-4** handoff brief for Claude Opus 5.5 (`4` Main + `3` ED figs + `build_manuscript_pdf.py`).


---

## Entry 026 — Round-3 Post-Hoc Stratification (Co-Primary `C>G vs C>T`, `P >= 0.95`, `TCN`, Tumour Types & 16-Dinucleotide ORs) + Pre-Submission Polish — 2026-12-11

- **Empirical Suite ([`scripts/p3_posthoc_r3_stratification.py`](scripts/p3_posthoc_r3_stratification.py) → [`results/p3_posthoc_r3_stratification.json`](results/p3_posthoc_r3_stratification.json), `216.02s`):**
  - Pre-run reviewed by fresh internal auditor (`9b24a3e7-41aa-4c96-b2b3-63b7e7e9876e`), fixing `p3_posthoc_r2_diagnostics.json` collation key names, `math.isfinite` LOO jackknife guards in `eval_rfd_dd`, unique per-organ seeds, and explicit `K_inf` raw-subtype accounting; built-in assertions verified exact parity with all 4 frozen confirmatory JSONs (`<= 2e-4`).
  - **Co-Primary & `P >= 0.95` Purity:** `SBS13 C>G vs SBS2 C>T` reaches `+0.7701` (`K=48`), `+0.7206` (`K=48`), `+0.7362` (`K=192`, `p = 3.90e-80`), `+0.7412` (`K=76`, `p = 1.42e-51`); at `P >= 0.95` (`C>G:C>A` = `12.81:1` ext, `19.18:1` POG570), `C>G vs C>A` rises to `+0.7696` (`K=16`) and `+0.7600` (`K=12`), converging on `C>G vs C>T` (`+0.7932`, `+0.7821`).
  - **Dual-Contrast Confounders:** On `C>G vs C>A`, RFD passes `±0.30` in `non-PCAWG` (`+0.0470 ± 0.0664`, `p = 6.91e-5`, `K=238`) while `PCAWG val` (`-0.2422 ± 0.1810`, `K=63`) and `POG570` (`-0.1520 ± 0.1222`, `K=105`) are inconclusive; `TS−NTS`, `Genic−Intergenic`, `YTCA−RTCA`, `≤2 kb`/`10 kb` clustering, and `≥4 bp` homopolymer exclusion pass in both contrasts.
  - **`TCN` & Tumour Types:** `TCA` (`+0.74–1.15`) and `TCT` (`+0.41–0.78`) are strongly positive in every cohort, `TCC` is attenuated positive (`+0.39–0.71`), and rare CpG-adjacent `TCG` is weak/underpowered (`K=2–15`), driving significant `TCN` Cochran's `Q` externally/in POG570 (`p <= 2.69e-4`) while ruling out a single `(+1,+2,+3)` motif artefact. Across tumour types, `C>G vs C>T` shows non-significant Cochran's `Q` in every cohort (`p = 0.143–0.376`, spanning breast, lung, oesophagus, pancreas, colorectal, cervix, ovary, biliary, head & neck), and `POG570 C>G vs C>A` shows `Q = 4.42` (`p = 0.219`, `I² = 32.2%`) across breast, lung, colorectal, and cervix.
  - **Plain 16-Dinucleotide Ratios & Stratified Mantel–Haenszel ORs (`417` external + metastatic samples, `664,888` APOBEC SNVs):** `AA` (`20.15:1` `C>G:C>A`, `OR_MH = 3.799 [3.510–4.112]`; `2.03:1` `C>G:C>T`, `OR = 2.941`) vs `TC` (`3.77:1`, `OR = 0.363 [0.341–0.386]`; `0.55:1`, `OR = 0.470`) — `5.35×` raw ratio / `10.48×` OR spread (`+2 = A` marginal `OR = 2.910 / 2.764`).
- **Round-3 Manuscript Polish ([`manuscript/draft.md`](manuscript/draft.md), [`manuscript/FIGURE_SPEC.md`](manuscript/FIGURE_SPEC.md), [`manuscript/MANUSCRIPT_CHECKLIST.md`](manuscript/MANUSCRIPT_CHECKLIST.md)):**
  - Adopted biological Title A, promoted new plain-language effect sizes + `TCN`/tumour-type stability to **Main `Fig. 3` & `Table 2`**, demoted negative germline & pan-signature boundary checks to `ED Figs. 3–4`, fixed `M0–M3` (`M2` = single-site + `RC-even`, `M3` = +`RC-odd`) & `1000G chr20 TS/NTS`, softened parity/"solely"/"3′-side-specific" language, updated `Chan et al. 2013` (`CAN1` 530 & 718), removed benchmark/machine register, and updated [`manuscript/FIGURE_SPEC.md`](manuscript/FIGURE_SPEC.md) for **Claude Opus 5.5 `M6.5` Pass 4**.

---

## Entry 027 — Round-4 Marginal-vs-Pairwise Decomposition, `(-3,-2)` Single-Base Mirror, `1,536` Pentanucleotides & Tightening Pass — 2026-12-11

- **Literature & Reference Checks:**
  - Verified **DeWeerd *et al.* (2022)** (*Cell Rep.* **38**, 110555; `PMC9283007`) verbatim from Europe PMC full-text XML (`+2 = G` preference in APOBEC3A `DT40` and `PCAWG` `TCA`, enhanced when evaluating `C>T` mutations in `YTCAG`) and confirmed COSMIC `v1.0–v3.6` public downloads publish `SBS-96` rather than `SBS-1536`.
- **Empirical Suite ([`scripts/p3_posthoc_r4_marginal_and_mirror.py`](scripts/p3_posthoc_r4_marginal_and_mirror.py) → [`results/p3_posthoc_r4_marginal_and_mirror.json`](results/p3_posthoc_r4_marginal_and_mirror.json), `165.61s`):**
  - Pre-run reviewed by fresh internal auditor (`1643726a-bf1e-4b1f-90d5-90019440f0a8`), catching and fixing all 3 `[BLOCKING]` issues (`wp.CHI_R/CHI_S/CHI_K` with `0.5` unit normalization, inactive `N0==0` masking in WLS `R²`, `K_act` scaling in CR1 `V_sand`) plus 4 cleanups; built-in parity assertions matched R3 combined counts (`301,150/40,465/323,273`) and `+2 = A` OR (`2.9097`).
  - **Single-Base Polarity (`+2/+3` vs `-3/-2` across `417` WGS samples):** `+2` `A/T OR = 3.214 [3.027, 3.412]` (`C>G vs C>A`) and `2.464 [2.402, 2.527]` (`C>G vs C>T`; `+2 = A` `2.910 / 2.764`; `+2 = G` `C>T` enrichment `OR = 0.630`); `+3` `A/T OR = 2.307 / 1.512` and `G/C OR = 2.071 / 1.881`. Upstream `(-3,-2)` shows 2.1–2.7× smaller 15-df deviance, near-neutral `-3` (`A/T 1.186 / 1.168`), and a distinct `-2` pyrimidine profile led by `-2 = C` (`1.973 / 1.546`) vs `-2 = T` (`0.512 / 0.574`) with `-2 = A` near unity (`0.997 / 1.179`).
  - **`15`-df Additive vs Pairwise Deviance & WLS `R²` Decomposition:** Additive single-position effects capture **`91.2%` of deviance (`90.2%` `R²`)** on `C>G vs C>A` and **`87.7%` (`87.4%` `R²`)** on `C>G vs C>T`; residual `9`-df pairwise absorbs **`8.8%` / `12.3%`**, within which conditional `3`-df RC-odd accounts for **`20.0%` / `31.2%`** of pairwise deviance in combined `417` samples (`38.4%` / `42.8%` in held-out PCAWG; `1.9%` / `3.9%` of total `R²`), collapsing at `(-3,-2)` to `8.8%` / `13.5%` (`1.1%` / `0.7%` of total `R²`).
  - **Empirical `1,536` (`YTCA`/`RTCA`/`YTCT`/`RTCT`) & `TCN`:** Both `YTCA` (`+2 A/T OR = 5.43 / 4.39`; `+2 = A` `49.8%` of `C>G`) and `RTCA` (`4.89 / 4.25`; `51.9%` of `C>G`) show full `+2 = A` `C>G` shift alongside DeWeerd-matching `+2 = G` `C>T` enrichment (`35.0%` / `30.6%` of `C>T`, `OR = 0.671 / 0.691`), while `TCT` attenuates single-base `+2` more on `C>G vs C>T` (`1.26`) than `C>G vs C>A` (`1.83`) consistent with either `+1` primer-terminal modulation or non-APOBEC `C>T` admixture.
- **Manuscript Tightening ([`manuscript/draft.md`](manuscript/draft.md), [`manuscript/FIGURE_SPEC.md`](manuscript/FIGURE_SPEC.md), [`manuscript/MANUSCRIPT_CHECKLIST.md`](manuscript/MANUSCRIPT_CHECKLIST.md)):**
  - Switched to Title A, trimmed Abstract (`216` words, `0` citations), added `[19]` DeWeerd 2022 (`[1]`–`[51]` sequential; updated `DOI_EXEMPT`), swapped `§2.2` (`Fig. 2`, `Table 1`) & `§2.3` (`Fig. 3`, `Table 2`), condensed `§2.5` germline-only (`ED Fig. 3`, `Table S4` without pan-signature rows, removed `ED Fig. 4` & `Methods 4.4`, renumbered `Methods 4.4`), scrubbed `"minor-groove"`/`"Round-2"`/`"Round-3"`/`"Plain-language"`/`"confirmatory tallies"`/`"establish"`, and briefed **Claude Opus 5.5 `M6.5` Pass 5**.

---

## Entry 028 — Round-5 Option-A Lean Overhaul (`(+1,+2)` Parity, Yeast & Human Single-Enzyme/KO Clones, `+2` Confounders & *CAN1* Verification) — 2026-12-11

- **Literature, *CAN1* & CrossRef Verification:**
  - Verified Chan, Resnick & Gordenin (2013) *CAN1* sites verbatim from NCBI PMC XML (`PMC3825800`) and byte-for-byte against `sacCer3.fa.gz` (`CAN1`/`YEL063C`, chrV minus strand `31694..33466`): `C530` (`5′-AGTGATTGCC[C]AAGAAAACCA-3′`, `(+2,+3) = AG`, top human `C>G:C>T` dinucleotide `2.06:1`) vs `C718` (`5′-ATTAGAAACC[C]GATAATGGCT-3′`, `+1 = G`, `(+2,+3) = AT`).
  - Verified 6 new TLS/UNG/MMR citations via CrossRef (`Eftedal et al. 1993`, `Nair et al. 2005`, `Shibutani et al. 1997`, `Pagès et al. 2008`, `Kim et al. 2011`, `Mas-Ponte & Supek 2020`), yielding `[1]`–`[53]` sequential citations (`DOI_EXEMPT = {19: "arxiv.org", 20: "arxiv.org", 27: "ISBN", 53: "jstor.org"}`).
  - Documented exact `307`-sample external non-PCAWG provenance (`Alexandrov et al. 2020` `WGS_Other`, `29` WGS studies, `149` PCAWG overlaps, `13` `<0.70`, `114` `>5%` `SBS43–60`) and Bayes posterior formula directly in Methods 4.1.
- **Empirical Suite ([`scripts/p3_posthoc_r5_headline_validation.py`](scripts/p3_posthoc_r5_headline_validation.py) → [`results/p3_posthoc_r5_headline_validation.json`](results/p3_posthoc_r5_headline_validation.json), `338.17s`):**
  - Pre-run audited by fresh read-only subagent (`cd6fd8f2-50bc-413b-8e44-c32910c4d44f`), fixing 6 schema/symbol/intercept bugs (`_wls_ssr` intercept, `v04._load_hg19_chroms_and_v21`, direct inverse-variance Cochran's *Q*, etc.).
  - **Block 1 (`(+1,+2)` parity across `TCN`, donor-stratified):** Combined 417 WGS tumours are overwhelmingly `RC-even`: `C>G vs C>A` `74.8%` vs `6.5%` of pairwise deviance (ratio `4.61×`, `RC-odd = 0.62%` of total $R^2$); `C>G vs C>T` `87.0%` vs `0.45%` (`460.5×`, `RC-odd = 0.06%` of $R^2$); yeast `mph1Δ` `9.91×` on `C>G vs C>T`. Keeps primer-terminal base stacking as an active candidate for `+2` and its `+1` dependence.
  - **Block 2 (Sequential Type-I `(+2,+3)` split, combined 417):** `C>G vs C>A`: `+2 = 64.5%` (`60.5%` $R^2$), `+3|+2 = 26.8%` (`29.7%` $R^2$), pairwise `8.8%`; `C>G vs C>T`: `+2 = 71.2%` (`70.5%` $R^2$), `+3|+2 = 16.5%` (`16.9%` $R^2$), pairwise `12.3%`.
  - **Block 3 (Yeast `Puzon 2026`, `98,079` SNVs):** `mph1Δ` (`29` clones) `+2 A/T OR = 2.46 [1.96–3.09]` (`C>G vs C>A`), `2.65 [2.45–2.87]` (`C>G vs C>T`), `C>A vs C>T = 0.95 [0.76–1.19]`, `WT = 2.42 [1.88–3.11]`, cross-genotype `mph1Δ C>G vs ung1Δ C>T = 2.01 [1.88–2.15]`, and `mph1Δ C>T vs ung1Δ C>T = 0.786` (`p = 1.17e-17`).
  - **Block 4 (`Petljak 2022`, `194` clones):** `A3B_KO` (A3A-only) `3.15 / 2.43`; `A3A_KO` (A3B-only) `2.16 / 1.86`; `WT` `2.10 / 1.97`; `A3A_A3B_KO` `0.97 [0.51–1.86]` (null); `REV1_KO` cuts `C>G` share `39.3% → 23.7%` vs isogenic `WT` while retaining `+2 A/T OR = 1.75 [1.31–2.35]` (`C>G vs C>T`) / `2.84 [0.99–8.14]` (`C>G vs C>A`); `UNG2_KO` `96.6%` `C>T` (`OR = 1.03 vs WT C>T`, `p = 0.60`).
  - **Blocks 5–7 (Normal epithelium, `+2` confounders & tumour types):** `Wang 2023` `2.43 / 2.72`, `Lawson 2020` `2.01 / 2.37`; `P ≥ 0.95` rises `3.21 → 3.92` and `2.46 → 2.82`; `RFD` (`0.91–1.03`), `TS/NTS` (`1.03` / `1.095`), clustering/kataegis (`0.99–1.09`), and homopolymer removal (`3.17 / 2.58`) hold; 8 organs show uniform `C>G vs C>T` (*Q* `= 4.72`, `df = 7`, *p* `= 0.694`, $I^2 = 0.0\%$).
- **Lean Option-A Manuscript & Handoff ([`manuscript/draft.md`](manuscript/draft.md), [`manuscript/FIGURE_SPEC.md`](manuscript/FIGURE_SPEC.md), [`manuscript/MANUSCRIPT_CHECKLIST.md`](manuscript/MANUSCRIPT_CHECKLIST.md)):**
  - Adopted new title (`An adenine two bases 3′ of the deaminated cytosine favours C>G outcomes in APOBEC mutagenesis`), streamlined to **4 Main (`Fig. 1–4`) + 2 ED (`ED Fig. 1–2`)** figures (dropping `ED Fig. 3` germline, `Fig. 1b` comparator bars, `Fig. 4d` Moore/NanoSeq) + **3 Main Tables + 5 Supplementary Tables (`S1–S5`)**, scrubbed all body/table backticks and workflow jargon, passed fresh post-run parity/register audit (`a03a0528`, resolving 3 wording/attribution catches on `UNG2_KO` transversions, `r = +0.95` vs `49`-tumour `G²_dd = 161.9`, and `2–4%` total-variance RC-odd attribution), and briefed **Claude Opus 5.5 `M6.5` Pass 6**.

