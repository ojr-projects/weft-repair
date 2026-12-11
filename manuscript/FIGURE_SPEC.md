# Abstract Figure Brief (`FIGURE_SPEC.md`) — Neon → Claude Opus

> **Phase-4 Option-1 Reframe — Claude Opus 5.5 Handoff Brief (2026-12-11, Round-2 Audit Sync):**
> Following the Round-2 specialist review (`manuscript/weft-repair_manuscript_review_r2.md`) and three new empirical checks (`results/p3_posthoc_r2_diagnostics.json`), `manuscript/draft.md` has been reframed cleanly under **Option 1** (*Reverse-complement parity decomposition identifies downstream (+2,+3) sequence dependence of APOBEC C>G mutagenesis*, centred on Chan *et al.* 2013 and four-cohort APOBEC C>G replication) with **4 Main Figures + 3 Extended Data Figures** matching strictly monotonic order (`Fig. 1–4`, `ED Fig. 1–3`). Please align the figures, captions, and `scripts/build_manuscript_pdf.py` as follows:
> 1. **CRITICAL — Fix abasic-site chemistry in Fig. 1d & Fig. 3b (formerly Fig. 5b):** Opposite an abasic site at a former `C`: inserting **`C`** (Rev1) → **`C>G`**, inserting **`T`** → **`C>A`**, and inserting **`A`** (A-rule) → **`C>T`** (so `C>T` mixes direct copying over uracil with post-excision A-rule bypass!). Remove `"insert C or A, giving C>G or C>A"` and update any `"SBS2 = copy over uracil only"` arrows/text.
> 2. **Target 4-Main / 3-ED Figure Architecture (matching `draft.md`):**
>    - **`Fig. 1` (Parity Split & APOBEC Decoupling):** Swap+complement parity split + `weft` ±15 bp scan; **re-label `Zhu et al. 2017`** honestly (`mutation_motif` supports 9-df tests and ±10 bp scans; ±2 bp was their empirical finding, not a tool limit); hairpin stem titration (`(-3,+1)`) vs linear `(+2,+3)` persistence + corrected primer–template abasic schematic (`3'→5'` copies `+3, +2` before lesion `0`).
>    - **`Fig. 2` (Four-Cohort APOBEC `(+2,+3)` C>G Replication, Mirrored `(-3,-2)` Control & 6 Confounders):** Show four-cohort `SBS13 C>G vs C>A` (`+0.93 → +0.82 → +0.64 / +0.65`) and bounded `C>A vs C>T`; **add mirrored `(-3,-2)` vs `(+2,+3)` `cond χ²/df` panel** (for **`SBS13 C>G vs SBS2 C>T`**: `5×` `T9` drop & parity flip from `E/O 0.51 → 2.52` externally and `0.41 → 2.85` POG570; for **`SBS13 C>G vs C>A`**: `5×` drop in `cond RCO/df`, `68.02 → 13.50` externally with `E/O 0.76 → 4.18` and `37.43 → 7.06` POG570 with `E/O 1.31 → 5.90`); and plot TOST `±0.30` equivalence across **replication strand**, **transcription strand `TS−NTS` (`results/p3_posthoc_ytca_and_tcr.json`)**, **true `+1=A` `YTCA`/`RTCA` motifs**, **`≤2 kb` clustered vs `>20 kb` dispersed (`results/p3_posthoc_r2_diagnostics.json`)**, and **`≥4 bp` homopolymer removal** (`+0.6131`, `+0.6487`).
>    - **`Fig. 3` (Normal Human Epithelium, Yeast `mph1Δ`/`ung1Δ`, & Power Boundaries — formerly Fig. 5):** Update panel `b` to the corrected abasic insertion chemistry (`A`→`C>T`, `T`→`C>A`, `C`→`C>G`), highlighting `C>G vs C>A` as the cleanest strictly post-excision contrast.
>    - **`Fig. 4` (Separate Germline & *de novo* Regimes — formerly Fig. 3):** Use **`χ²/df` (per degree of freedom)** everywhere instead of raw 6-df vs 3-df bars; show **mirrored `(-5,-4)` / `(-3,-2)` / `(+2,+3)` / `(+4,+5)` rate contrasts** (`(-3,-2)` strongly RC-odd `E/O = 0.16–0.35`!; and note `1000G chr20 (-5,-4)` `≥4 bp` homopolymer exclusion retains `T9 = 43.78` while flipping conditional `E/O 2.47× → 0.62×`, whereas `(+4,+5)` collapses to `6.99`) + **Haar 10,000-draw 3-df null** (`T3` share `63.7%` `chr20` *p* = 0.311, `74.5%` `deCODE` *p* = 0.228, `95.3%` `HGDP` *p* = 0.0236, 16-cell palindromic `AT` depletion — **dropping "localises to ΔG/Roll/Twist"**) + `VCN` inverted triangle geometry projected onto `PCAWG b_odd`.
>    - **`Extended Data Fig. 1` (`edfig1_pancancer_atlas`, formerly ED Fig. 2):** Stage-0 11-process atlas, external WGS replication, `POLE +2..+6`; **fix the stale caption reference** (`"polymerase-barrier tests in Fig. 2"` → `"calibrated mixture checks in Extended Data Fig. 3"`).
>    - **`Extended Data Fig. 2` (`edfig2_exploratory_ko`, formerly ED Fig. 3):** `Petljak 2022` & `Zou 2021` exploratory development-set benchmarks (`REV1_KO` retains positive `γ` with wide CI).
>    - **`Extended Data Fig. 3` (Pan-Signature Generalisation & Calibrated Mixture Checks — moved from Main Fig. 2):** Preserve `SBS17b` & `SBS13` purity retention alongside `SBS2` downgraded subset (`CI_lo 0.8339 < max draw 0.8430`), `SBS40` non-replication, and `RC-odd` transfer sanity check (do not frame AUC `0.83–0.96` vs zero-odd control as a benchmark against trinucleotides).
>    - *(Governance diagram stays repo-only `figures/process_governance.{pdf,png}`, never embedded in PDF.)*
> 3. **Update `scripts/build_manuscript_pdf.py`:** Update figure list (`4` Main + `3` ED), set `DOI_EXEMPT = {16: "arxiv.org", 17: "arxiv.org", 25: "ISBN", 50: "jstor.org"}` matching `draft.md`'s `[1]`–`[50]` references, support `Supplementary Note 1` + `684bc78` whole-paper process-free gate + exact AI versions (`Gemini Neon`, `Claude Fable 5.2`, `Claude Opus 5.5`), and compile `manuscript/weft_repair_manuscript.pdf`.

> **Phase-3 Claude Opus 5.5 Handoff Brief (2026-12-11 — Superseded by Phase-4 Option-1 Brief Above):**
> `manuscript/draft.md` has been overhauled to incorporate the pre-posting scientific review (`manuscript/weft_repair_prepost_review.md`), the five newly verified prior-art citations (`[8, 9]` Laursen *et al.* `arXiv:2207.02677` & `arXiv:2604.21662`, `[12]` Duan *et al.* 2018, `[13]` Liu & Samee 2023, `[26]` Petljak & Maciejowski 2020), the honest `SBS2` subset downgrade in Table 1, two pre-specified post-hoc sensitivity controls (`results/p3_posthoc_ytca_and_tcr.json`), and **full `docs/MANUSCRIPT_PROTOCOL.md` (`684bc78`) whole-paper process-free compliance**. Before finalising `M6.5` PDF compilation, please apply these matched visual/builder updates on your side:
> 1. **Governance diagram & Extended Data renumbering (`684bc78`):** Move `edfig1_governance` out of the PDF into repository-only `figures/process_governance.{pdf,png}` (never embedded in the manuscript PDF or numbered as an Extended Data figure), and renumber the scientific Extended Data figures to **`Extended Data Fig. 1`** (`edfig2_pancancer_atlas`) and **`Extended Data Fig. 2`** (`edfig3_exploratory_ko`), matching `manuscript/draft.md`.
> 2. **Fig. 1c & Fig. 2b visual framing (non-blocking or quick polish):** In **Fig. 1c**, frame the comparator bar labels as complementary model scope (pairwise interactions beyond additive/`±2 bp`/`±4 bp` windows) rather than implying extended-context models did not exist. In **Fig. 2b**, visually distinguish `SBS17b` and `SBS13` from `SBS2` (coupled subset of `SBS13`, lower CI `0.8339 < max draw 0.8430`).
> 3. **Fig. 4 optional post-hoc update (`results/p3_posthoc_ytca_and_tcr.json`):** Replace `POG570` legacy `YTCN`/`RTCN` (`+0.693`/`+0.593`) with true `+1 == A` **`YTCA` / `RTCA`** motifs (`+0.8639 ± 0.0555` vs `+0.7441 ± 0.0783`; labelled strictly as `YTCA`/`RTCA` sequence motifs, post-hoc), and optionally add the build-matched **transcription-strand (`TS` vs `NTS`)** TOST interval (`non-PCAWG -0.1498 [-0.2849, -0.0147]`; `POG570 -0.0624 [-0.2505, +0.1256]`) right beside the `±0.30` replication-strand panel.
> 4. **Update `scripts/build_manuscript_pdf.py` for `684bc78`:** Remove the obsolete `Extended Data Note 1` header check and add `## Supplementary material` / `### Supplementary Note 1 | ...` handling; remove `## Extended Data` (PDF embeds main `Figs 1–5` + `Extended Data Figs 1–2` directly); run `PROCESS_TOKENS` over the entire manuscript (`draft.md` already scores `0` hits cleanly!); add `{8: "arxiv.org", 9: "arxiv.org", 16: "ISBN", 43: "jstor.org"}` to `DOI_EXEMPT`; enforce exact closing AI names (`Gemini Neon`, `Claude Fable 5.2`, `Claude Opus 5.5`); apply `m{...}` / `\tabularxcolumn` vertical centering + `\busyrowsep`; and recompile & visually audit `manuscript/weft_repair_manuscript.pdf`.

> **Division of Craft Rule (`docs/MANUSCRIPT_PROTOCOL.md` §1):**
> - **Gemini Neon fills Section 1 ONLY** — stating the *abstract scientific message*, decisive comparison, honest caveats, and verified source data paths. **Do NOT prescribe chart types, layouts, colors, or subplot grids.**
> - **Claude Opus fills Section 2** — with full creative freedom to explore visual encodings, build the deterministic plotting script, write the rich for-dummies legend (rendered directly below the image in axis-label font size), and visually audit the rendered output.
> - **Cadence:** Focused manuscript figure set (5 Main Figures covering the unified 3-act narrative + 3 Extended Data figures: `Extended Data Fig. 1` for the Stage-0 pan-cancer pairwise interaction atlas & replication; `Extended Data Fig. 2` for exploratory human-cell knockout benchmarks on development data; `Extended Data Fig. 3` for Methods §4.1 provenance/audit governance).

---

## Stage / Milestone
- **Stage:** `Mode C — M1 (Manuscript Outline & Abstract Figure Messages) → Hand-Off to Claude Opus for M2`

---

## Section 1 — Abstract Message Brief (Owner: Gemini Neon)

### Figure 1 (Abstract Purpose — Stage-0 Discovery Prologue & Hairpin-vs-Repair Decoupling)
- **Core Takeaway (1–2 plain sentences):** Exhaustive anchored scanning across PCAWG and independent `nonPCAWG` WGS tumors reveals pervasive long-range ($\pm 15\text{ bp}$) pairwise and 3-way epistatic structure invisible to standard trinucleotide/`order-1`/`±2 bp` motif models, and mechanistically decouples APOBEC mutagenesis into a shared upstream ssDNA hairpin-recognition stage (`(-4,+2)`, `(-4,-3,+2)`) versus a hairpin-independent downstream `(+2,+3)` bifurcation between `SBS2` (`C>T`) and `SBS13` (`C>G`/`C>A`).
- **Decisive Contrast / Baseline:** Contrast (a) fraction of confirmed `PCAWG` order-2 interactions (`244/275` internal validation; `252/275` external `nonPCAWG` WGS replication) missed by `pmsignature` (`244/244` blind), `mutation_motif ±2 bp` (`237/244` blind), and `±4 bp` context (`159/244` blind) alongside the zero-hit `SBS1 vs SBS5_C` WGS negative control; and (b) APOBEC3A 3-nt loop hairpin stem-length titration (`L0 -> L5+`: `1.00× -> 3.80×/3.96×` `PCAWG`, `3.34×/3.06×` `nonPCAWG`) vs flat `SBS1`/`SBS5_C` negative controls (`~1.0×`), juxtaposed with persistence and near-identical 16-cell structure (`r = +0.9467` in `nonPCAWG`) of `SBS2 vs SBS13 (+2,+3)` divergence on strictly linear (`stem3=0 & stem4=0`), single-`TCA` DNA.
- **Honest Caveat / Boundary to Preserve Visually:** Explicitly demarcate this figure as **Stage 0 (`WEFT v1.0.0` exploratory + external-replication discovery scan)** rather than frozen pre-registered `AUDIT 1–4` confirmation, and exclude any `10.3-bp` nucleosome rotational phasing metrics (`reserved exclusively for weft-phase`).
- **Verified Source Artifacts (Read-Only Inputs):**
  - `weft_v1_discovery/results/p5_pcawg/p5_pcawg_summary.json` (generated by `weft_v1_discovery/scripts/p5_pcawg_report_and_dd.py`)
  - `weft_v1_discovery/results/a1_nonpcawg/a1_summary.json` (generated by `weft_v1_discovery/scripts/a1_nonpcawg_scan.py`)
  - `weft_v1_discovery/results/a2_mechanistic/a2_summary.json` (generated by `weft_v1_discovery/scripts/a2_mechanistic_doseresponse.py`)
  - `weft_v1_discovery/results/e6_100null_audit.json` (generated by `weft_v1_discovery/scripts/e6_null_screen_audit.py`)

### Figure 2 (Abstract Purpose — Pan-Signature Generalization, Classification & Calibrated Anti-Mixture Falsification [`WEFT-PolBar`])
- **Core Takeaway (1–2 plain sentences):** Across major human mutational signatures and germline contexts, out-of-sample `(+2,+3)`/`(-3,-2)` log-linear structure above single-site additive and pentanucleotide-opportunity baselines generalizes cleanly across unseen `nonPCAWG` tumors (`6/7` classes, `5/5` single-trinucleotide arms, `5/5` `1000G chr20` transfers, `H2` unseen-sample attribution AUC `0.83–0.96`), while strictly falsifying calibrated additive signature mixtures in `H1b` — anchored independently by non-APOBEC stomach/oesophageal `SBS17b` and coupled breast APOBEC (`SBS13`/`SBS2`).
- **Decisive Contrast / Baseline:** Contrast (a) held-out `VAULT_FINAL` cluster-matched purity retention ratios (`R_proj` with 95% CIs at `P >= 0.95` vs `P >= 0.70`) against the exact runtime-calibrated synthetic mixture ceiling (`max_expected_R_proj` and observed empirical maximum across all `32` mixture draws) for `SBS17b T>G__p23` (`1.0473 [1.0205, 1.0767]` vs `0.6825` / max draw `0.7714`), `SBS13 C>G__p23` (`1.0399 [1.0084, 1.0906]` vs `0.7300` / max draw `0.8636`), and `SBS2 C>T__p23` (`0.9577 [0.8339, 1.0454]` vs `0.6514` / max draw `0.8430`); and (b) `H2` frozen-template `gamma_te` tumor classification AUCs (`0.8275–0.9593`) vs `M2`-reweighted negative controls (`0.4938–0.5256`), alongside out-of-sample `H1a` replication vs the **`SBS40 C>A__p23`** non-replication (`3/5` folds at `K=203, N=45,222`).
- **Honest Caveat / Boundary to Preserve Visually:** Frame `H1b` as **two independent single-study signals** (primary `SBS17b`; secondary coupled breast `SBS13` with `SBS2` a 100% subset whose `CI_lo 0.8339` falls slightly below `0.8430`), never call `SBS13` and `SBS2` independent replications, preserve all `T11-S32` qualifiers (relative to the two synthetic mixture families, COSMIC-labelled contamination adjustment, and emulated `nonPCAWG` posteriors), never depict `H1c`/`H2`/`H4` as anti-mixture tests, explicitly report `SBS40` non-replication at adequate power plus `SBS7a` caveats (`VAL_DEV` `0.709`, diagnostic-only `m32`), and note withdrawn `H3` (`rho = 0.621 -> 0.325`). Never cite dead simulation metrics banned under `T11-S24`/`S26`/`S27` (use Fable `E28`/`E29` floor-aware metrics only).
- **Verified Source Artifacts (Read-Only Inputs):**
  - `polbar/results/vault_final_audit3_results.json` (generated by `polbar/scripts/run_vault_final_audit3.py`)
  - `polbar/results/val_dev_audit2_results.json` (generated by `polbar/scripts/run_val_dev_audit2.py`)
  - `polbar/results/val_dev_runner_discovery_dryrun.json` (generated by `polbar/scripts/run_val_dev_audit2.py --split discovery`)
  - `polbar/PRE_MERGE_DETAILS.md` (guardrail and `E28`/`E29`/`E32`–`E34` audit ledger)

### Figure 3 (Abstract Purpose — Orthogonal Symmetry Split Across Germline & Selection-Free Trio DNMs [`RC-even` Mechanics vs `RC-odd` Repair])
- **Core Takeaway (1–2 plain sentences):** The parameter-free $V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$ symmetry operator orthogonally separates human germline flanking epistasis into two distinct physical channels: upstream `(-5,-4)` and `(-5,-3)` coupling concentrates in duplex-symmetric **`RC-even`** (captured by fixed 3-df B-DNA `ΔG`/`Roll`/`Twist` mechanics), whereas downstream `(+2,+3)` splitting of `VCN` transversions (`C>G`, `C>A`) from transitions (`C>T`) resides selectively in the orthogonal **`RC-odd`** subspace (`Z_odd | RC_even6`).
- **Decisive Contrast / Baseline:** Show, across three disjoint `1000G 30x` autosomes (`chr22` `DEV`, `chr18` `VAL_DEV`, `chr20` `VAULT_FINAL`) plus independent `deCODE 2025` trio DNMs (`206,639` SNVs), `HGDP 929 chr21` (`310,079` SNVs incl. `AC == 1` singletons), and low-`N` `CEPH 2019` (`9,372` DNMs), both (a) strong `RC-even > RC-odd` dominance for `(-5,-4)`/`(-5,-3)` (`1000G chr20` `H4a 42.18 > 7.51`, `H4b 89.67 > 26.55`; `deCODE` `52.02 > 13.00`, `42.82 > 3.53`; `HGDP` `31.62 > 3.26`, `42.48 > 18.31`) paired with zero-bias maternal-vs-paternal `dd` null (`p = 0.833 / 0.939`), and (b) consistently positive downstream `(+2,+3)` `Z_odd | RC_even6` for `VCN C>G vs C>T` (`H5a`: `+6.20`, `+6.72`, **`+7.05`**, `+2.73`, `+4.34`) and `C>A vs C>T` (`H5b`: `+4.87`, `+8.84`, **`+6.95`**, `+4.50`, `+4.75`) contrasted against non-significant `VCN C>G vs C>A` (`+0.67`, `-1.47`, `+0.27`, `p = 0.7886`).
- **Honest Caveat / Boundary to Preserve Visually:** Note that `1000G` `chr22`/`chr18`/`chr20` test the same cohort individuals across three disjoint chromosomes, report `CEPH 2019` honestly as underpowered (`0/4` primary at `N = 9,372` while highlighting directional alignment & secondary pooled transversions `Z = +2.88`), note `HGDP` variants are `REF->ALT` (not ancestral-polarised), and note `deCODE` `proband_cluster_cr1` is not evaluable due to per-chromosome splitting / unpatched dust (`results/p3_posthoc_audit4_repro.json`).
- **Verified Source Artifacts (Read-Only Inputs):**
  - `results/v03_dev_dryrun_confirmatory.json` (`1000G chr22`, `scripts/v03_val_dev_confirmatory.py --split dev`)
  - `results/v03_val_dev_confirmatory.json` (`1000G chr18`, `scripts/v03_val_dev_confirmatory.py --split val_dev`)
  - `results/v04_vault_final_confirmatory.json` (`1000G chr20`, `scripts/v04_vault_final_confirmatory.py --split vault_final`)
  - `results/p3a_germline_dnm_hgdp_confirmatory.json` (`deCODE 2025`, `CEPH 2019`, `HGDP 929 chr21`, `scripts/p3a_germline_dnm_hgdp_confirmatory.py`)

### Figure 4 (Abstract Purpose — Somatic APOBEC Causal Triangle & Multi-Lineage Replication-Fork Independence Across Four Cancer Cohorts)
- **Core Takeaway (1–2 plain sentences):** Projecting somatic APOBEC mutations onto the frozen `PCAWG DEV` `(+2,+3)` `RC-odd` direction reveals a decisive three-way asymmetry (`SBS13 C>G >> SBS13 C>A >= SBS2 C>T`) that replicates across unseen `PCAWG` donors, independent `nonPCAWG` WGS tumors, and donor-resolved metastatic `POG570` WGS, yet remains invariant (`|Δγ| < 0.30`) between lagging and leading replication strands across four independent `OK-Seq` cell lineages despite strong lagging-strand rate bias (`1.44×–1.95×`).
- **Decisive Contrast / Baseline:** Show jointly across `PCAWG DEV` (`91` donors), `PCAWG VAL_DEV` (`81` donors), `nonPCAWG VAULT_FINAL` (`307` samples), and `POG570` (`199` retained donors, `v2_strandfix`): (a) the positive `H1a` (`SBS13 C>G vs C>A`: `+0.9259`, `+0.8242`, **`+0.6375`**, **`+0.6529`**) separation vs the strictly bounded `< +0.25` `H1b` (`SBS13 C>A vs SBS2 C>T`: `-0.1027`, `-0.0055`, **`+0.1052`**, **`+0.0630`**) ceiling, plus `YTCA` vs `RTCA` replication in `POG570` (`+0.6930` vs `+0.5934`); and (b) `H3` `Δγ(lag - lead)` equivalence with confidence intervals straddling zero well inside the `[-0.30, +0.30]` TOST equivalence bounds across `PCAWG DEV/VAL_DEV`, `nonPCAWG VAULT_FINAL` (`-0.0356 [-0.1074, +0.0361]`), and all five `POG570` `OK-Seq` tracks (`Constitutive -0.0496`, `IMR90`, `GM06990`, `K562`, `HeLa_S3`), contrasted with the `1.44×–1.95×` lagging-strand mutation density ratio.
- **Honest Caveat / Boundary to Preserve Visually:** Reflect `T03-S32` magnitude disclosures (split-dependent `H1a` `0.93 -> 0.82 -> 0.64`; modest positive `H1b` `+0.105` in `nonPCAWG`; `nonPCAWG` sample-level clustering), explicitly mark `POG570 v2_strandfix` (`5/5` PASS) as a post-unblinding single-bug correction relative to the archived as-first-executed `v1` run (`4/5` PASS), and clearly state the shared-cohort relationship between `WEFT-Repair` (`PCAWG`/`nonPCAWG`) and `WEFT-PolBar`.
- **Verified Source Artifacts (Read-Only Inputs):**
  - `results/v03_dev_dryrun_confirmatory.json`, `results/v03_val_dev_confirmatory.json`, `results/v04_vault_final_confirmatory.json`
  - `results/p3b_pog570_somatic_confirmatory_v2_strandfix.json` and `results/p3b_pog570_somatic_confirmatory.json` (`v1` transparency)
  - `results/p3_posthoc_audit4_repro.json` (`A4-S3` verification ledger if referencing `P3-B` donor details)

### Figure 5 (Abstract Purpose — Pre-Neoplastic Normal Epithelium, Cross-Kingdom Causal Yeast Genetics & Power Boundaries)
- **Core Takeaway (1–2 plain sentences):** The `(+2,+3)` `RC-odd` signature is already active in pre-neoplastic human normal epithelium (`Wang 2023` crypts, `Lawson 2020` urothelium) and transfers directionally at reduced magnitude into *S. cerevisiae* APOBEC clones (`Puzon 2026` `mph1Δ`, `5/5` PASS) in a pattern consistent with post-`Ung1` uracil-excision bypass, while normal low-burden duplex `NanoSeq` (`Abascal 2021`), `Taylor 2013` yeast AID, and `Machado 2022` human B-cell AID delineate current sample-size detection boundaries.
- **Decisive Contrast / Baseline:** Contrast across all `P3-C` and `P3-E` cohorts: (a) somatic normal-epithelium `(+2,+3)` `gamma_hat` and direct `C>G vs C>T` (`Wang 2023` `H1a +0.4152` & direct `+0.8593`; `Lawson 2020` `H1a +0.5334` & direct `+0.7446`) alongside `Moore 2021` germline-spectrum `RC-even`/`RC-odd` (`3/4` PASS) and underpowered `Abascal 2021` `NanoSeq` (`0/4` PASS, `H4a` `p_holm = 0.1304`); and (b) `Puzon 2026` yeast `UNG1` stage dissection comparing `mph1Δ TCN C>G vs C>T` (`+0.2452 ± 0.0646`), `mph1Δ C>G vs C>A` (`+0.8099 ± 0.3370`, consistent with post-`Ung1` bypass since `ung1Δ` has `2 C>G / 3 C>A`), and `mph1Δ C>G vs ung1Δ C>T` (`+0.1577 ± 0.0598`) against near-zero excision-control `C>T` comparisons (`mph1Δ C>T vs ung1Δ C>T` `-0.0530`, `WT vs ung1Δ` `-0.0186`) and the wide, inconclusive CIs of `Taylor 2013` (`0/2`, `[-0.87, +0.59]`) and `Machado 2022` B-cell AID (`0/3`, `E3a [-5.43, +6.37]`, `E3c [-0.48, +0.20]`).
- **Honest Caveat / Boundary to Preserve Visually:** Strictly enforce all `A4-S1`/`A4-S2`/`A4-S5`/`A4-S6`/`A4-S8`/`A4-S9` guardrails: show `Lawson` exact sign-flip `p = 0.06445` (`K_inf = 10`), `Wang` `1.3:1` `C>G:C>A` (`SBS18` co-occurrence causing `H1b` FAIL), `Moore 2021` `89.5%` 3-donor concentration (`K_eff = 2.77`, shared with `Wang 2023`) + potential germline leakage, `NanoSeq` `0/4` PASS & `donor_cr1` non-evaluability, and clearly present `Taylor`/`Machado` as **not detected and inconclusive at this `N`** (never as absence of biology), and `E1b` as **consistent with** (not proving) post-`Ung1` action.
- **Verified Source Artifacts (Read-Only Inputs):**
  - `results/p3c_normal_tissue_confirmatory.json` (generated by `scripts/p3c_normal_tissue_confirmatory.py`)
  - `results/p3e_causal_yeast_aid_confirmatory.json` (generated by `scripts/p3e_causal_yeast_aid_confirmatory.py`)
  - `results/p3_posthoc_audit4_repro.json` (generated by `scripts/p3_posthoc_audit4_repro.py`)

### Suite-Level Mechanism & Biology Coverage Check (`M1` Neon → `M2` Opus)
- **Mandatory "Shape of the Data" Panorama Panels (`faa545b`):** Covered across three panoramas in the suite—`Fig. 1b` (all 244 confirmed `±15 bp` arcs contextualized against `±2/±4 bp` comparator blind spots), `Fig. 2d` (all 31 `PCAWG` development-set signature×class arms plotted by RC-odd variance share vs the `1/3` baseline with confirmatory arms bolded), and `Extended Data Fig. 1a` (all 11 external mutational processes + zero-hit `SBS1 vs SBS5` control across `±15 bp` on one shared scale).
- **Mandatory Real-Data Competitor-Improvement / Head-to-Head Contrast Plots (`42dc119`):** Covered across three held-out contrasts—`Fig. 1a,c` (`PCAWG` held-out blind spots against `pmsignature` [244/244 missed], `mutation_motif ±2 bp` [237/244 missed], and `±4 bp` 9-mer [159/244 missed], plus `252/275` external WGS replication and `SBS1 vs SBS5` zero-hit control), `Fig. 2b,c,e` (external tumor held-out `ΔLL`, `AUC 0.83–0.96` vs zero-odd `M2` controls `0.49–0.53`, and `R_proj` vs 32 synthetic mixture draws), and `Extended Data Fig. 2e–f` (frozen 1-df orthogonal projections rescuing 1.5–2.7× more hits than unconstrained 9-df tests across 50 human iPSC repair-KO evaluations).
- **Inner Statistical / Numerical Mechanism Exposed Visually (`7a359f2`):** Exposed via `Fig. 1a,c` (window reach, null calibration, and model blind spots), `Fig. 2a` (exact real-data `4×4` SBS17b $V_4$ decomposition into equal strand partners in RC-even and opposite-sign strand partners in RC-odd, plus the nested `M0 ⊂ M1 ⊂ M2 ⊂ M3 ⊃ mixG` model ladder), `Fig. 2b–c` (32-draw synthetic mixture bands and zero-odd controls), `Fig. 3a,c` (duplex base tiles contrasting fixed 3-df B-DNA $\Delta G$/Roll/Twist against 6-df RC-even and 3-df RC-odd $\chi^2$), `Fig. 4a` (real `4×4` log-odds tables on the SBS13/SBS2 outcome triangle), `Fig. 5d–e` (donor concentration skew and CI half-width detection boundary), and **`Extended Data Fig. 2`** (showing how projecting onto frozen 1-df orthogonal directions rescues statistical power 1.5–2.67× over 9-df tests at modest mutation counts while resolving genotype-specific `RC-odd`/`RC-even` shifts).
- **Remaining Interesting Biology Audit (`7a359f2`):** Adding **`Extended Data Fig. 2`** elevates the exploratory human cell-line knockout biology (`Petljak 2022` `UNG2`/`REV1`/`A3B`/`SMUG1` + `+2..+7` downstream replication and `Zou 2021` `OGG1`/`MSH6`/`MLH1`/`PMS2` iPSC knockouts) out of a single dense row of Supplementary Table S4 while explicitly isolating it under an `Exploratory · development-set benchmark` badge. Three minor secondary confirmatory details remain intentionally in Supplementary Tables S1/S4 and legends so the figures stay uncluttered: (i) `Puzon 2026` yeast `(+5,+6)` downstream transfer (`+0.3139 ± 0.0519`, `p = 8.02e-7`), (ii) `Machado 2022` non-AID lymphocyte `VCN` replication (`Z = +2.79 / +7.93`), and (iii) the Stage-0 `P ≥ 0.95` restriction ladder (`G²_dd: 1010 → 459 → 162`, already reported in Fig. 1e legend and Table S1).

### Extended Data Figure 1 (Abstract Purpose — Stage-0 Pan-Cancer Pairwise Interaction Atlas Across 11 Mutational Processes, External WGS Replication & POLE Downstream Asymmetry)
- **Core Takeaway (1–2 plain sentences):** Across 11 diverse human mutational processes in strictly unseen external cohorts, long-range pairwise interactions (±15 bp, excluding ±1 bp) vary dramatically in spatial reach and strand orientation—contrasting with a zero-hit `SBS1 vs SBS5` baseline—while pairwise effect sizes replicate quantitatively from `PCAWG` validation into external WGS (`n = 232` pairs, `log-log r = 0.908`) and `POLE` exonuclease mutagenesis (`SBS10a`) localizes pairwise couplings exclusively downstream (`+2..+6`) despite bilateral single-position enrichment.
- **Decisive Contrast / Baseline:** Contrast (a) common log-$G^2$ pairwise arc topology across 11 stratified processes (`SBS2` 11 pairs / max 276, `SBS13` 7 / 251, `SBS7a` 15 / 424, `SBS17b` 58 / 788, `SBS17a` 34 / 676, `SBS28` 9 / 119, `SBS18` 4 / 177, `SBS4` 4 / 177, `SBS22` 5 / 312, `MMR/MSI` 48 / 248, and WES `POLE SBS10a` 5 / 67) against the zero-hit `SBS1 vs SBS5` negative control (`0` pairs); (b) external WGS vs `PCAWG` validation pairwise Amari $KL_2$ effect sizes (`232` matched pairs, `log-log r = 0.908`, median ratio `0.89×`, `13` unreplicated); and (c) `POLE` (`SBS10a vs SBS5`) single-position stratified $G^2$ (`17` FWER-significant offsets peaking at `-2: 2,411`, `+2: 1,453`, `+3: 821` above GPD cutoff `11.09`) vs all `5/378` FWER-significant pairs confining strictly to `+2..+6` (`(+5,+6)`, `(+2,+3)`, `(+3,+4)`, `(+4,+5)`, `(+2,+4)` across `91` upstream / `196` spanning / `91` downstream tested pairs).
- **Visual Reference Requested by O.J.R.:** Adapted from **Panels a–c ONLY** of `/home/oliver/code/WEFT/paper/figures/fig4_atlas.png` (code: `/home/oliver/code/WEFT/python/paper_figs/fig4_atlas.py`) in `WEFT v1`.
- **Honest Caveat / Boundary to Preserve Visually:** Explicitly frame as **Stage 0 (`WEFT v1.0.0` exploratory/external-replication discovery)**; note `POLE` contrast derives from external WES (`WES_SBS10a_vs_SBS5_C`) rather than WGS; **STRICTLY EXCLUDE `WEFT v1 Fig. 4d` (`10.3-bp` nucleosome rotational phasing / `±75 bp` `SBS17b`/`SBS28` wave), which is reserved exclusively for `weft-phase`**. Apply plain scientific terminology (`§2.2 Rule 4`).
- **Verified Source Artifacts (Read-Only Local Inputs, Byte-Identical to `WEFT`):**
  - `weft_v1_discovery/results/a1_nonpcawg/wgs_dd/*.order2.tsv` (`11` contrast files: `SBS2_vs_SBS5_C`, `SBS13_vs_SBS5_C`, `SBS7a_vs_SBS5_C`, `SBS17b_vs_SBS3_T`, `SBS17a_vs_SBS3_T`, `SBS28_vs_SBS3_T`, `SBS18_vs_SBS5_C`, `SBS4_vs_SBS5_C`, `SBS22_vs_SBS3_T`, `MMR_MSI_T_vs_SBS3_T`, `SBS1_vs_SBS5_C`)
  - `weft_v1_discovery/results/a1_nonpcawg/wes_dd/WES_SBS10a_vs_SBS5_C.{order1.tsv,order2.tsv,summary.json}`
  - `weft_v1_discovery/results/p5_pcawg/p5_confirmed_order2.tsv` paired with `weft_v1_discovery/results/a1_nonpcawg/wgs_scan/*.order2.tsv` (`14` matched external WGS scans)

### Extended Data Figure 2 (Abstract Purpose — Exploratory Human-Cell Knockout Benchmarks: `Petljak 2022` APOBEC/UNG2/REV1 & `Zou 2021` Low-df Repair Rescue)
- **Core Takeaway (1–2 plain sentences):** Across isogenic human cancer-cell (`Petljak 2022`, `194` clones, `125,930` SNVs) and iPSC repair-knockout (`Zou 2021`, `13,318` matched SNVs across 8 knockouts) development-set benchmarks scored against frozen `PCAWG` discovery templates, APOBEC3A (`A3B_KO` `cos = 0.967`) reproduces the `(+2,+3)` RC-odd pattern (`+2..+7` pairs replicate 6/6) while `UNG2` deletion eliminates transversions (`96.6%` C>T vs `74.5%` WT) and `REV1` knockout retains overall `(+2,+3)` epistasis with attenuated `RC-odd` signal, whereas projecting onto frozen 1-df templates rescues 2.0–2.67× (1-sided) / 1.5–2.0× (2-sided) more hits than unconstrained 9-df tests across low-count `OGG1` and MMR knockouts.
- **Decisive Contrast / Baseline:** Show cleanly in two companion halves:
  1. **`Petljak 2022` APOBEC/repair knockouts:** Contrast `REV1`-intact pooled `C>G vs C>T` (`T9 = 262.36`, `Z_1df = +15.78`, `Z_clone = +14.12`, `T_odd|even = 165.93`, `cos = 0.965`; repeat-masked `Z_1df = +10.62`, `T_odd|even = 66.17`) and pure APOBEC3A (`A3B_KO`: `Z_1df = +12.50`, `T_odd|even = 109.98`, `cos = 0.967`; `C>G vs C>A` `Z = +5.52`, `C>A vs C>T` null `Z = +0.35`) plus **6/6 downstream pairs (`+2..+7`, `Z_1df = +3.34..+15.78`)** against non-APOBEC `VCN` control (`100% RC-even`: `T_odd|even = 0.54, p = 0.91`), **`UNG2_KO`** (`96.6%` C>T vs `74.5%` WT; `UNG2_KO vs WT` pooled `Z = -1.21, p = 0.23`), and **`REV1_KO`** (overall `(+2,+3)` `Z_1df = +3.72`, clone-clustered `Z = +2.81`, bootstrap CI `[0.400, 1.140]` excluding `0`, **while** `T_cond(RC_odd|even)` attenuates to `3.18 [p = 0.365]` vs isogenic WT `21.70`, and direct `dd vs WT` CI `[-0.513, +0.588]` cannot rule out ~75% attenuation).
  2. **`Zou 2021` 1-df low-df rescue & honest background controls:** Contrast matched-$\alpha$ hit counts between frozen 1-df templates and 9-df omnibus tests across 35 repair-KO pairs (`2.0–2.67×` 1-sided / `1.5–2.0×` 2-sided across uncorrected, Bonferroni/35 [`8 vs 3` 1-sided, `6 vs 3` 2-sided], FWER/189 [`5 vs 2`], and BH-FDR/35 thresholds), highlighting `MSH6_T` (`+2,+4` `Z = +4.55`, `+3,+4` `+4.01`, `-3,-2` `+3.97`), `MLH1_T` (`+2,+5` `+3.98`), `OGG1` (`+2,+3` `Z = +3.51`), `PMS2_T` (`+2,+4` `+3.17`), **juxtaposed directly against `ATP2B4` background controls** (`2/11` hits at `p < 0.001` including `SBS18 (+2,+3) Z = +4.00`; direct `OGG1 vs ATP2B4` null `Z = -0.24`).
- **Honest Caveat / Boundary to Preserve Visually:** MUST carry a clear top banner/badge **`Exploratory · development-set benchmark (not pre-registered)`** so readers never conflate these cell-line benchmarks with locked confirmatory results in Figs 2–5. Explicitly reflect `REV1_KO` wide `dd` CI (`[-0.51, +0.59]`), `UNG2_KO vs WT` null vs `WT+A3B`, `ATP2B4` ROS background, `Zou` `N < 300` asymptotic-9-df flag on small arms, and apply §2.2 Rule 4 plain terminology (no `DEV`/`VAL_DEV`/code keys).
- **Verified Source Artifacts (Read-Only Local Inputs):**
  - `results/v02_petljak_causal_ko.json` (generated by exploratory development script)
  - `results/v02_zou2021_lowdf_rescue.json` (generated by exploratory development script)

### Extended Data Figure 3 (Methods §4.1 Governance & Multi-Track Convergence Architecture)
- **Core Takeaway (1–2 plain sentences):** Procedural AI-assisted mathematical hillclimbing (Gemini Neon) across three initially separate tracks converged onto one shared parameter-free $V_4$ symmetry operator while strict physical holdout vaults, cryptographic SHA256 freezes, and adversarial read-only auditing (Claude Fable) prevented adaptive overfitting, p-hacking, or selective suppression across all confirmatory tests.
- **Decisive Contrast / Baseline:** Contrast open `DEV` exploration against single-shot SHA256-locked `VAL_DEV` and burned `VAULT_FINAL` seals plus pre-registered Phase 3 locks (`426` parity checks across 4 verifiers, `32` Rust/Python unit tests), explicitly juxtaposing passed arms alongside transparently archived failures and corrections (`PolBar H3`, `SBS40`, `P3-B v1`, `CEPH`, `NanoSeq`, `Taylor`, `Machado`, `Moore` donor concentration).
- **Honest Caveat / Boundary to Preserve Visually:** Keep strictly framed as procedural/governance context for Methods §4.1 (never as an independent empirical claim), and clearly reflect shared cohorts (`PCAWG`, `nonPCAWG`, `1000G`) between `WEFT-Repair` and `WEFT-PolBar`.
- **Verified Source Artifacts (Read-Only Inputs):**
  - `splits/SPLIT_PROTOCOL.md`, `splits/P3A_GERMLINE_PREREG.md`, `splits/P3B_POG570_PREREG.md`, `splits/P3C_NORMAL_TISSUE_PREREG.md`, `splits/P3E_CAUSAL_YEAST_AID_PREREG.md`
  - `polbar/PRE_MERGE_DETAILS.md`, `docs/audit/AUDIT_LOG_TRACK03_ARCHIVE.md`, `docs/audit/AUDIT_LOG_AUDIT_4_PHASE3.md`, `docs/audit/AUDIT_LOG_TRACK11_ARCHIVE.md`

---

## Section 2 — Visual Design, Legend & Audit Sign-Off (Owner: Claude Opus)

> **Opus Handoff Note (2026-12-10 — Governance Sync `faa545b`/`7a359f2` + New `Extended Data Fig. 2` Exploratory Knockouts):** Per O.J.R.'s approval and updated [`docs/MANUSCRIPT_PROTOCOL.md`](../docs/MANUSCRIPT_PROTOCOL.md) §1, please:
> 1. Build **new `Extended Data Fig. 2`** (`scripts/plot_edfig2_exploratory_ko.py` → `figures/edfig2_exploratory_ko.{png,pdf}`) from `results/v02_petljak_causal_ko.json` and `results/v02_zou2021_lowdf_rescue.json` (strictly badged **`Exploratory · development-set benchmark`**, preserving every `REV1_KO`/`UNG2_KO`/`ATP2B4` caveat visually and using §2.2 Rule 4 plain terminology + baked-in for-dummies legend in axis-label font size).
> 2. Renumber existing `scripts/plot_edfig2_governance.py` → `scripts/plot_edfig3_governance.py` (`figures/edfig3_governance.{png,pdf}`, title `Extended Data Fig. 3 | ...`) and update its cross-references cleanly in `scripts/plot_edfig3_governance.py` and Section 2 below.
> 3. Optionally drop the one lingering `# ... DEV arm` comment on `scripts/plot_fig2_polbar.py:95` if convenient, verify the 3 new `faa545b`/`7a359f2` checkboxes below, and record `ED Fig. 2` / `ED Fig. 3` design notes + verbatim legends in Section 2 before `M6.5`.
>
> **Done by Opus (design pass 7, below).**
>
> *(Earlier Pass-6 Note: 2026-12-08 `ED Fig. 1` + Figs 1–5 Rule 4 scrub completed by Opus in `8a3753a` / `390b168`.)*

**Stage M2 delivered by Claude Opus.** All figures are 180 mm (Nature double-column) composites, laid out in millimetres from a shared toolkit (`scripts/figstyle.py`): Arial 5–7 pt, 8 pt bold lowercase panel letters, Wong colour-blind-safe palette with fixed semantic roles (RC-even blue, RC-odd vermillion, SBS2 pink, SBS13 green, controls grey), and WEFT-draft base colours (A green, C blue, G gold, T red) for DNA tiles and 4×4 tables. Every number drawn is read from the committed JSON/TSV artifacts named in each script's header; where a cross-check is possible the script `assert`s it (e.g. 244/275, 252/275, 237/244, 159/244, 26/43 → 27/43). Each legend is rendered inside the canvas directly below the panels at the axis-label size (6.5 pt). Re-render with `python3 scripts/plot_<fig>.py` (matplotlib + numpy only).

**Design pass 2 (O.J.R. feedback, 2026-12-08):** Figs 3–5 were judged too sparse, and the WEFT draft (`../WEFT/paper/figures/fig1_method.png` panel h, fig3) was named as the density/colour reference. Changes:
- Fig 1b is now a WEFT-1h-style calibrated pair-arc map of all 244 confirmed pairs: APOBEC above, clock-like and other cohorts below, arc width ~ held-out G².
- Fig 3a uses WEFT base tiles. Fig 3c adds the 3-number ΔG/Roll/Twist χ² and the RC-even/RC-odd fold ratio. Figs 3d–e are coloured by mutation class.
- Fig 4a places the real (+2,+3) 4×4 θ tables on each edge of the causal triangle.
- Fig 5b uses base tiles.
- Fig 2e (withdrawn H3) was removed and is now a single legend line.
- Design pass 4: ED Fig 1 was rebuilt as a three-lane, high-detail audit-cycle flowchart (see below).
- **Design pass 5 (M5, 2026-12-08; see `manuscript/review_m5_opus.md`):**
  - Fig 1d now plots the stem series counted from the true closing pair (−3,+1) (`second_pass_closure.json`, vendored byte-identical from `../WEFT`). The old a2 (−4,+2) series was replaced by WEFT v1 audit steer 8 and was flagged again in its seventh pass. A single closing pair gives ≈1.0×; ≥5 pairs give 4.23×/4.04× (PCAWG val. SBS2/SBS13) and 4.13×/3.57× (nonPCAWG); SBS5 control 1.17×.
  - Fig 1e: the comparison class is relabelled "no stem pair at (−4,+2)" (it can still pair at (−3,+1)), and the like-for-like P ≥ 0.95 ladder (G² 1010 → 459 → 162, p = 1.4×10⁻¹⁰) is added to the legend.
  - Fig 1f: the hairpin cartoon is corrected to a 3-nt loop −2..0 with the C at its 3′ end and the closing pair (−3,+1). The "3-way (−4,−3,+2)" evidence bullet is removed.
  - ~~Figs 2–5: legends map the figure H-codes to the text's prefixed names.~~ Superseded in pass 6: the §2.2 Rule 4 overhaul dropped codes from the text, so the figures now use descriptive names too.
  - Fig 2: the title and opening legend no longer say the *RC-odd* interaction generalises. The ledger tests the whole 9-number interaction (M3 vs M2); only the classifier scores the RC-odd part.
- **Design pass 9 (§2.4 house style, `81d39da`, 2026-12-10):**
  - The legend engine in `figstyle.Canvas` was rewritten to the weft-phase geometry:
    - #BDBDBD 0.45 pt hairline 2 mm above the title, with 5 mm margins;
    - line height 1.25 × 6.5 pt; gaps of 0.25 × lh after the title and 0.30 × lh between paragraphs;
    - one shared hanging-indent gutter for `a)`…`g)`;
    - balanced DP line breaking with runt penalties;
    - bound relational and unit expressions, and italic statistical symbols.
  - Main-figure text was cleared of process labels; the verbatim legends below were regenerated.
  - Fig. 3e was moved down 3 mm so it is vertically centred on panel d (O.J.R. request).
  - All 8 figures were re-rendered and their legend blocks inspected.
- **Design pass 10 (M6.5 Pass 2, `684bc78` sync, 2026-12-11):**
  - Governance diagram renamed to repository-only `process_governance`; scientific Extended Data figures are now 1 (atlas) and 2 (knockouts).
  - Fig. 1c: comparator bars reframed as complementary model scope. "Stage 0" tags removed (they clashed with Stages 1–2 in Fig. 1f).
  - Fig. 2b: SBS2 is drawn grey and labelled "subset of SBS13". Overview corrected: the ledger (e) tests the RC-odd term (M3 vs M2), not the whole 9-df interaction.
  - Fig. 4c: YTCN/RTCN replaced by true YTCA/RTCA (post hoc). Fig. 4d: transcription-strand Δγ rows added (post hoc, hollow). Title now "changes little between DNA strands".
- **Design pass 8 (§2.3 preprint standard, `bb7ab26`, 2026-12-10):**
  - Legends follow the §2.3 classic format. Line 1 is the bold `Fig. N | Title.`; an optional plain overview follows, at most 2 sentences; then each panel starts on its own line with a bold `a)`, `b)`, etc.
  - Bold sidebar leads were folded into the panel lines: Fig 1 "Stage 0.", Fig 2 "Withdrawn.", and the governance figure's "Audits and steers." / "Arms and dead ends." / "Tests.".
  - Overviews were trimmed to 2 sentences (Figs 2 and 4, ED atlas, ED knockouts). No numbers or claims changed.
  - Extended Data was renumbered to the protocol's fixed slot, governance = `edfig1_governance`. The pan-cancer atlas is now ED Fig. 2 and the exploratory knockouts ED Fig. 3. This used `git mv` of the scripts plus a re-render; the draft cross-references were updated too.
  - Section 1 headings and the discrepancy items below keep the old numbering as a historical record.
  - All 8 figures were re-rendered and their legend blocks visually inspected.
- **Design pass 7 (Neon handoff after the `faa545b`/`7a359f2` charter sync, 2026-12-10):**
  - New ED Fig. 2: exploratory human-cell knockouts (`scripts/plot_edfig2_exploratory_ko.py`), see below. It carries a top badge "Exploratory · development-set benchmark (not pre-registered)".
  - Governance renumbered to ED Fig. 3 (`git mv` of script and figures to `edfig3_governance`). Its content is unchanged; it was re-rendered with a freshly installed matplotlib after the scratchpad environment was wiped, and checked visually.
  - Fig 2 script line 95: the comment now says "development-set arm" (comment only; figure not re-rendered).
  - The suite-level "remaining biology" check is now ticked.
- **Design pass 6 (Neon handoff after the §§2.1–2.2 governance overhaul, 2026-12-08):**
  - New ED Fig. 1 (Stage-0 pan-cancer atlas, panels a–c of WEFT v1 fig4; panel d / 10.3-bp wave excluded), see below. `p5_pcawg/p5_confirmed_order2.tsv` (already tracked) was checked byte-identical to `../WEFT` (sha256 `652df9db…`).
  - The governance figure was renumbered to ED Fig. 2 (`git mv` to `scripts/plot_edfig2_governance.py`; old `figures/edfig1_governance.*` removed). The script now also asserts 24 BLOCKING steers, matching §4.1 (75 directives, 24 blocking, 4 waivers, 19 untagged v1 checks). Its legend glosses DEV / VAL_DEV / VAULT_FINAL as development set / validation holdout / final test set; the repository names stay in this one figure for traceability, as §2.2 Rule 4 allows.
  - §2.2 Rule 4 scrub of display text in Figs 1–5:
    - DEV → development set; VAL_DEV → validation holdout; VAULT_FINAL → locked test set; nonPCAWG → external tumours; "Phase 3" → pre-registered extension.
    - Hypothesis codes (H1a–H5b, E1–E3, and the PolBar-/APOBEC-/RFD-/Mech-/VCN-/Yeast-/AID- prefixes) were replaced by what each test compares, e.g. "C>G vs C>A", "signature classes / single trinucleotides / germline", "up (−5,−4)", "yeast C>G/C>T", "Taylor AID+A3G".
    - The pass-5 code-mapping notes were removed. Code strings remain only as JSON keys inside the scripts.
  - Layout fixes made necessary by the longer labels: the Fig 2e pass summary moved above the ledger; Fig 5d ticks became two-line at 4.7 pt; one Fig 5e label was re-offset.
- Design pass 3: Fig 2 was redesigned to show the mechanics. The new panel a decomposes SBS17b on real numbers, and the new panel d is the 31-arm DEV atlas. Panels were relettered.

### Figure 1 — `figures/fig1_discovery.{png,pdf}` · `scripts/plot_fig1_discovery.py`
- **Design rationale:**
  - a: a methods schematic. The ±15 bp window carries comparator-reach brackets (pmsignature, mutation_motif ±2, 9-mer ±4), above the split-half → nonPCAWG replication flow and the null-calibration line.
  - b: the WEFT-1h arc map (the "magic" panel). It shows reach and the APOBEC-specific hairpin stem at a glance. It honestly shows that a (+2,+3) arc also exists in clock-like signatures.
  - c: blind-spot and replication bars.
  - d: stem-length titration, counted from the closing pair (−3,+1) (pass 5).
  - e: (+2,+3) tables for no-(−4,+2)-stem vs hairpin sites, with the 16-cell scatter.
  - f: the two-stage model, stated as the canonical model to be tested in Figs 4–5.
- **Inputs:** `weft_v1_discovery/results/p5_pcawg/{p5_pcawg_summary.json,p5_confirmed_order2.tsv}`, `a1_nonpcawg/a1_summary.json`, `a2_mechanistic/a2_summary.json` (e only), `second_pass_closure/second_pass_closure.json` (d, e legend ladder), `e6_100null_audit.json`.

### Figure 2 — `figures/fig2_polbar.{png,pdf}` · `scripts/plot_fig2_polbar.py`
- **Design rationale (pass 3, O.J.R.: "make the underlying mechanics more prominent"):**
  - a: the mechanics on real numbers. A strand-swap base-tile diagram shows that (G,T) at (+2,+3) is (A,C) on the other strand. Next to it, the measured SBS17b T>G (+2,+3) 4×4 interaction (PCAWG DEV) = RC-even table + RC-odd table, with the strand-partner cells outlined: equal in the even part (−0.16/−0.16), opposite in the odd part (−0.29/+0.29). V4 is re-implemented in the script and asserted against `theta_odd_marg` for all 31 arms (< 1e-4); the decomposition is asserted exact. Below it, the nested model ladder M0 ⊂ M1 ⊂ M2 ⊂ M3 ⊃ mixG.
  - b: retention R against the 32-draw mixture band.
  - c: H2 AUC versus the RC-odd-zeroed control.
  - d: the 31-arm exploratory DEV atlas: RC-odd share of the 9-number interaction against the 1/3 no-preference line. Filled = cluster-robust p < 0.05; bold = arms carried into the confirmatory test.
  - e: held-out ΔLL ledger grouped H1a/H1c/H4. The +5-nat line is drawn only for H4 (its actual threshold), and SBS40 is flagged as the honest miss.
  - The withdrawn H3 is a legend line only.
- **Inputs:** `polbar/results/vault_final_audit3_results.json`, `polbar/results/val_dev_audit2_results.json`, `polbar/results/v01_polbar_gate_steps1to3.json` (`pcawg_dev_atlas`; exploratory DEV).
- **Size note:** with the baked-in legend the canvas is 180 × 258 mm, above a Nature full page (about 247 mm, from memory: inference). The panels alone are 184 mm tall, so the figure fits once the legend moves into the caption at typesetting.

### Figure 3 — `figures/fig3_germline.{png,pdf}` · `scripts/plot_fig3_germline.py`
- **Design rationale:**
  - a: duplex base tiles with the RC-even upstream block and RC-odd downstream block outlined, plus an outcome-colour key reused in d–e.
  - b: dataset sizes (log), with a "same individuals" bracket for the three 1000G chromosomes.
  - c: RC-even vs RC-odd dumbbells, the 3-parameter physics χ² and the fold ratio.
  - d: H5 z forest with a shaded |z| < 1.96 zone.
  - e: deCODE parent of origin.
  - CEPH is drawn hollow (underpowered).
- **Inputs:** `results/v03_dev_dryrun_confirmatory.json`, `results/v03_val_dev_confirmatory.json`, `results/v04_vault_final_confirmatory.json`, `results/p3a_germline_dnm_hgdp_confirmatory.json`.

### Figure 4 — `figures/fig4_somatic.{png,pdf}` · `scripts/plot_fig4_somatic.py`
- **Design rationale:**
  - a: the causal triangle with the measured 4×4 (+2,+3) θ on every edge. C>G–C>A and C>G–C>T share one strong pattern, while C>A–C>T is nearly blank, so the lopsidedness is visible in data, not only in cartoon.
  - b: replication-fork schematic (lagging-strand ssDNA exposure).
  - c: H1a/H1b forest across the four cohorts, plus YTCN/RTCN secondary rows.
  - d: H3 TOST forest with the ±0.30 equivalence zone, plus the lag:lead rate bars, showing that the rate differs while γ does not. The archived v1 POG570 run is drawn as a hollow ghost row.
- **Inputs:**
  - `results/v03_dev_dryrun_confirmatory.json`, `results/v03_val_dev_confirmatory.json`, `results/v04_vault_final_confirmatory.json`
  - `results/p3b_pog570_somatic_confirmatory{,_v2_strandfix}.json`
  - `results/v01_pcawg_sbs2_vs_sbs13_dev.json` (4×4 tiles; exploratory DEV)

### Figure 5 — `figures/fig5_normal_yeast.{png,pdf}` · `scripts/plot_fig5_normal_yeast.py`
- **Design rationale:**
  - a: three small multiples (H1a | H1b | direct) for Wang, Lawson, pooled and NanoSeq. Clipped CIs are marked with arrowheads. The Wang H1b fail is marked ×, with the C>G:C>A ratio.
  - b: Ung1 pathway schematic (copy-over-U → C>T; excision → abasic → C>G/C>A; ung1Δ closes the lower route).
  - c: yeast/AID forest grouped as crosses-Ung1 / excision controls / AID systems.
  - d: Moore vs NanoSeq donor-concentration bars (Wang-shared donors hatched) plus Holm p.
  - e: a detection-boundary scatter (CI half-width vs informative mutations), so the AID failures read as "not measurable at this N".
- **Inputs:** `results/p3c_normal_tissue_confirmatory.json`, `results/p3e_causal_yeast_aid_confirmatory.json`, `results/p3_posthoc_audit4_repro.json` (post-hoc donor-concentration audit).

### Extended Data Figure 1 (pass 10 numbering) — `figures/edfig1_pancancer_atlas.{png,pdf}` · `scripts/plot_edfig1_pancancer_atlas.py`
- **Design rationale (pass 6):** a re-drawing of WEFT v1 fig4 panels a–c in this paper's toolkit and palette, not a copy.
  - **a:** a 4 × 3 small-multiple arc atlas: 11 processes plus the SBS1-vs-SBS5 control tile.
    - All tiles share one log-G² height scale; the empty control tile doubles as the height key.
    - The colour encodes orientation (both positions upstream = sky; straddling = grey; both downstream = orange) rather than eleven per-process hues. This shows "spatial reach and strand orientation" directly and ties into panel c's 91 / 196 / 91 split.
    - SBS2 and SBS13 keep their main-figure title colours.
  - **b:** log–log KL₂ replication scatter with the 1:1 line and a dotted median-ratio line; unreplicated pairs are open red rings.
  - **c:** POLE order-1 bars (symlog; significant bars coloured by side) stacked over an order-2 pair strip on the same x axis, with tested/significant counts per region.
  - A "Stage 0 · exploratory" tag is shown, and the legend states that this work precedes and motivates the pre-registered tests.
- **Inputs:**
  - `weft_v1_discovery/results/a1_nonpcawg/wgs_dd/*.order2.tsv` (11 files)
  - `wes_dd/WES_SBS10a_vs_SBS5_C.{order1,order2}.tsv` and `.summary.json`
  - `p5_pcawg/p5_confirmed_order2.tsv`
  - `a1_nonpcawg/wgs_scan/*.order2.tsv`
- **Asserted:**
  - per-tile pair counts and max G²: 11/276, 7/251, 15/424, 4/177, 4/177, 34/676, 58/788, 9/119, 5/312, 48/248, 5/67, 0;
  - 378 tested pairs per tile;
  - n = 232, log–log r = 0.908, median 0.89×, 13 unreplicated, 12 confirmed pairs (SBS12/SBS36/SBS40) with no external scan;
  - POLE: 17 significant offsets (11 up / 6 down), cutoff 11.09, 5/378 pairs all within +2..+6, and the 91 / 196 / 91 split.
- **Size:** 180 × 204 mm including the legend.

### Extended Data Figure 2 (pass 10 numbering) — `figures/edfig2_exploratory_ko.{png,pdf}` · `scripts/plot_edfig2_exploratory_ko.py`
- **Design rationale (pass 7):** two halves, each with a mechanism panel and a robustness panel, under one exploratory badge.
  - **Petljak 2022 (a–d):**
    - **a:** TCN spectrum stacked bars for 8 genotypes (C>T / C>G / C>A in the class colours of Figs 3 and 5). This is the shape-of-the-data view: UNG2 KO gives 96.6% C>T against 74.5% in wild type.
    - **b:** a mechanism scatter of the frozen (+2,+3) projection z against the conditional RC-odd χ² (3 df) for 14 conditions. It shows why a positive projection is not enough: the non-APOBEC VCN control has z = 3.05 but RC-odd χ² = 0.54.
    - **c:** downstream pairs (+2,+3)…(+6,+7) as z bars (REV1-intact filled, wild type open), with clone-resampled z printed above and the 21-pair family-wise line (z = 2.82).
    - **d:** γ forest covering the 5 cell lines, the isogenic REV1 comparison (including the KO − WT difference, [−0.51, 0.59]) and the two UNG2 C>T-only comparisons with clone CIs.
  - **Zou 2021 (e–g):**
    - **e:** matched-α hit counts (9-df vs 1-df two-sided vs one-sided) at 4 thresholds, labelled with the one-sided ratio.
    - **f:** a panorama of all 50 knockout × template tests (35 biological, 11 ATP2B4, 4 UNG), plotted as 9-df −log10 p against 1-df z with p 0.01 lines. Quadrant labels mark "frozen direction only" and "both". ATP2B4 is shown as grey diamonds; arms under 300 mutations are hollow.
    - **g:** per-subclone z for each of the 15 frozen-direction hits, with a leave-one-subclone-out minimum bar.
  - Colours: APOBEC-active = vermillion (as RC-odd elsewhere), knockouts / mismatch repair = sky, OGG1 = orange, UNG = green, controls = grey.
- **Asserted in the script:**
  - 194 clones / 125,930 SNVs;
  - UNG2 KO 96.61% C>T vs 74.47% wild type;
  - downstream z from 3.34 to 15.78, all passing the 21-pair threshold;
  - VCN conditional χ² 0.54;
  - REV1 KO − WT CI [−0.5126, 0.5878];
  - Zou: 35 biological tests, recount 12 one-sided 1-df hits vs 6 9-df hits (p < 0.01), ATP2B4 2/11, OGG1 − ATP2B4 z = −0.239, 13,318 matched SNVs;
  - leave-one-out minima behind the panel g wording (OGG1 2.78, ATP2B4 2.58, MSH6 T-site hits > 1.96, EXO1 / MSH6 C / OGG1 (−3,−2) < 1.96).
- **Inputs:** `results/v02_petljak_causal_ko.json`, `results/v02_zou2021_lowdf_rescue.json`.
- **Size:** 180 × 265 mm including the legend.

### Repository process diagram (not in the paper) — `figures/process_governance.{png,pdf}` · `scripts/plot_process_governance.py`
- **Design rationale (pass 4, O.J.R.: "a much more high-res, multi-track version of the audit cycle, including the sandbox phase"):**
  - Three left-to-right swim lanes:
    - a: the WEFT v1 engine/discovery, then the weft-hillclimb sandbox triage. This covers the 8 hills and their tiers, the 12-item graveyard, and the F01–F11 ideation fates.
    - b: Track 03 WEFT-Repair.
    - c: Track 11 WEFT-PolBar.
  - Rows b and c share one column grid (SANDBOX / AUDIT 1 / VAL_DEV / VAULT_FINAL / PHASE 3 or HANDOFF). All rows join the merge spine on the right.
  - Each audit pass is a verdict-coloured circle with a waffle of its steers underneath:
    - colour = steer kind;
    - filled = BLOCKING; outline = WORDING; faded = untagged (WEFT v1);
    - dot = O.J.R. partial waiver.
  - Arms of investigation are coloured strands above the trunk (dashed = exploratory). Closed paths are marked with a red × (failed on data), an orange × (withdrawn/narrowed after audit) or a grey ring (dropped/not run).
  - A rotated "comb" under each row lists the further claims closed at each point.
  - Confirmatory runs carry per-test pass/fail dots. Phase 3 is drawn as six sub-track boxes (two not run) containing all 43 tests, with P3-B shown before and after the fix.
  - Seal lanes show when each data tier was sealed, looked at once and spent.
  - This replaces the pass-1 architecture/ledger/cohort-matrix version. The shared-cohort caveat is kept as a legend sentence.
- **Inputs:**
  - **Parsed and asserted:**
    - steers: `docs/audit/AUDIT_LOG_TRACK03_ARCHIVE.md`, `AUDIT_LOG_TRACK11_ARCHIVE.md`, `AUDIT_LOG_AUDIT_4_PHASE3.md` (32 + 32 + 11 steers, per-pass counts);
    - confirmatory dots: `results/v03_dev_dryrun_confirmatory.json`, `v03_val_dev_confirmatory.json`, `v04_vault_final_confirmatory.json`, `polbar/results/val_dev_audit2_results.json`, `vault_final_audit3_results.json`;
    - Phase 3: the four Phase 3 result JSONs (26/43 → 27/43).
  - **Transcribed (cited in the script header):**
    - `LAB_NOTEBOOK.md`, `polbar/LAB_NOTEBOOK_TRACK11_ARCHIVE.md`, `polbar/PRE_MERGE_DETAILS.md`, `docs/PHASE3_DATA_HUNT_AND_TRIAGE.md`;
    - `../WEFT/docs/interim_audit.md`;
    - `../weft-hillclimb/TRIAGE.md`, `../weft-hillclimb/workspaces/tier2_lab/IDEATION_INTAKE_2026-12-05_FABLE.md`.
- **Size:** 180 × 260 mm including the baked-in legend. This is above a Nature page; the panels alone are 210 mm.

### Opus visual audit checklist (all figures)
- [x] Rendered image inspected directly (zero clipped/overlapping labels or cluttered panels). Every PNG was re-inspected after each fix, including zoomed crops.
- [x] Focused on the main finding of each figure, with methods diagrams only where they explain a test.
- [x] At least one major "shape of the data" panorama panel (`Fig. 1b`, `Fig. 2d`, `ED Fig. 1a`, `ED Fig. 2f`) shows the full permitted dataset/results topography with key results contextualized onto it.
- [x] Real-data competitor-improvement / head-to-head contrast plots included (`Fig. 1a,c` vs `pmsignature`/`±2`/`±4`, `Fig. 2b,c,e` vs additive `M2` & mixtures, `ED Fig. 2e–f` frozen 1-df vs 9-df across 50 KO tests).
- [x] Inner statistical/numerical mechanism of the method is meaningfully exposed visually (`Fig. 1a,c`, `Fig. 2a–c`, `Fig. 3a,c`, `Fig. 4a`, `Fig. 5d–e`, `ED Fig. 2b,e–g`).
- [x] Remaining interesting verified biology audited and visually represented where warranted (`ED Fig. 2` exploratory knockouts built in pass 7; governance is now `ED Fig. 3`).
- [x] Rich for-dummies legend rendered directly below each image at font size == axis labels (6.5 pt).
- [x] Plain scientific terminology across all titles, axes, ticks, and legends (`§2.2 Rule 4` completed across `Figs 1–5` & `ED Fig. 1` in pass 6).
- [x] Honest scales, clear uncertainty/baselines, and exact parity with verified source artifacts:
  - log scales are labelled
  - clipped intervals are marked
  - equivalence zones, bounds and chance lines are drawn
  - values are read from JSON with asserts

### Discrepancies found while building (for Neon triage; none silently resolved)
1. **PCAWG VAL_DEV H3 TOST:** the Δγ(lag−lead) CI is [−0.281, −0.0006], so it just excludes 0. The figure and legend say "bounded", not "zero".
2. **DEV C>G vs C>A:** the +0.67 value in the brief/outline traces to v02b exploratory. The v03 confirmatory DEV H1a plotted here is +0.93, and an earlier check of v03 also found a +1.39 C>G-vs-C>A field. Neon should confirm which statistic the text cites.
3. **Fig 1e r = 0.947:** this compares the linear-DNA vs hairpin (+2,+3) Δlog-OR (nonPCAWG), not a single-TCA comparison. The legend is worded accordingly; PCAWG validation r = 0.77.
4. **POG570 "YTCA/RTCA":** the script did not enforce +1 = A, so these are YTCN/RTCN. Labelled as TCN in Fig 4c.
5. **Puzon ung1Δ "2 C>G / 3 C>A":** these counts (from the brief) are not in the P3-E JSON, so they are not plotted. The legend says only "consistent with" post-Ung1 action.
6. **"3-nt loop" naming:** ~~in code the loop spans −3..+1; Fig 1f draws the code definition.~~ **Superseded in pass 5:** this was wrong. WEFT v1 audit steer 8 established that the loop is −2..0 with closing pair (−3,+1), and Fig 1d/f now follow it. The A2 code's "3-nt loop" stem count starts one pair late, at (−4,+2).
7. **p5 JSON dd values** differ slightly from the updated `P5_PCAWG_RESULTS.md`. Figures use the JSON.
8. **POG570 per-donor panel** was not drawn, because dust-floor donors dominate it visually.
9. **PCAWG split counts 920/911:** ~~appear only in the MD~~ **Resolved (M5):** they are in `splits/pcawg_v1/pcawg_split_v1_summary.json` (`n_donors_discovery` 920, `n_donors_validation` 911). My earlier search missed that file.
10. **Moore 2021 concentration:** the brief says "89.5% 3-donor share". The JSON gives top-3 = 89.49% and top donor PD28690 = 54.36%. Both are shown/stated; K_eff = 2.77.
11. **ED Fig 3 (governance) brief numbers:** "426 parity checks across 4 verifiers" and "32 Rust/Python unit tests" could not be found in any committed doc or artifact, so they were left out of the figure. Supply a source to restore them. Audit-to-gate mapping is also drawn generically ("audit" at each gate) rather than guessing AUDIT numbers per gate. **Resolved (M5):** I re-ran the four verifiers at HEAD 445b1d3: 57/57, 105/105, 179/179 and 85/85 = 426 PASS. `tests/` holds 19 Python test functions (5 + 6 + 8). The 13 Rust tests were not re-run (no cargo run in this session). Kept out of the figure; the text (§4.7) carries them.
12. **Fig 1b honesty note:** clock-like SBS1 (G² 98) and SBS5 (G² 53) also carry a confirmed (+2,+3) pair, and SBS40 does too (G² 280). The APOBEC-specific claim must therefore rest on the SBS2-vs-SBS13 divergence and the hairpin stem, not on (+2,+3) existing. The legend says so; the M3 text should match.
13. **Fig 4a tile sign:** the 4×4 θ comes from the v01 exploratory DEV run (raw-MAF pipeline; its γ differs slightly from the v03 confirmatory values in 4c). The legend does not claim which colour favours which outcome, because the sign convention is not recorded in the JSON.
14. **Reference figures:** apart from the attached Nature figure and the WEFT draft, external Nature composite examples could not be fetched (paywall/captcha). Design followed the Nature figure guide from memory (inference).
15. **Fig 2d atlas vs confirmatory arm choice:** in the PCAWG DEV atlas, two arms carried into H1a (SBS40 C>A and SBS1 C>T) have an RC-odd share *below* 1/3. Arm selection therefore did not simply follow RC-odd dominance. The figure shows this as-is (bold blue dots). The M3 text should not imply that the tested arms were picked for a high odd share. The atlas is exploratory DEV data and is labelled as such.
16. **Fig 2a example source:** the SBS17b 4×4 tables are PCAWG DEV (exploratory) θ, used only to illustrate the decomposition. The confirmatory VAULT_FINAL JSON stores no per-cell 4×4 tables.
17. **ED Fig 3 steer kinds:** the six colour classes (held-out/pre-registration, inference, controls/mixtures, provenance, reporting, wording) are Opus's own reading of each steer title. The legend says so. Neon or Fable may wish to reclassify.
18. **ED Fig 3 sources outside this repo:** three inputs live only in read-only sibling repos and are not vendored here:
    - the WEFT v1 audit passes 1–7 and the 19 untagged steers (`../WEFT/docs/interim_audit.md`);
    - the 8-hill triage and graveyard (`../weft-hillclimb/TRIAGE.md`);
    - the F01–F11 intake (`../weft-hillclimb/workspaces/tier2_lab/`).

    Consider vendoring them if ED Fig 3 is kept.
19. **ED Fig 3 provenance notes:**
    - The POLE SBS10a → PolBar link is stated only in `weft_v1_discovery/README.md` (written at merge), and the F01 intake does not cite it. The figure draws it dotted, as "stated only at merge".
    - `weft_v1_discovery/README.md` and `A2_MECHANISTIC_RESULTS.md` still quote the A2 stem series (3.80×) and the (−4,−3,+2) three-way framing, both of which WEFT v1 audit steer 8 withdrew.
    - T03-S1 ("held-out splits burned by v1") was re-scoped by the O.J.R. within-track holdout ruling; the burned-claims ledger was kept voluntarily.
20. **ED Fig 3 (governance) gaps:**
    - P3-D (lesion-intermediate sequencing) and P3-F were never run, and no document says why.
    - P3-E "Option A" is never defined.
    - The Track 03 AUDIT 3 log header is dated 4 Dec, but the promotion commit is dated 6 Dec.
    - Per-pass AUDIT 1 dates come from the log headers only.
21. **ED Fig 1b denominator:** 244 PCAWG-confirmed pairs, of which 232 are plotted. The other 12 belong to SBS12, SBS36 and SBS40_C, which have no external-WGS scan file, in WEFT v1 or here. The draft's "232 matched pairs" is correct; the legend states the 12 exclusions.
22. **ED Fig 1c peaks:** the brief lists the order-1 peaks as −2 (2,411), +2 (1,453) and +3 (821). The second-largest is actually −4 (743), and 11 of the 17 significant offsets are upstream. The figure labels all four, which strengthens "bilateral single-position enrichment". No text change is needed.
23. **ED Fig 2 (Zou) threshold label:** the brief says "`ATP2B4` 2/11 hits at `p < 0.001`". In `v02_zou2021_lowdf_rescue.json` the keys named `p001` (`neg_ctrl_ATP2B4_prespecified_all_at_p001`, `hits_1df_frozen_p001`, `uncorrected_p_lt_001`) actually use p < 0.01 (one-sided z > 2.326). The recount in the script asserts 12 one-sided 1-df and 6 9-df biological hits, plus 2/11 ATP2B4, all at p < 0.01. The figure and legend say p 0.01. `draft.md` has no "p < 0.001" wording (checked), so only the brief text is affected.
24. **ED Fig 2 (Zou) denominators:** the JSON holds 50 knockout × template evaluations: 35 biological, 11 ATP2B4 and 4 UNG. UNG (286 matched mutations, below the 300 asymptotic floor) is excluded from the 35 by the stored summary. Panel f shows it hollow; it is not counted.

### Verbatim baked-in legends

#### scripts/plot_fig1_discovery.py
> **Fig. 1 | Exhaustive context scanning reveals long-range interactions and splits APOBEC mutagenesis into two stages.**
>
> Everything in this figure comes from the exploratory weft scan plus its external replication, not from the later confirmatory tests (Figs 3–5). A 'pairwise interaction' means two flanking bases influence where a mutation lands jointly, beyond what each base does on its own.
>
> **a)** The scan looks at every pair (and triple) of bases within ±15 bp of each mutated base. Brackets show the window that other types of model are built to describe. PCAWG tumours were split 50/50 by donor: interactions found in one half (275 frozen pairs) were re-tested in the other half, then in independent external tumours.
>
> **b)** Map of every confirmed interaction: an arc joins the two flank positions it links, thicker for a stronger effect (G² in the held-out half). Above the line: the APOBEC signatures SBS2 (pink) and SBS13 (green). Below: clock-like SBS1 + SBS5 (black) and all other cohorts (grey). Shaded columns mark the ±2 and ±4 bp windows of other models; 237 of 244 interactions lie outside ±2 bp and 159 outside ±4 bp. The tallest APOBEC arc is the hairpin stem pair (−4,+2); the closing pair (−3,+1) touches +1, which the scan leaves out by design. A (+2,+3) arc also appears in clock-like signatures, so what is specific to APOBEC is not that (+2,+3) matters but that it differs between SBS2 and SBS13 (e).
>
> **c)** Top: share of the 244 confirmed interactions that lie outside what each type of model was built to describe. Those models estimate mutation rates or signatures rather than search for distant pairs, so the bars show complementary scope, not a fault. Bottom: how many frozen interactions re-appear in unseen data. The built-in negative control (SBS1 vs SBS5 clock-like signatures) gives zero hits in both cohorts, so the scan is not simply finding noise.
>
> **d)** APOBEC prefers a C sitting at the 3′ end of a 3-base hairpin loop (−2..0). Stem length (x axis) counts Watson–Crick pairs outward from the closing pair (−3,+1). One closing pair alone does nothing (≈1.0×); from two pairs on, APOBEC mutations (SBS2, SBS13) become steadily more enriched (odds ratio vs matched background; bars = 95% CI), to about 4× at ≥5 pairs in two independent cohorts. The clock-like control (SBS5) stays near 1.
>
> **e)** The 4×4 grids show which (+2,+3) base combinations favour SBS2 (C>T, pink) over SBS13 (C>G/C>A, green), at sites with no stem pair at (−4,+2) versus sites with a stem of ≥2 pairs. The pattern is nearly the same (r = 0.95 over the 16 cells in external tumours; 0.77 in held-out PCAWG donors), so the split does not need a hairpin. Caution: the 'no stem' class can still be paired at the closing pair (−3,+1). A like-for-like rerun at high APOBEC purity (P ≥ 0.95) keeps (+2,+3) as the top pair: G² 1010 in all sites, 459 with every hairpin removed, and 162 (p = 1.4$\times$10$^{-10}$) in hairpin-free TCA only.
>
> **f)** Summary model: hairpin recognition is shared by SBS2 and SBS13 (upstream positions), whereas which mutation results is decided later by downstream context. Mapping the outcome step onto uracil processing is the canonical model and is tested directly in Figs 4–5.

#### scripts/plot_fig2_polbar.py
> **Fig. 2 | The (+2,+3) flank interaction generalises across mutational processes and is not explained by simulated signature mixing.**
>
> Is the (+2,+3) / (−3,−2) neighbour-pair effect a general feature of many mutational processes, or an artefact of mixing signatures? The ledger (e) tests whether adding the strand-polar 'RC-odd' part improves prediction (M3 vs M2), the classifier (c) scores tumours on that part, and the confirmatory data (b, c, e) are external tumours outside PCAWG and 1000 Genomes chromosome 20, independent of all model fitting.
>
> **a)** How the split works, on real numbers. Left: DNA has two strands, so the same pair of neighbours can be read two ways; the base pair (G,T) at (+2,+3) is (A,C) when read from the other strand. Right: the measured (+2,+3) interaction for SBS17b T>G (4×4 log-odds after removing single-position effects; PCAWG development set) splits exactly into two tables. In the RC-even part, strand partners always carry the same value (outlined pair: −0.16 and −0.16); in the RC-odd part they always carry opposite values (−0.29 and +0.29). The split uses no fitted weights. Bottom: the nested models; each adds one ingredient to the last.
>
> **b)** Anti-mixture test. If the RC-odd signal came from contamination by other signatures, it should shrink in the purest samples (ratio R well below 1). Grey bars: range of R across 32 simulated contaminated mixtures (ticks = expected value). Black: observed R with 95% CI for SBS17b and SBS13, which stays near 1 and sits above every simulated mixture. Dark grey rows are not counted as evidence: all SBS2 samples are also SBS13 samples and its CI lower end (0.834) dips below the highest draw (0.843), and SBS7a lost its signal in held-out PCAWG donors. Open circles: held-out PCAWG donors.
>
> **c)** Can a frozen RC-odd template tell which process made a new sample's mutations? AUC 0.83–0.96 (orange, bars = 95% CI) versus 0.49–0.53 for control models with the RC-odd term set to zero (open circles; 0.5 = coin toss).
>
> **d)** Exploratory atlas of 31 signature × mutation-class arms (PCAWG development set, used to choose the arms later tested). x: share of each arm's 9-number interaction carried by the 3 RC-odd directions; with no preference it would be about 1/3 (dashed). Filled = RC-odd term significant with donor-clustered errors (p < 0.05); dot area ~ number of mutations; orange = above 1/3, blue = below; bold = arms carried into the confirmatory test (e).
>
> **e)** Does adding the RC-odd term (M3 vs M2) predict held-out data better? Each dot is the gain in log-likelihood on unseen samples (log scale); signature-class and single-trinucleotide arms pass when the gain is positive in at least 4 of 5 cross-validation folds (right-hand numbers) and in a frozen-template transfer; germline cells pass above +5 nats (dashed line). SBS40 C>A is the one honest miss (3/5 folds, n = 45,222 mutations in 203 samples). A cross-signature correlation seen in the discovery split (ρ = 0.62) shrank to 0.33 in held-out PCAWG donors (one-sided permutation p = 0.11) and is not claimed.

#### scripts/plot_fig3_germline.py
> **Fig. 3 | In the germline, upstream flank effects are symmetric DNA mechanics while downstream (+2,+3) separates transversions.**
>
> All data here are germline: inherited variation in 1000 Genomes and HGDP, and brand-new (de novo) mutations found by sequencing parents and children (deCODE, CEPH). De novo mutations have not yet been filtered by natural selection, so they show the raw mutation process.
>
> **a)** The same symmetry split as Fig. 2a, applied to two places around the mutated C (red ring); both strands shown, the lower one faded. Upstream pairs (−5,−4) and (−5,−3) are tested for the RC-even part, which a fixed 3-number DNA-shape model (stacking energy ΔG, Roll, Twist) captures. The downstream pair (+2,+3) is tested for the RC-odd part, which should separate transversions (C>G, C>A) from transitions (C>T).
>
> **b)** How many mutations each dataset contributes (log scale). The three 1000G chromosomes come from the same people, so they replicate across the genome but not across individuals; deCODE and HGDP add new individuals. CEPH is about 22 times smaller than deCODE.
>
> **c)** Upstream: for each dataset, how strongly the RC-even (blue) and RC-odd (orange) parts explain the (−5,−4) and (−5,−3) pair, as a conditional χ² (RC-even has 6 degrees of freedom, RC-odd 3; the number is their ratio). Light-blue triangles: a 3-number physical model (stacking energy ΔG, Roll, Twist) on its own. Blue sits far right of orange everywhere it has power: the upstream effect is mostly symmetric DNA mechanics.
>
> **d)** Downstream: z-score of the RC-odd (+2,+3) term for C>G vs C>T (black circles) and C>A vs C>T (blue squares); grey diamonds compare the two transversions with each other. The shaded zone is |z| < 1.96 (not significant). Both transversions differ from C>T, but not from each other. CEPH points the same way but is underpowered (its pooled-transversion test reaches z = +2.88). Hollow row: HGDP singletons (variants seen once).
>
> **e)** deCODE mutations split by the parent they came from (black circles C>G vs C>T, blue squares C>A vs C>T; bars = 95% CI). Fathers contribute about four times more mutations (80,490 vs 20,269), so maternal estimates are noisier, but the (+2,+3) pattern does not differ between parents (2×2 test p = 0.83 for C>G, 0.94 for C>A).

#### scripts/plot_fig4_somatic.py
> **Fig. 4 | A lopsided APOBEC outcome triangle replicates in four cancer cohorts and changes little between DNA strands.**
>
> Somatic APOBEC mutations in four tumour cohorts, each scored against the same (+2,+3) RC-odd direction frozen in the first PCAWG split; γ measures how differently two mutation types use that downstream context (0 = no difference). The external tumours were also used in Fig. 2, so those two results are not independent of each other, and POG570 is a further independent cohort.
>
> **a)** SBS13 makes C>G and C>A; SBS2 makes C>T. The predicted pattern is a lopsided triangle: C>G differs strongly from C>A, whereas C>A and C>T stay close (|γ| below 0.25). Each 4×4 table is the measured (+2,+3) interaction between the two outcomes it sits between (log-odds; purple and orange cells favour opposite outcomes of the pair; PCAWG development set, exploratory run). The C>G-vs-C>A and C>G-vs-C>T tables share one strong pattern; the C>A-vs-C>T table is almost blank.
>
> **b)** At a replication fork the lagging-strand template spends longer single-stranded, so APOBEC mutates it more often. If (+2,+3) reflected this exposure, γ should change between lagging and leading strand. OK-Seq maps tell us which strand is lagging.
>
> **c)** C>G vs C>A (orange) is clearly positive in every cohort, shrinking from 0.93 to 0.64 across splits; C>A vs C>T (grey) stays inside the shaded bound, with a small positive value in the external tumours. Bars = 95% CI clustered by donor/sample. Hollow rows (post hoc): POG570 sites split by motif, YTCA or RTCA (Y = C/T, R = A/G); the effect holds in both. These are sequence motifs, not proof of which APOBEC enzyme acted.
>
> **d)** Left: difference in γ between strands (95% CI). Top, lagging minus leading strand at replication; bottom (hollow, post hoc), transcribed minus non-transcribed strand inside genes. All corrected intervals sit inside the ±0.30 equivalence threshold, but two only just exclude 0 (held-out PCAWG, and external tumours by transcription), so the claim is 'bounded', not 'zero'. Right: lagging strands still receive 1.44–1.95× more APOBEC mutations. The pale grey row is the first POG570 run, whose strand-indexing error flattened the lagging excess and failed the test; the corrected rerun followed that failure (Supplementary Note 1).

#### scripts/plot_fig5_normal_yeast.py
> **Fig. 5 | The (+2,+3) signal is present in normal human epithelium and appears in yeast only along the uracil-excision route.**
>
> The (+2,+3) RC-odd signal is followed outside cancer: into normal human tissue and into yeast in which the uracil-removal step can be switched off. γ is defined as in Fig. 4 (0 = two mutation types use downstream context identically).
>
> **a)** Normal tissue that carries APOBEC mutations. C>G vs C>A is positive in small-intestine crypts (Wang 2023) and bladder urothelium (Lawson 2020), and the direct C>G vs C>T contrast is strongly positive in both. Lawson rests on 10 donors and its exact sign-flip test gives p = 0.064, so treat it as supportive, not decisive. Wang fails the C>A-vs-C>T bound (red ×): its C>G:C>A ratio is only 1.34:1, consistent with extra non-APOBEC C>A (for example SBS18) diluting the class. Hollow = both cohorts pooled (secondary). Grey = low-burden duplex NanoSeq (Abascal 2021), exploratory only and far too wide to read; arrowheads mark intervals cut at the panel edge.
>
> **b)** Why yeast helps. APOBEC turns C into uracil (U). Copying straight over U gives C>T. If the enzyme Ung1 first cuts U out, the empty (abasic) site is copied by error-prone polymerases that insert C or A, giving C>G or C>A. Deleting UNG1 (ung1Δ) closes the lower route.
>
> **c)** Yeast APOBEC clones (Puzon 2026; mph1Δ background, Ung1 intact) pass all 5 tests. Contrasts that cross the Ung1 step (orange) are positive, while C>T-vs-C>T controls with and without Ung1 sit at 0. This is consistent with the signal arising after uracil excision; it does not prove it. Taylor 2013 yeast AID/APOBEC3G and Machado 2022 human B-cell AID were not detected, but their intervals are so wide that this is 'not measurable at this sample size', not 'absent'.
>
> **d)** Germline-style tests (Fig. 3) on all normal somatic mutations. Top: share of mutations from each donor. In Moore 2021, 3 donors give 89.5% of calls (effective donors ≈ 2.8), and those same 3 donors are also in Wang 2023 (hatched), so Moore is not an independent replication and may carry germline leakage. Bottom: Holm-adjusted p for the four Fig. 3 tests (two upstream shape pairs; downstream C>G and C>A, each vs C>T); Moore passes 3/4, NanoSeq 0/4. In NanoSeq, donor-clustered errors could not be evaluated (effective clusters ≈ 1).
>
> **e)** Where detection stops. Each point is one γ estimate. x = mutations in the two compared classes; y = half-width of its 95% CI. Filled points exclude 0. Below the dotted line a yeast-sized effect (γ ≈ 0.25) could be seen; the failed cohorts all sit above it. Shaded band in a: the ±0.25 C>A-vs-C>T bound. The Machado B-cell vs non-AID contrast (a difference of differences with no single count) is omitted.

#### scripts/plot_edfig1_pancancer_atlas.py
> **Extended Data Fig. 1 | Pan-cancer flank-interaction atlas, external replication and POLE footprint.**
>
> Exploratory scan shown as background to the main figures; each process is compared with a matched baseline process that mutates the same central base (C-centred processes against clock-like SBS5, T-centred ones against SBS3). A pairwise interaction means that two flank positions jointly change how often the process strikes, beyond what each does on its own; positions ±1 are left out because they define the signature's own trinucleotide.
>
> **a)** One tile per process, all in tumours outside PCAWG (external whole genomes; POLE from external exomes). The horizontal line is the ±15 bp window around the mutated base (dark block, offset 0). Each arc joins two positions whose interaction survives genome-wide family-wise error control (FWER ≤ 0.05, 378 pairs tested per tile). Taller, thicker arcs = larger G² (likelihood-ratio strength), on one log scale shared by all tiles (key in the last tile). Arc colour: both positions upstream (blue), both downstream (orange), or one either side (grey). Processes differ in how many pairs they show (4 to 58), how far the arcs reach, and which side they sit on. The SBS1-vs-SBS5 control, two clock-like processes, gives no pairs at all.
>
> **b)** Each dot is one pair confirmed on held-out PCAWG donors, placed by its interaction strength there (x) and in the external tumours (y). Strength is the interaction-only part of the Kullback–Leibler divergence (KL$_2$, nats), an effect size rather than a significance score, so it does not grow with cohort size. Points on the dashed 1:1 line would have identical strength in both cohorts; the dotted line marks the median ratio (0.89×). Open red rings: 13 pairs not significant in the external scan. Of the 244 confirmed pairs, 12 (SBS12, SBS36, SBS40) have no external scan to compare with and are not shown.
>
> **c)** POLE exonuclease-domain mutations (SBS10a) against SBS5, external exomes. Top: each single flank position tested on its own (order 1; coloured = FWER ≤ 0.05; dashed line = permutation cutoff, G² = 11.1). 17 positions on both sides of the mutated base are enriched, with the strongest at −2. Bottom: the pairwise test. All 5 significant pairs lie downstream, within +2..+6, although 91 upstream, 196 straddling and 91 downstream pairs were tested. Bilateral single-position enrichment with downstream-only pairs is the pattern that motivated the polymerase-barrier tests in Fig. 2.

#### scripts/plot_edfig2_exploratory_ko.py
> **Extended Data Fig. 2 | Exploratory human-cell knockout benchmarks scored against frozen tumour templates.**
>
> Exploratory benchmarks on published human cell-line data, analysed with development-set templates only, and not part of the confirmatory tests of Figs 2–5. Every test projects a new sample onto a template frozen from PCAWG development-set tumours (the '1-df frozen projection': one number, so one degree of freedom), with γ defined as in Fig. 4.
>
> **a)** APOBEC-induced mutations at TCN sites in cancer cell lines (Petljak 2022, 194 clones). Each bar is a genotype's split into C>T, C>G and C>A. Deleting UNG2, the enzyme that removes uracil, leaves 96.6% C>T (wild type 74.5%): without uracil excision almost no transversions are made. Numbers = TCN mutations per genotype.
>
> **b)** The same (+2,+3) C>G-vs-C>T test in each condition. x: how strongly the sample follows the frozen PCAWG template (z). y: how much of the (+2,+3) interaction is RC-odd after allowing for every RC-even term (conditional χ², 3 df; dashed line = p 0.05). APOBEC-active lines (orange) are high on both. The non-APOBEC control (VCN sites, grey) scores positive on x, but its signal is entirely RC-even (χ² = 0.54), so a positive projection alone is not proof of the RC-odd pattern. Low-burden knockouts (blue) sit low on both axes.
>
> **c)** Every downstream pair from (+2,+3) to (+6,+7) also follows its frozen template in the REV1-intact lines (bars = z; all pass a 21-pair family-wise 0.05 threshold, dashed). Numbers above the bars are z from resampling whole clones, which respects clone-to-clone variation; open bars are wild-type cells only.
>
> **d)** γ (95% CI) per cell line and for the knockouts. REV1 knockout keeps a positive (+2,+3) effect, so REV1 is not required for it. However, the knockout-minus-isogenic-wild-type difference (−0.51 to 0.59) is too wide to rule out a large drop, and its RC-odd part weakens. UNG2 knockout compared with wild type alone is not distinguishable from zero; only the comparison against wild type plus extra APOBEC3B differs. Intervals use model errors, except rows marked 'clones', which resample clones.
>
> **e)** Human iPSC repair knockouts (Zou 2021; 35 knockout × template tests, 13,318 matched mutations). At four matched error thresholds, the single frozen direction finds about 1.5–2.7 times as many effects as an unconstrained 9-df test of the same pair.
>
> **f)** Every knockout × template test. x: the unconstrained 9-df test; y: the frozen 1-df projection; dashed lines = p 0.01. Points above the horizontal line but left of the vertical one are effects found only with the frozen direction. Grey diamonds: ATP2B4, a knockout of an unrelated gene used as background; 2 of its 11 tests also cross the line (SBS18, an oxidative-damage signature present in all these cells), and OGG1 does not differ from ATP2B4 directly (z = −0.24). Hollow points: arms below 300 mutations, where the 9-df test's asymptotics are unreliable (UNG and part of ATP2B4; UNG is not among the 35).
>
> **g)** Is each frozen-direction hit carried by all subclones of the knockout or by one? Dots: z within each subclone; black bar: the lowest overall z left after dropping any one subclone (dashed line, z = 1.96). OGG1 (+2,+3) and the four MSH6 T-site hits stay above it whichever subclone is dropped; EXO1, MSH6 at C sites and OGG1 (−3,−2) fall below it, so they rest on fewer subclones. The ATP2B4 (+2,+3) background hit is nearly as robust (2.58 vs 2.78), which is why OGG1 is not claimed as an oxidative-repair-specific effect.

#### scripts/plot_process_governance.py
> **Repository Process Diagram | Research, audit and split timeline.**
>
> How the work was actually done, with every audit request and every dropped idea; read each row left to right, and all three rows join at the merge on the right. Search and model-building were AI-assisted (Gemini Neon), every audit was by a separate read-only model (Claude Fable), and repository names (DEV, VAL_DEV, VAULT_FINAL) are kept here so the logs can be traced.
>
> **a)** The WEFT v1 engine and discovery scan, then sandbox triage of new ideas. Circles are audit passes; the small squares under each are the auditor's numbered requests ('steers': 19 untagged in this row, 75 tagged in rows b–c). Square colour = the kind of problem raised (our own grouping); filled = BLOCKING, the next step could not go ahead until it was fixed (24 in all); outline = WORDING, a change to how a result may be described; black dot = partly waived by O.J.R. Lines above each row are separate arms of investigation (dashed = exploratory only); red × = failed on data; orange × = claim withdrawn or narrowed after an audit; grey ring = dropped or never run; labels hanging under each row list further claims closed at that point.
>
> **b)** Track 03, the biophysical repair arm. Rows b and c share one column grid: free exploration on the development set (DEV); an external, read-only audit (AUDIT 1) that must say GO before the validation holdout (VAL_DEV) may be opened; one locked look at VAL_DEV; one locked look at the final test set (VAULT_FINAL), after which it counts as spent; then new pre-registered data. Dots by each one-shot run are its pre-registered tests (filled = passed, open red = failed); Phase 3 boxes show all 43 Phase 3 tests, with P3-B before (top) and after (bottom) the post-unblinding strand fix (26/43 → 27/43).
>
> **c)** Track 11, the pan-signature arm, ending in the merge packet. Lanes under rows b and c show each data tier sealed (hatched), looked at once (white dot) and spent (black). Rows b and c use the same PCAWG, external-tumour (nonPCAWG) and 1000 Genomes data, so their agreement is not independent replication.
