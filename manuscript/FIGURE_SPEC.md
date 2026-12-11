# Abstract Figure Brief (`FIGURE_SPEC.md`) — Neon → Claude Opus

> **Phase-6 Round-4 Tightening Brief — Claude Opus 5.5 Handoff Brief (2026-12-11, Round-4 Review Sync):**
> Following the Round-4 specialist review (`manuscript/weft-repair_manuscript_review_r4.md`), O.J.R.'s two explicit architecture approvals, and the new empirical suite ([`scripts/p3_posthoc_r4_marginal_and_mirror.py`](../scripts/p3_posthoc_r4_marginal_and_mirror.py) → [`results/p3_posthoc_r4_marginal_and_mirror.json`](../results/p3_posthoc_r4_marginal_and_mirror.json)), `manuscript/draft.md` has been tightened to **4 Main Figures (`Fig. 1–4`) + 3 Extended Data Figures (`Extended Data Fig. 1–3`)** under **Title A** (*Downstream (+2,+3) sequence context biases APOBEC C>G mutagenesis in a strand-specific manner*). Please align figures, legends, and `scripts/build_manuscript_pdf.py` as follows:
> 1. **Tightened `4` Main / `3` Extended Data Figure Architecture (strictly monotonic with `draft.md`):**
>    - **Drop `Extended Data Fig. 4` (`edfig4_pansignature`) completely from the manuscript PDF** (`polbar/` remains documented in `Code and data availability` and `Supplementary Table S5`; `process_governance.{pdf,png}` remains repo-only).
>    - **`Fig. 1`** (`Discovery scans & hairpin/linear decoupling`): unchanged in content (`±15 bp` scan, stem titration vs linear `(+2,+3)`, `3'→5'` primer–template schematic).
>    - **NEW `Fig. 2` (Single-Position (+2,+3) Polarity, 15-df Deviance Split, 1,536 Pentanucleotide & Tumour-Type Stratification — data: `results/p3_posthoc_r4_marginal_and_mirror.json` & `results/p3_posthoc_r3_stratification.json`):**
>      - Lead visually with **single-position `+2` and `+3` Watson–Crick strand-specific asymmetry** across 417 independent APOBEC WGS tumours (`664,888` SNVs: `+2` `A/T OR = 3.21` vs `C>A`, `2.46` vs `C>T`; `+2 = A` `2.91 / 2.76`; `+2 = G` enriching `C>T` `OR = 0.630` matching DeWeerd *et al.* 2022) **contrasted against mirrored `(-3, -2)`** (`-3` near neutral `A/T 1.19 / 1.17`; `-2` pyrimidine `-2 = C` vs `T` `1.97 / 0.51` enzyme-preference pattern rather than `+2 = A`, and 2.1–2.7× lower total 15-df deviance `G²`).
>      - Show the exact **`15 df = 6 additive + 9 pairwise` deviance / $R^2$ decomposition** (`91.2%` / `87.7%` additive vs `8.8%` / `12.3%` pairwise in combined 417 WGS tumours, within which conditional `3`-df RC-odd accounts for `20.0%` / `31.2%` of pairwise deviance and `38.4%` / `42.8%` in held-out PCAWG, collapsing at `(-3,-2)` to `8.8%` / `13.5%`; *schema note:* in `block2_variance_decomposition.m3_m2`, the `G2_p2_*`/`pct_p2_*` keys store the first offset `-3` and `G2_p3_*`/`pct_p3_*` keys store `-2`).
>      - Pair with the **16 `(+2,+3)` dinucleotide raw ratios & Mantel–Haenszel ORs** (`AA` `20.15:1` / `OR = 3.80` to `TC` `3.77:1` / `OR = 0.36`), **empirical `1,536`-context pentanucleotide stratification** (`YTCA` / `RTCA` / `YTCT` / `RTCT` showing both `+2 = G` enrichment in `C>T` [`35.0%` / `30.6%`] and `+2 = A` enrichment in `C>G` [`49.8%` / `51.9%`]), **`TCN` heterogeneity** (`TCA`, `TCG`, `TCC`, `TCT`), and **tumour-type Cochran's *Q* homogeneity** across breast, lung, oesophagus, pancreas, colorectal, cervix, ovary, biliary, and head & neck.
>    - **NEW `Fig. 3` (Residual Non-Additive 4-Cohort $\hat\gamma$ Replication, Mirrored `(-3,-2)` Collapse, and Dual-Contrast `±0.30` Confounders — formerly `Fig. 2`, matching `Section 2.3` & `Table 2`).**
>    - **`Fig. 4`** (`Normal human epithelium, S. cerevisiae mph1Δ/ung1Δ, AID boundaries`), **`Extended Data Fig. 1`** (`Exploratory pan-cancer discovery atlas`), **`Extended Data Fig. 2`** (`Exploratory cell-line knockouts`), and **`Extended Data Fig. 3`** (`Negative boundary checks in human germline and de novo mutations`) remain as audited.
> 2. **`scripts/build_manuscript_pdf.py` & Caption/Register Sync:**
>    - Expect **4 Main (`Fig. 1–4`) + 3 Extended Data (`ED Fig. 1–3`)** figures; remove `edfig4_pansignature` embedding.
>    - Set **`DOI_EXEMPT = {16: "arxiv.org", 17: "arxiv.org", 26: "ISBN", 51: "jstor.org"}`** matching `[1]`–`[51]` in `draft.md` (`[19]` = DeWeerd *et al.* 2022, `[45]` = Bergström 2020, `[46]` = Sasani 2019).
>    - Scrub all remaining flagged phrases in plotting scripts/legends/builder: `"mechanism"` (title), `"Plain-language"` (use `"Marginal-inclusive"` / `"Per-dinucleotide"`), `"Round-2"` / `"Round-3"`, `"replicated: signature classes 6/7"`, `"minor-groove"`, `"confirmatory tallies"`, `"pre-specified confirmatory counts"`, and `"benchmark"`.

> **Phase-5 Round-3 Polish — Superseded by Phase-6 Round-4 Brief Above (2026-12-11, Round-3 Review Sync):**
> Following the Round-3 specialist review (`manuscript/weft-repair_manuscript_review_r3.md`) and the new post-hoc stratification/effect-size suite (`scripts/p3_posthoc_r3_stratification.py` → `results/p3_posthoc_r3_stratification.json`), `manuscript/draft.md` has been polished to **4 Main APOBEC Figures (`Fig. 1–4`) + 4 Extended Data Figures (`Extended Data Fig. 1–4`)** under the biology-first title (*Downstream (+2,+3) sequence context shapes APOBEC C>G mutagenesis through a strand-polar mechanism*). Please align the plots, captions, and `scripts/build_manuscript_pdf.py` cleanly as follows:
> 1. **New 4 Main / 4 Extended Data Architecture (matching `draft.md` strictly monotonically):**
>    - **`Fig. 1` (Discovery Scans & Hairpin/Linear Decoupling):** Retain parity diagram + `weft` ±15 bp scan + hairpin stem titration vs linear `(+2,+3)` persistence + primer–template abasic schematic. Remove any "localises" phrasing (use "present at (+2,+3)" / "3'-side-specific") and clarify Zhu *et al.* 2017 (`mutation_motif` scanned spectra vs genomic background rather than APOBEC outcome contrasts + hairpins).
>    - **`Fig. 2` (Co-Primary 4-Cohort Replication, Mirrored `(-3,-2)` Drop & Dual-Contrast Confounders):** Show **both co-primary contrasts** (`SBS13 C>G vs C>A` AND `SBS13 C>G vs SBS2 C>T`) with exact informative cluster counts (`14/48`, `12/48`, `78/192`, `48/76`) and `$P \ge 0.95$` purity points (`+0.7696 / +0.7932` ext, `+0.7600 / +0.7821` POG570); show mixed parity (~45–57% RC-even) + ~5× drop in total $T_9$ and conditional RC-odd at mirrored `(−3,−2)`; and plot **both contrasts side by side** across `RFD` (`C>G vs C>A` ext `+0.0470` passes, while held-out `PCAWG` `p=0.375` & `POG570` `p=0.113` are marked inconclusive), `TS−NTS`, `YTCA/RTCA`, `≤ 2 kb` clustering (plus strict kataegis external `C>G vs C>T` `Δγ = +0.251`, CI `[+0.075, +0.426]` exceeding `+0.30`), and `≥ 4 bp` homopolymer exclusion (`+0.6131/+0.6701` ext, `+0.6487/+0.6861` POG570). Note in captions/text that unoriented duplex mechanics cannot be the *sole* explanation (rather than "any").
>    - **NEW `Fig. 3` (Plain-Language (+2,+3) Effect Sizes, `TCN` Homogeneity & Tumour-Type Stability — data: `results/p3_posthoc_r3_stratification.json`):** Build from `combined_nonPCAWG_plus_POG570_plain_effect_sizes` and cohort `block3_trinucleotide_strata` / `block4_tumour_type_stratification`:
>      - **Panel a–b (Plain-Language Effect Sizes across 417 independent APOBEC WGS samples, `N = 664,888` SNVs):** 16 `(+2,+3)` dinucleotide raw `C>G:C>A` (`3.77:1` `TC` to `20.15:1` `AA`) & `C>G:C>T` (`0.48:1` `CC` to `2.06:1` `AG`) ratios and Mantel–Haenszel odds ratios (`0.363–3.799` and `0.411–2.941`, with conservative RBG + delete-1 donor jackknife 95% CIs) alongside single-position `+2` (`A = 2.91` vs `T = 0.51`) and `+3` (`A = 1.96` vs `C = 0.58`) marginals.
>      - **Panel c (`TCN` Trinucleotide Homogeneity):** Separate `TCA`, `TCT`, `TCC`, `TCG` estimates across cohorts for both contrasts (`TCA` `+0.74–1.15`, `TCT` `+0.41–0.78`, `TCC` `+0.39–0.71`, rare CpG-adjacent `TCG` attenuated/unpowered at `K=2–15` for `C>G vs C>T`, Cochran's *Q*).
>      - **Panel d (Tumour-Type Stability):** Per-organ-group estimates & informative donor counts across cohorts (highlighting uniform `C>G vs C>T` Cochran's *Q* `p = 0.14–0.38` across breast, lung, oesophagus, pancreas, colorectal, cervix, biliary, ovary, head & neck, plus POG570 `C>G vs C>A` *Q* `= 4.42`, `p = 0.219`).
>    - **`Fig. 4` (Normal Human Epithelium, Yeast `mph1Δ`/`ung1Δ`, & AID Power Boundaries — formerly Fig. 3):** Keep the fixed abasic chemistry schematic (`C → C>G`, `T → C>A`, `A → C>T` + copy over `U`), `Wang 2023` (`C>G:C>A = 1.34:1`) vs `Lawson 2020` (`6.1:1`), `Puzon 2026` yeast clones, and `Taylor 2013`/`Machado 2022` AID power bounds.
>    - **`Extended Data Fig. 1` (Exploratory Pan-Cancer Discovery Atlas):** Rename caption away from benchmark `"Stage-0"` phrasing (`Exploratory pan-cancer discovery atlas...`).
>    - **`Extended Data Fig. 2` (Exploratory Cell-Line Knockouts):** Note pairs `+2..+7` follow their frozen templates (supporting a 3′-side window rather than strict `(+2,+3)` isolation).
>    - **`Extended Data Fig. 3` (Separate Germline & *de novo* Boundary Checks — demoted from former Main Fig. 4):** Keep `χ²/df`, mirrored rate contrasts (`(-3,-2)` strongly `RC-odd` `E/O = 0.16–0.35`, unexplained), `chr20 (-5,-4)` homopolymer parity flip (`2.47× → 0.62×`, `T9 = 43.78`), 10,000-draw Haar 3-df null, VCN inverted triangle, and note `1000G chr20` `TS` (`Z = +4.28 / +3.35`) vs non-significant `NTS` (`Z = +1.50 / +1.83`, paired diff `p = 0.0545 / 0.410`).
>    - **`Extended Data Fig. 4` (Pan-Signature Generalisation & Calibrated Mixture Checks — formerly ED Fig. 3):** **FIX `M0–M3` description** cleanly everywhere in figure labels/captions (`M0` = opportunity baseline, `M1` = single-site marginals, **`M2` = single-site marginals + 6-df RC-even**, **`M3` = full 9-df adding 3-df RC-odd**; verified in `polbar/scripts/v03b_polbar_audit1_pass3.py` `fit_nested_flex`). Keep `SBS17b` & `SBS13` purity retention, `SBS2` downgraded subset, and `SBS40` non-replication.
> 2. **Polish & PDF Builder Checks (`scripts/build_manuscript_pdf.py`):**
>    - Update figure list (`4` Main + `4` ED figures), keep `process_governance.{pdf,png}` repo-only, and keep `DOI_EXEMPT = {16: "arxiv.org", 17: "arxiv.org", 25: "ISBN", 50: "jstor.org"}`.
>    - Remove all residual benchmark words (`Stage-0`, `PASS`, `guardrails`, `arms`, `anchor`, `ledger`) from rendered figure legends/captions.
>    - **Visually check Methods 4.2 in the compiled PDF** to confirm `\overline{b_2}, \overline{b_1}` overbars render visibly over the complement symbols (Fable r3 noticed text extraction dropped them; verify visually on the PDF page!).

> **Phase-4 Option-1 Reframe — Superseded by Phase-5 Round-3 Brief Above (2026-12-11):**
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
- **Design pass 12 (M6.5 Pass 4, Round-3 polish of `9f49a63`, 2026-12-11):**
  - 4 main + 4 ED. New Fig. 3 (plain effect sizes); old Fig. 3 → Fig. 4, old Fig. 4 → ED Fig. 3, old ED Fig. 3 → ED Fig. 4 (scripts and figures `git mv`'d). Passes 1–11 and Section 1 keep their old numbering.
  - Fig. 1: Zhu *et al.* 2017 framed concretely in the legend and on the reach curve (spectra against genomic background; no APOBEC outcome contrast, no hairpins). No "localises" wording remains in any script.
  - Fig. 2: both co-primary contrasts throughout. Panel a adds the total 9-df evidence under each plot; panel c shows C>G vs C>A and C>G vs C>T with informative K (14/48, 12/48, 78/192, 48/76, asserted), P ≥ 0.95 purity rows and homopolymer-removed rows; panel d draws both contrasts side by side for replication strand (incl. the four POG570 maps), transcription strand, YTCA − RTCA, ≤ 2 kb clustering and kataegis, with every interval that is not inside ±0.30 flagged on canvas by rule (CI not within the zone).
  - New Fig. 3 (`scripts/plot_fig3_effect_sizes.py`): a raw-ratio 4×4 maps with single-base strips (the suite's "shape of the data" panel for the effect itself); b Mantel–Haenszel odds-ratio forest for 16 dinucleotides and the +2 / +3 marginals; c TCA/TCT/TCC/TCG strata × 4 cohorts with Cochran's Q; d organ groups (K ≥ 3) × 4 cohorts with pooled estimates and Q.
  - ED Fig. 1 retitled "Exploratory pan-cancer discovery atlas…"; ED Fig. 2 retitled without "benchmark", and panel c now says the pairs out to (+6,+7) follow their own frozen templates (a 3′-side window); ED Fig. 3 legend adds the chr20 homopolymer even/odd flip (2.47 → 0.62), the (−3,−2) even/odd range (0.16–0.35) and the transcribed/non-transcribed z values (+4.28/+3.35 vs +1.50/+1.83), all asserted; ED Fig. 4 model ladder and legend now read M0 = genome opportunity, M1 = single-site marginals, M2 = + 6-df RC-even, M3 = + 3-df RC-odd (full 9 df).
  - Benchmark vocabulary (Stage-0, PASS, guardrails, arms, anchor, ledger, benchmark) removed from every rendered string and now refused by the build script's lint gate.
  - `scripts/build_manuscript_pdf.py`: 4 main + 4 ED; Table 2 (18 rows) is set whole as a top-of-page float with header-safe column widths (its `n(C>A)` / `n(C>T)` headers collided and one row was stranded on the next page). Overbars on b₂, b₁ in Methods 4.2 checked on the rendered page: present.
  - `process_governance` was not rebuilt: no tallies changed.
- **Design pass 11 (M6.5 Pass 3, Option-1 reframe of `bad41ab`, 2026-12-11):**
  - 4 main + 3 ED. Old Fig. 2 → ED 3, old 4 → 2, old 5 → 3, old 3 → 4 (scripts and figures `git mv`'d). Passes 1–10 and Section 1 keep the old numbering.
  - **Correction:** the SBS2/SBS13 colours in old Fig. 1e were inverted (`lor_diff_16` is SBS13 − SBS2). Fixed in Fig. 1c and now guarded by an assert.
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
- **Panels:** a scan + parity split on the real C>G vs C>A table; b arc map, replication, reach (Zhu 2017 labelled as spectra vs genomic background, their finding, not a software limit); c hairpin titration, SBS2/SBS13 grids, P ≥ 0.95 ladder; d primer–template geometry + uracil/abasic chemistry.

### Figure 2 — `figures/fig2_apobec.{png,pdf}` · `scripts/plot_fig2_apobec.py`
- **Panels:** a mirrored χ²/df with even/odd labels and total 9-df evidence; b outcome triangle; c four-cohort replication of both co-primary contrasts with K, purity and homopolymer sensitivity rows; d dual-contrast ±0.30 confounder forest (exceptions flagged on canvas).
- **Inputs:** `results/p3_posthoc_r3_stratification.json`, `results/p3_posthoc_r2_diagnostics.json`, `results/p3_posthoc_ytca_and_tcr.json`, the four confirmatory JSONs.

### Figure 3 — `figures/fig3_effect_sizes.{png,pdf}` · `scripts/plot_fig3_effect_sizes.py`
- **Panels:** a raw C>G:C>A and C>G:C>T ratio maps (16 dinucleotides + single-base strips); b Mantel–Haenszel odds-ratio forest; c TCN strata; d organ-group strata.
- **Input:** `results/p3_posthoc_r3_stratification.json` only. Ratios are recomputed from the stored counts (the stored ratio fields are rounded), which is why CC reads 0.48 as in Table 2.

### Figure 4 — `figures/fig4_normal_yeast.{png,pdf}` · `scripts/plot_fig4_normal_yeast.py`
- **Panels:** a normal tissue; b yeast chemistry with ung1Δ and mph1Δ; c yeast/AID forest, C>G vs C>A first; d donor concentration; e detection limits. Formerly Fig. 3.

### Extended Data Figure 3 — `figures/edfig3_germline.{png,pdf}` · `scripts/plot_edfig3_germline.py`
- **Panels:** a mirrored rate χ²/df; b random-subspace (Haar) null, drawn as mean ± s.d. and 95th percentile because the JSON stores no individual draws; c inverted triangle, z forest (incl. chr20 TS/NTS), parent of origin; d 16-cell z; e homopolymer flip. Formerly main Fig. 4.

### Extended Data Figure 4 — `figures/edfig4_pansignature.{png,pdf}` · `scripts/plot_edfig4_pansignature.py`
- **Panels:** a nested models M0–M3; b mixture check; c internal transfer check; d 31-combination atlas; e held-out gains. Formerly ED Fig. 3.

### Extended Data Figure 1 — `figures/edfig1_pancancer_atlas.{png,pdf}` · `scripts/plot_edfig1_pancancer_atlas.py`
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

### Extended Data Figure 2 — `figures/edfig2_exploratory_ko.{png,pdf}` · `scripts/plot_edfig2_exploratory_ko.py`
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

25. **Pass 4 — "~45–57% RC-even" (draft §2.2 and Discussion):** from `p3_posthoc_r2_diagnostics.json`, the RC-even share of conditional χ²/df at (+2,+3) is 43.1% (external) and 56.8% (POG570) for C>G vs C>A, but 33.8% and 29.2% for C>G vs C>T. The quoted range therefore describes C>G vs C>A only (and its lower end is 43%, not 45%). Fig. 2a legend states the range over all four panels (29–57%). `[WORDING]`
26. **Pass 4 — "interaction strength drops fivefold at (−3,−2)" (Abstract, §2.2 heading, Discussion):** total T₉ falls 5.3× / 5.6× for C>G vs C>T but only 1.5× / 1.6× for C>G vs C>A (587 → 391 external; 453 → 277 POG570); for C>G vs C>A it is the conditional RC-odd part that falls 5.0× / 5.3×. §2.2 body text says this correctly; the Abstract, heading and Discussion sentence ("total interaction strength drops fivefold") read as if it held for both contrasts. Fig. 2a prints both sets of numbers. `[WORDING]`
27. **Pass 4 — replication-strand C>G vs C>A:** besides held-out PCAWG (p = 0.375) and POG570 constitutive (p = 0.113), the PCAWG development split (CI −0.47 to +0.13, p = 0.199) and the POG570 K562 map (CI −0.333 to +0.0001, p = 0.058) also fail to stay inside ±0.30. Fig. 2d flags all four; the draft names two. `[WORDING]`
28. **Pass 4 — kataegis C>G vs C>A:** not inside ±0.30 in either cohort (external CI −0.238 to +0.338; POG570 −0.088 to +0.567). Fig. 2d flags both as inconclusive; the draft says "underpowered", which is consistent.
29. **Pass 4 — held-out PCAWG TCN Cochran's Q for C>G vs C>T (p = 0.974)** is on 3 strata (df = 2; TCG, K = 2, is excluded by the script), not 4. Fig. 3c prints the p-values without a df label; §2.3 says "across all four strata" only for the external and POG570 cohorts, so no change is needed.
30. **Pass 4 — residual "benchmark" in the paper text:** `draft.md` line 332 (Supplementary Table S3, Petljak/Zou row, last cell) still reads "Exploratory development-set benchmark only". It is table text, not a figure legend, so the build gate does not catch it; the figures and legends are clean. `[WORDING]`

### Verbatim baked-in legends

#### scripts/plot_fig1_discovery.py
> **Fig. 1 | A strand-parity split, and why APOBEC targeting and APOBEC outcome are separate questions.**
>
> Background for the paper: how the parity split works, what the exploratory scan finds, and why APOBEC raises two separate questions (which cytosine is hit, and which mutation results). All data here are exploratory or external replication; the main tests are in Figs 2 and 3.
>
> **a)** Left: weft tests every pair of flanking positions within ±15 bp of a mutated base (C) for an effect beyond the two bases acting separately. Right: the parity split. Read from the opposite strand, the dinucleotide (G,T) becomes (A,C). Any 4×4 interaction table, here C>G vs C>A at (+2,+3), is the exact sum of an RC-even table, in which strand partners are equal (outlined: −0.12 and −0.12), and an RC-odd table, in which they are opposite (−0.31 and +0.31). A property of double-stranded DNA that looks the same from both strands can only be RC-even.
>
> **b)** Left: every confirmed pair as an arc joining its two positions (thicker = stronger). Above: APOBEC signatures SBS2 (pink) and SBS13 (green). Below: clock-like SBS1 + SBS5 (black) and other cohorts (grey). Right, top: share of the 275 pairs found in half of PCAWG that recur in unseen data. Right, bottom: how many confirmed pairs reach beyond a given distance, with landmarks from earlier work. Zhu et al. 2017 also tested pairs and scanned to ±10 bp, comparing each mutation spectrum with its genomic background, and found effects beyond ±2 bp weak. They did not contrast one APOBEC outcome with another or examine hairpins, which is where the long-range pairs here arise.
>
> **c)** Left: targeting. Stems are counted from the pair (−3,+1) that closes a 3-base loop with the target C at its 3′ end. Both APOBEC signatures rise together to about 4× at ≥5 stem pairs, while SBS5 stays near 1 (bars = 95% CI). Middle: outcome. Cells show which (+2,+3) bases favour SBS13 (green) or SBS2 (pink); the pattern is nearly the same without a hairpin as in one (r = 0.95 external, 0.77 held-out PCAWG). Right: at P ≥ 0.95 purity the (+2,+3) difference weakens as sites are removed but stays the strongest pair, even in hairpin-free TCA alone (p = 1.4×10⁻¹⁰).
>
> **d)** Left: why (+2,+3) is well placed to act. A polymerase reads its template 3′→5′, so it has copied +3 and +2 before reaching the lesion at 0; they sit in the new double strand behind the active site. Position +1 may matter more but is held fixed by design. Right: APOBEC makes uracil. Copied directly, it gives C>T. If it is cut out, the base put in opposite the gap decides the outcome: C gives C>G, T gives C>A and A gives C>T. So C>T mixes two routes, and C>G vs C>A is the only contrast that is purely post-excision.

#### scripts/plot_fig2_apobec.py
> **Fig. 2 | Both primary C>G comparisons replicate at (+2,+3) in four tumour cohorts, weaken at the mirror position and largely resist confounders.**
>
> Does the (+2,+3) effect replicate, is it specific to that position, and does it survive the obvious confounders? Two comparisons are treated as equally primary: C>G vs C>A and C>G vs C>T. γ scores how differently two mutation types use (+2,+3), along one RC-odd direction fixed in the first PCAWG split (0 = no difference; 1 = as large as in that split).
>
> **a)** Position test. Bars: evidence (χ² per degree of freedom, each part tested given the other) for the RC-even (blue) and RC-odd (orange) parts at four pairs of positions. Numbers: even/odd ratio, below 1 when RC-odd leads. At (+2,+3) both parts are present (RC-even share 29%–57%). At the mirror position (−3,−2) the RC-odd part falls 5.0–5.3-fold for C>G vs C>A and 18–25-fold for C>G vs C>T, without vanishing. Line under each plot: total evidence on all 9 df, which falls 5.3–5.6-fold for C>G vs C>T but only 1.5–1.6-fold for C>G vs C>A. A property that looks the same from both strands can therefore not be the sole explanation. Axes differ.
>
> **b)** The (+2,+3) table for each pair of outcomes (log-odds; purple favours the first-named outcome; PCAWG development set). C>G differs from both others in the same way; C>A and C>T barely differ. C>G vs C>A compares two outcomes that both follow uracil excision; C>G vs C>T has far more mutations, but C>T mixes direct copying of uracil with post-excision bypass (Fig. 1d).
>
> **c)** Replication. Both C>G vs C>A (orange circles) and C>G vs C>T (black squares) are positive in every cohort; C>A vs C>T (grey diamonds) stays near 0, below its +0.25 bound. K = number of informative donors or samples for the two primary comparisons. Hollow: sensitivity checks. Keeping only mutations assigned to the signature with probability P ≥ 0.95 brings C>G vs C>A (0.77 and 0.76) close to C>G vs C>T (0.79 and 0.78); removing sites near runs of 4 or more identical bases changes little. Bars = 95% CI.
>
> **d)** Confounders, both comparisons side by side. Change in γ between two groups of sites (95% CI); an interval inside the blue zone (±0.30, about half the effect) counts as bounded, which is not the same as zero. Flags mark the exceptions. For replication strand, C>G vs C>A is inconclusive in both PCAWG splits, in POG570 and in one of its four cell-line maps, because C>A is rarer. In dense mutation showers (kataegis) the external C>G vs C>T difference is +0.251 (+0.075 to +0.426), excluding 0 and running past the zone; C>G vs C>A is inconclusive there in both cohorts. Y = C/T, R = A/G (motif classes, not proof of which enzyme acted). The faint row is the first POG570 run, invalidated by a strand-indexing error (Supplementary Note 1). Numbers beside the replication-strand rows: lagging-to-leading mutation ratio. Apart from the replication-strand C>G vs C>T rows, all are sensitivity analyses added after the main tests.

#### scripts/plot_fig3_effect_sizes.py
> **Fig. 3 | The (+2,+3) effect in plain numbers: a five-fold range in C>G:C>A, present across TCA and TCT sites and across tumour types.**
>
> What the (+2,+3) effect means in plain counts, and whether it depends on the neighbouring base or the tumour type. Panels a and b pool the two cohorts that played no part in fixing the method: external tumours and metastatic POG570 (417 whole genomes, N = 664,888 APOBEC mutations). All analyses here were added after the main tests.
>
> **a)** How many C>G mutations there are for each C>A (top) or C>T (bottom), for every pair of bases at +2 (rows) and +3 (columns). Colour compares each cell with the ratio over all sites (7.4 and 0.93); purple = more C>G. The strips give the same ratio for one base at a time. C>G:C>A runs from 3.77 at TC to 20.15 at AA (5.3-fold); C>G:C>T from 0.48 at CC to 2.06 at AG (4.3-fold).
>
> **b)** The same comparison as odds ratios that hold donor and trinucleotide fixed (Mantel–Haenszel; each dinucleotide or base against all the others; bars = 95% CI, the wider of two standard errors; log scale). Odds ratios span 0.363–3.799 for C>G vs C>A (orange) and 0.411–2.941 for C>G vs C>T (black). Rows are ordered by the C>G vs C>A odds ratio; numbers on the right are the raw ratios from a. Much of the gradient comes from single bases: A at +2, and A or G at +3, favour C>G. These odds ratios therefore include single-base effects, which γ (Fig. 2) removes.
>
> **c)** Is it one longer motif? γ estimated separately for each base at +1 (TCA, TCT, TCC, TCG) in each cohort; K = informative donors or samples; bars = 95% CI, arrows = interval runs off the axis, hollow = fewer than 5. TCA and TCT, the usual APOBEC targets, are clearly positive in every cohort for both comparisons. TCC is weaker, and TCG, which is rare and lies next to a CpG, is weak or undetermined (K = 2–15 for C>G vs C>T). Below: Cochran's Q test of whether the four estimates agree; they differ in the external and POG570 cohorts, so the size of the effect depends on +1 although its direction does not.
>
> **d)** Is it one tumour type? γ by organ for groups with at least 3 informative donors (K, right). Short vertical lines: pooled estimate for each cohort. C>G vs C>T does not differ detectably between organs in any cohort (Cochran's Q, p = 0.14–0.38). For C>G vs C>A, informative donors are mostly breast except in POG570, where four organs agree (Q = 4.42, p = 0.22). Groups with few donors have wide intervals, so modest differences cannot be excluded.

#### scripts/plot_fig4_normal_yeast.py
> **Fig. 4 | Supporting (+2,+3) evidence in normal human epithelium and yeast, and the limits of detection.**
>
> Is the (+2,+3) effect seen outside cancer? Supporting evidence from normal human tissue and from yeast carrying human APOBEC, with the limits of what these smaller datasets can show. γ is defined as in Fig. 2 (0 = two mutation types use (+2,+3) identically).
>
> **a)** Normal tissue. C>G vs C>A is positive in small-intestine crypts (Wang 2023) and bladder urothelium (Lawson 2020), and C>G vs C>T is positive in both. Lawson rests on 10 donors (exact sign-flip p = 0.064), so it is supportive, not decisive. Wang fails the C>A vs C>T bound (×): its C>G:C>A ratio is only 1.34:1, consistent with extra non-APOBEC C>A such as SBS18. Hollow = pooled (secondary); grey = duplex NanoSeq (Abascal 2021), exploratory and too imprecise to read. Arrowheads: interval cut at the panel edge.
>
> **b)** Why yeast helps. Uracil copied directly gives C>T. If Ung1 cuts it out, the base inserted opposite the abasic site decides the outcome: A gives C>T, T gives C>A, C gives C>G. Deleting UNG1 (ung1Δ) closes the abasic route, leaving only direct copying; deleting MPH1 (mph1Δ) closes the error-free detour, so more sites reach error-prone copying. C>T therefore mixes two routes, and C>G vs C>A is the purely post-excision comparison.
>
> **c)** Yeast APOBEC clones (Puzon 2026). C>G vs C>A, the post-excision comparison, is positive but imprecise; C>G vs C>T is positive but smaller than in tumours. C>T with Ung1 does not differ detectably from C>T without it. Consistent with the effect acting after excision; a small A-insertion effect is not excluded. Yeast (Taylor 2013) and B-cell (Machado 2022) AID data are too imprecise to tell.
>
> **d)** Germline-style tests (Extended Data Fig. 3) on all normal somatic mutations. Top: share of mutations per donor. In Moore 2021, 3 donors give 89.5% of calls (effective donors ≈ 2.8) and are also in Wang 2023 (hatched), so Moore is not independent. Bottom: Holm-adjusted p for four tests; Moore passes 3, NanoSeq none.
>
> **e)** Limits of detection. Each point is one estimate: x, informative mutations; y, half-width of its 95% CI; filled if the interval excludes 0. An effect of yeast size (γ ≈ 0.25) is detectable only below the dotted line.

#### scripts/plot_edfig1_pancancer_atlas.py
> **Extended Data Fig. 1 | Exploratory pan-cancer discovery atlas of flank interactions, external replication and POLE footprint.**
>
> Exploratory scan shown as background to the main figures; each process is compared with a matched baseline process that mutates the same central base (C-centred processes against clock-like SBS5, T-centred ones against SBS3). A pairwise interaction means that two flank positions jointly change how often the process strikes, beyond what each does on its own; positions ±1 are left out because they define the signature's own trinucleotide.
>
> **a)** One tile per process, all in tumours outside PCAWG (external whole genomes; POLE from external exomes). The horizontal line is the ±15 bp window around the mutated base (dark block, offset 0). Each arc joins two positions whose interaction survives genome-wide family-wise error control (FWER ≤ 0.05, 378 pairs tested per tile). Taller, thicker arcs = larger G² (likelihood-ratio strength), on one log scale shared by all tiles (key in the last tile). Arc colour: both positions upstream (blue), both downstream (orange), or one either side (grey). Processes differ in how many pairs they show (4 to 58), how far the arcs reach, and which side they sit on. The SBS1-vs-SBS5 control, two clock-like processes, gives no pairs at all.
>
> **b)** Each dot is one pair confirmed on held-out PCAWG donors, placed by its interaction strength there (x) and in the external tumours (y). Strength is the interaction-only part of the Kullback–Leibler divergence (KL₂, nats), an effect size rather than a significance score, so it does not grow with cohort size. Points on the dashed 1:1 line would have identical strength in both cohorts; the dotted line marks the median ratio (0.89×). Open red rings: 13 pairs not significant in the external scan. Of the 244 confirmed pairs, 12 (SBS12, SBS36, SBS40) have no external scan to compare with and are not shown.
>
> **c)** POLE exonuclease-domain mutations (SBS10a) against SBS5, external exomes. Top: each single flank position tested on its own (order 1; coloured = FWER ≤ 0.05; dashed line = permutation cutoff, G² = 11.1). 17 positions on both sides of the mutated base are enriched, with the strongest at −2. Bottom: the pairwise test. All 5 significant pairs lie downstream, within +2..+6, although 91 upstream, 196 straddling and 91 downstream pairs were tested. Bilateral single-position enrichment with downstream-only pairs is exploratory; the calibrated mixture checks of other signatures are in Extended Data Fig. 4.

#### scripts/plot_edfig2_exploratory_ko.py
> **Extended Data Fig. 2 | Exploratory human cell-line knockouts scored against frozen tumour templates.**
>
> Exploratory analyses of published human cell-line data, using development-set templates only, and not part of the main tests (Figs 2–3). Every test projects a new sample onto a template frozen from PCAWG development-set tumours (the '1-df frozen projection': one number, so one degree of freedom), with γ defined as in Fig. 2.
>
> **a)** APOBEC-induced mutations at TCN sites in cancer cell lines (Petljak 2022, 194 clones). Each bar is a genotype's split into C>T, C>G and C>A. Deleting UNG2, the enzyme that removes uracil, leaves 96.6% C>T (wild type 74.5%): without uracil excision almost no transversions are made. Numbers = TCN mutations per genotype.
>
> **b)** The same (+2,+3) C>G-vs-C>T test in each condition. x: how strongly the sample follows the frozen PCAWG template (z). y: how much of the (+2,+3) interaction is RC-odd after allowing for every RC-even term (conditional χ², 3 df; dashed line = p 0.05). APOBEC-active lines (orange) are high on both. The non-APOBEC control (VCN sites, grey) scores positive on x, but its signal is entirely RC-even (χ² = 0.54), so a positive projection alone is not proof of the RC-odd pattern. Low-burden knockouts (blue) sit low on both axes.
>
> **c)** Every downstream pair from (+2,+3) out to (+6,+7) also follows its own frozen template in the REV1-intact lines (bars = z; all clear a 21-pair family-wise 0.05 threshold, dashed), so the effect marks a 3′-side window and not (+2,+3) alone. Numbers above the bars are z from resampling whole clones, which respects clone-to-clone variation; open bars are wild-type cells only.
>
> **d)** γ (95% CI) per cell line and for the knockouts. REV1 knockout keeps a positive (+2,+3) effect, but its role stays open: the knockout-minus-isogenic-wild-type difference (−0.51 to 0.59) is too wide to rule out a large drop, and its RC-odd part weakens. UNG2 knockout compared with wild type alone is not distinguishable from zero; only the comparison against wild type plus extra APOBEC3B differs. Intervals use model errors, except rows marked 'clones', which resample clones.
>
> **e)** Human iPSC repair knockouts (Zou 2021; 35 knockout × template tests, 13,318 matched mutations). At four matched error thresholds, the single frozen direction finds about 1.5–2.7 times as many effects as an unconstrained 9-df test of the same pair.
>
> **f)** Every knockout × template test. x: the unconstrained 9-df test; y: the frozen 1-df projection; dashed lines = p 0.01. Points above the horizontal line but left of the vertical one are effects found only with the frozen direction. Grey diamonds: ATP2B4, a knockout of an unrelated gene used as background; 2 of its 11 tests also cross the line (SBS18, an oxidative-damage signature present in all these cells), and OGG1 does not differ from ATP2B4 directly (z = −0.24). Hollow points: tests with fewer than 300 mutations, where the 9-df test's asymptotics are unreliable (UNG and part of ATP2B4; UNG is not among the 35).
>
> **g)** Is each frozen-direction hit carried by all subclones of the knockout or by one? Dots: z within each subclone; black bar: the lowest overall z left after dropping any one subclone (dashed line, z = 1.96). OGG1 (+2,+3) and the four MSH6 T-site hits stay above it whichever subclone is dropped; EXO1, MSH6 at C sites and OGG1 (−3,−2) fall below it, so they rest on fewer subclones. The ATP2B4 (+2,+3) background hit is nearly as robust (2.58 vs 2.78), which is why OGG1 is not claimed as an oxidative-repair-specific effect.

#### scripts/plot_edfig3_germline.py
> **Extended Data Fig. 3 | Boundary checks: germline and de novo context effects are distinct from APOBEC and follow no simple upstream–downstream rule.**
>
> Boundary checks. Germline and de novo mutations are a separate case: they come from many processes, so these panels do not test APOBEC. They mark the limits of what strand parity can tell us. All tests in a, b, d and e are post hoc.
>
> **a)** Where mutations occur, compared with matched sites nearby. Bars as in Fig. 2a (χ² per degree of freedom; blue RC-even, orange RC-odd; numbers are even/odd ratios; axes differ). The mirror pairs rule out a simple 'upstream even, downstream odd' rule: RC-odd dominates upstream at (−3,−2) in all three datasets (even/odd 0.16–0.35; unexplained), and RC-even leads downstream at (+2,+3).
>
> **b)** Is the (−5,−4) RC-even signal specific to DNA shape (stacking energy ΔG, Roll, Twist)? Those 3 numbers capture a share of the signal (diamonds), but so do 3 random directions: grey bars = mean ± s.d. of 10,000 random draws, ticks = their 95th percentile. Only HGDP exceeds chance (p = 0.024); 1000G (p = 0.31) and deCODE (p = 0.23) do not.
>
> **c)** Which mutation results, at non-APOBEC sites, scored on the APOBEC RC-odd direction. The geometry is inverted: in APOBEC tumours C>G stands apart, in the germline C>T does, while C>G and C>A match (diamonds near 0). Shaded: |z| < 1.96. Hollow rows are secondary or post hoc. Within chr20 genes the transcribed strand is significant (z = +4.28 and +3.35) and the non-transcribed strand alone is not (+1.50 and +1.83), although the two strands do not differ significantly from each other; the mirror pair (−3,−2) also differs. Right: deCODE by parent of origin (95% CI); no difference detected (p = 0.83 and 0.94).
>
> **d)** Which dinucleotides at (−5,−4) depart from expectation (z-score per cell; purple = more mutation, orange = less). The steadiest feature is depletion at AT (z = −4.3, −6.1, −4.3), one of four self-complementary steps (outlined), which are RC-even by construction.
>
> **e)** Removing sites near runs of 4 or more identical bases (1000G chr20) flips (−5,−4) from RC-even to RC-odd (even/odd 2.47 to 0.62) and removes the (+4,+5) signal, so both depend partly on such runs.

#### scripts/plot_edfig4_pansignature.py
> **Extended Data Fig. 4 | Pan-signature generalisation and calibrated mixture checks: related structure in other processes, with its limits.**
>
> Supporting checks beyond APOBEC: do other mutational processes show (+2,+3) or (−3,−2) structure, and could signature mixing explain it? External tumours here overlap those in Fig. 2, so this is not independent evidence for the main result.
>
> **a)** The models compared, each adding one ingredient to the last. M0: how often each sequence occurs in the genome (opportunity). M1: plus single-site effects of each flanking base. M2: single-site effects plus the 6 RC-even interaction terms. M3: the full 9-term model, adding the 3 RC-odd terms. M3 vs M2 therefore tests what the RC-odd part adds.
>
> **b)** Mixture check. If the RC-odd signal came from contamination by other signatures, it should shrink in the purest samples (ratio R well below 1). Grey bars: range of R across 32 simulated contaminated mixtures (ticks = expected value). Black: observed R with 95% CI for SBS17b and SBS13, which stays near 1 and sits above every simulated mixture. Dark grey rows are not counted as evidence: all SBS2 samples are also SBS13 samples and its CI lower end (0.834) dips below the highest draw (0.843), and SBS7a lost its signal in held-out PCAWG donors. Open circles: held-out PCAWG donors.
>
> **c)** Internal transfer check, not a comparison with existing signature tools. A frozen RC-odd template separates signature pairs in new samples: AUC 0.83–0.96 (orange, bars = 95% CI) versus 0.49–0.53 with the RC-odd term set to zero, which gives about 0.5 by construction (open circles).
>
> **d)** Exploratory atlas of 31 signature × mutation-class combinations (PCAWG development set, used to choose those tested later). x: share of each combination's 9-term interaction carried by the 3 RC-odd directions; with no preference it would be about 1/3 (dashed). Filled = RC-odd term significant with donor-clustered errors (p < 0.05); dot area ~ number of mutations; orange = above 1/3, blue = below; bold = combinations carried into the held-out test (e).
>
> **e)** Does adding the RC-odd term (M3 vs M2) predict held-out data better? Each dot is the gain in log-likelihood on unseen samples (log scale); signature-class and single-trinucleotide tests succeed when the gain is positive in at least 4 of 5 cross-validation folds (right-hand numbers) and in a frozen-template transfer; germline tests succeed above +5 nats (dashed line). SBS40 C>A did not replicate (3/5 folds, n = 45,222 mutations in 203 samples). A cross-signature correlation seen in the discovery split (ρ = 0.62) shrank to 0.33 in held-out PCAWG donors (one-sided permutation p = 0.11) and is not claimed.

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
