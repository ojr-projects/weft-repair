# Mode C — Manuscript Creation & Release Checklist (`MANUSCRIPT_CHECKLIST.md`)

> Synced with [`docs/templates/MANUSCRIPT_CHECKLIST.md`](../docs/templates/MANUSCRIPT_CHECKLIST.md). Governed by [`docs/MANUSCRIPT_PROTOCOL.md`](../docs/MANUSCRIPT_PROTOCOL.md).

---

## Stage Tracker (`M1`–`M7`)

- [x] **M1 — Literature Seed, Narrative Outline & Abstract Figure Briefs (Gemini Neon)**
  - Seed reference papers gathered (`manuscript/references_seed.md`).
  - First-draft narrative outline completed (`manuscript/outline.md`), including explicit placeholder for **Methods §X.1** (procedural AI-hillclimbing & anti-leakage governance lead-in).
  - Abstract figure purposes/messages written (`manuscript/FIGURE_SPEC.md`, Section 1 only — zero chart-type prescriptions), identifying **"shape of the data" panorama inputs**, **real-data competitor-improvement / head-to-head contrast plots**, **inner statistical/numerical mechanism exposure**, and auditing verified tables/JSONs for **remaining interesting verified biology** (`Suite-Level Mechanism & Biology Coverage Check`), plus verified inputs for `Extended Data Fig. 1` (Stage-0 pan-cancer atlas), `Extended Data Fig. 2` (exploratory human-cell knockouts: `Petljak 2022` & `Zou 2021`, added 2026-12-10), and `Extended Data Fig. 3` (governance cycle).
- [x] **M2 — Visual Exploration, Main Figures, Extended Data Figs & Legends (Claude Opus)**
  - Main publication composites built & audited (`figures/`), including mandatory **"Shape of the Data" panorama panels** (`Fig. 1b`, `Fig. 2d`, `ED Fig. 1a`, `ED Fig. 2f`), **real-data competitor-improvement / head-to-head contrast plots** (`Fig. 1a,c`, `Fig. 2b,c,e`, `ED Fig. 2e–f`), and **inner-mechanism exposure** (`Fig. 2a–c`, `Fig. 3a/c`, `Fig. 4a`, `Fig. 5d–e`, `ED Fig. 2b,e–g`).
  - Pass 6 (`8a3753a`/`390b168`) built `Extended Data Fig. 1` (`edfig1_pancancer_atlas`) and scrubbed §2.2 Rule 4 labels across `Figs 1–5`; Pass 7 (`c804bd3`) built **`Extended Data Fig. 2` (`edfig2_exploratory_ko`)** badged `Exploratory · development-set benchmark` and renumbered governance → **`Extended Data Fig. 3` (`edfig3_governance`)**.
  - Rich, slightly for-dummies legend rendered directly below every image in axis-label font size; descriptions & legends delivered in `manuscript/FIGURE_SPEC.md` (Section 2).
- [x] **M3 — Full Manuscript Draft Anchored to Figures (Gemini Neon)**
  - Complete draft (`manuscript/draft.md`) explicitly referencing the constructed figures and verified result artifacts (zero hard-coded stale numbers).
  - **Prose, Tables, Typography & Terminology (`docs/MANUSCRIPT_PROTOCOL.md` §2.2):** Overhauled into linear Minimap2-style prose with explicit **Main Tables 1–2 + Supplementary Tables S1–S5** (never peppering exhaustive matrices into body paragraphs), single body typeface (zero backtick spam even in Methods), zero bold-for-emphasis in body paragraphs, and plain scientific terminology (zero leaked `DEV`/`VAL_DEV`/`VAULT_FINAL`/code tokens in prose or Main Tables).
  - **Brief Methods §X.1 Lead-In + `Extended Data Note 1` (`42dc119`):** Methods §4.1 opens with one crisp ~112-word paragraph pointing to `Extended Data Fig. 3` and `Extended Data Note 1`, while the full procedural AI-hillclimbing, adversarial audit, and anti-slop/Goodharting/sandbagging record lives cleanly in `Extended Data Note 1` so core Methods (§4.2–4.7) read like a standard standalone paper.
- [x] **M4 — Independent Big-Picture Sense Check (Independent Neon Review Subagent)**
  - Fresh, clean-context Neon subagent reviewed `manuscript/draft.md` (`manuscript/review_m4_neon.md`), followed by a second fresh §2.1/§2.2 governance & readability audit (`manuscript/review_m5_governance_audit.md`) integrating all §2.2 structural fixes and verifying the brief §4.1 + `Extended Data Note 1` separation.
- [x] **M5 — Open-Ended Editorial & Visual Back-and-Forth (Claude Fable/Opus ↔ Gemini Neon)**
  - Opus audited sense, meaning, rigor, and visual alignment (`manuscript/review_m5_opus.md`, pass-5/pass-6 figures), re-checked for inner-mechanism exposure and remaining verified biology (`7a359f2`).
  - **Neon Salt-Grain & Scope Filter:** All 12 Opus M5 steers triaged (`manuscript/m5_triage.md`) and adopted cleanly alongside the §2.2 Minimap2 protocol overhaul.
  - Converged prose draft locked prior to Neon M6.
- [x] **M6 — Dual Independent Reference Verification (Independent Opus Agent + Independent Neon Agent)**
  - [x] Independent Opus reference-check report (`manuscript/refcheck_opus.md`, `52e0d0a`).
  - [x] Independent Neon reference-check report (`manuscript/refcheck_neon.md`, clean-context check against `2ade861`).
  - **Paywall Triage List for O.J.R.:**
    - *Important paywalled papers needing O.J.R. gathering (core methods, numbers, or claims relied upon):* **Pleasance *et al.* 2020** (*Nat. Cancer* 1, 452–468, POG570 cohort; publisher-paywalled, no PMCID, though our public somatic/RNA data were analyzed directly). *(Note: **Lawson *et al.* 2020** [*Science* 370, 75–82] was flagged closed by Unpaywall in `refcheck_opus.md`, but Neon verified the open author manuscript on PubMed Central `PMC7895240`.)*
    - *Unaccessed paywalled papers explicitly accepted as low-consequence field-obvious citations:* Amari 2001 (`10.1109/18.930911`), Westfall & Young 1993 (ISBN `978-0-471-55761-6`), Holm 1979 (`https://www.jstor.org/stable/4615733`), Dwork *et al.* 2015 (`10.1126/science.aaa9375`, OA preprint `arXiv:1506.02629`), plus to-be-restored canonical statistical citations Cameron & Miller 2015 (CR1, `10.3368/jhr.50.2.317`), Schuirmann 1987 (TOST, `10.1007/BF01068419`), and Deming & Stephan 1940 (IPF, `10.1214/aoms/1177731829`).
  - *Merged M6 Fixes Folded Into `manuscript/draft.md` (`39` sequentially ordered references `[1]`–`[39]`):* Resolved all 6 `[VERIFY_DOI_IN_M6]` (`[2]`, `[11]`, `[12]` ISBN `978-0-471-55761-6`, `[13]`, `[17]`, `[33]` *PNAS* **123**, e2609794123); fixed `[29]` Wang 2023 wrong title & pages (*APOBEC mutagenesis is a common process in normal human small intestine*, *Nat. Genet.* **55**, 246–254); replaced Holm 1979 (`[39]`) JSTOR pseudo-DOI with `https://www.jstor.org/stable/4615733`; restored Cameron & Miller 2015 (`[37]` CR1), Schuirmann 1987 (`[38]` TOST), Alexandrov 2013 (`[3]`), Hoopes 2016 (`[25]`), and Deming & Stephan 1940 (`[10]` IPF); fixed in-text misplacements (`[1–3]`, `[2]`, `[21]` vs `[22]`, `[28]` on `YTCN/RTCN`, §4.6 bracketed pointers); and verified directly in `P3E` manifests that *mph1Δ* clones come from Puzon 2026 (`pnas.2609794123.sd03.xlsx`) and `AID*/A3G*` clones come from Taylor 2013 (`elife-00534-supp1-v1.xlsx`). Ready for **Claude Opus Stage `M6.5`** PDF compilation.
- [ ] **M6.5 — Single-PDF Typesetting, Rendering & Visual Layout Audit (Claude Opus)**
  - Any M6 citation/wording fixes folded into the converged manuscript source first (plus scrubbing residual `DEV`/`VAL_DEV`/`VAULT_FINAL` labels on `plot_fig2..5.py`).
  - Deterministic build script (`scripts/build_manuscript_pdf.py` or `.typ`/`.tex`) compiles converged text + equations + tables + `Extended Data Note 1` + references + embedded main & Extended Data figures into one single PDF (`manuscript/weft_repair_manuscript.pdf`).
  - Claude Opus enforces §2.2 single-typeface typography (plain Roman + italic, sparing monospace, zero bold-for-emphasis in body prose) and visually audits every rendered page (zero clipped figures/legends, legible math, clean page breaks, page-height limits respected).
- [ ] **M7 — O.J.R. Deep Read, Sign-Off & Asset Release**
  - Final package assembled:
    - [ ] Final Main Figures + `Extended Data Figs. 1–3` (`edfig1_pancancer_atlas`, `edfig2_exploratory_ko`, `edfig3_governance`) (`PNG` + `PDF`/`SVG`, with baked-in for-dummies legends in axis-label font size)
    - [ ] Single Typeset Manuscript PDF (`M6.5`) + source (`Markdown`/`TeX`/`Typst`) with brief Methods §4.1 lead-in + full `Extended Data Note 1`
    - [ ] Tool / Data / Database Packaging (`rust/` `weft` CLI + `weft-repair` Python package + frozen archives)
    - [ ] Resource Website *(N/A — skipped by default per `MANUSCRIPT_PROTOCOL.md` §3)*
  - O.J.R. completes full read & approval → Zenodo DOI minted → Assets released!
