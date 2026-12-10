# Mode C — Manuscript Creation & Release Checklist (`MANUSCRIPT_CHECKLIST.md`)

> Synced with [`docs/templates/MANUSCRIPT_CHECKLIST.md`](../docs/templates/MANUSCRIPT_CHECKLIST.md). Governed by [`docs/MANUSCRIPT_PROTOCOL.md`](../docs/MANUSCRIPT_PROTOCOL.md).

---

## Stage Tracker (`M1`–`M7`)

- [x] **M1 — Literature Seed, Narrative Outline & Abstract Figure Briefs (Gemini Neon)**
  - Seed reference papers gathered (`manuscript/references_seed.md`).
  - First-draft narrative outline completed (`manuscript/outline.md`), including explicit placeholder for **Methods §X.1** (procedural AI-hillclimbing & anti-leakage governance lead-in).
  - Abstract figure purposes/messages written (`manuscript/FIGURE_SPEC.md`, Section 1 only — zero chart-type prescriptions), explicitly flagging **inner statistical/numerical mechanism exposure** and auditing verified tables/JSONs for **remaining interesting verified biology** (`Suite-Level Mechanism & Biology Coverage Check`), plus verified inputs for `Extended Data Fig. 1` (Stage-0 pan-cancer atlas), `Extended Data Fig. 2` (exploratory human-cell knockouts: `Petljak 2022` & `Zou 2021`, added 2026-12-10), and `Extended Data Fig. 3` (governance cycle).
- [ ] **M2 / M6.5 Figure Extensions & Visual Polish (Claude Opus)**
  - [x] Main publication composites built & audited (`figures/`), including mandatory **"Shape of the Data" panorama panels** (`Fig. 1b`, `Fig. 2d`, `ED Fig. 1a`) and **inner-mechanism exposure** (`Fig. 2a–c`, `Fig. 3a/c`, `Fig. 4a`, `Fig. 5d–e`).
  - [x] Pass 6 completed (`8a3753a`/`390b168`): built **`Extended Data Fig. 1` (`figures/edfig1_pancancer_atlas.{png,pdf}` via `scripts/plot_edfig1_pancancer_atlas.py`)**, moved governance → `edfig2_governance`, and scrubbed residual `DEV`/`VAL_DEV`/`VAULT_FINAL`/hypothesis prefixes from `Figs 1–5`.
  - [x] *Done by Opus (design pass 7, see `FIGURE_SPEC.md` §2):* Build **`Extended Data Fig. 2` (`figures/edfig2_exploratory_ko.{png,pdf}` via `scripts/plot_edfig2_exploratory_ko.py`)** badged `Exploratory · development-set benchmark`, renumber **`edfig2_governance` → `Extended Data Fig. 3` (`figures/edfig3_governance.{png,pdf}` via `scripts/plot_edfig3_governance.py`)**, and update `FIGURE_SPEC.md` §2 checklists & legends.
  - Rich, slightly for-dummies legend rendered directly below every image in axis-label font size.
  - Figure descriptions + legends delivered in `manuscript/FIGURE_SPEC.md` (Section 2).
- [x] **M3 — Full Manuscript Draft Anchored to Figures (Gemini Neon)**
  - Complete draft (`manuscript/draft.md`) explicitly referencing the constructed figures and verified result artifacts (zero hard-coded stale numbers).
  - **Prose, Tables, Typography & Terminology (`docs/MANUSCRIPT_PROTOCOL.md` §2.2):** Overhauled into linear Minimap2-style prose with explicit **Main Tables 1–2 + Supplementary Tables S1–S5** (never peppering exhaustive matrices into body paragraphs), single body typeface (zero backtick spam even in Methods), zero bold-for-emphasis in body paragraphs, and plain scientific terminology (zero leaked `DEV`/`VAL_DEV`/`VAULT_FINAL`/code tokens in prose or Main Tables).
  - **Methods §X.1 Lead-In included:** concise procedural AI-hillclimbing + antagonistic Fable audit + anti-leakage framing cross-referencing `Extended Data Fig. 3` and pre-empting AI-slop / Goodharting / sandbagging pushback, cleanly separated so core Methods (§4.2–4.7) read like a standard standalone paper.
- [x] **M4 — Independent Big-Picture Sense Check (Independent Neon Review Subagent)**
  - Fresh, clean-context Neon subagent reviewed `manuscript/draft.md` (`manuscript/review_m4_neon.md`), followed by a second fresh §2.1/§2.2 governance & readability audit (`manuscript/review_m5_governance_audit.md`) integrating all §2.2 structural fixes.
- [x] **M5 — Open-Ended Editorial & Visual Back-and-Forth (Claude Fable/Opus ↔ Gemini Neon)**
  - Opus audited sense, meaning, rigor, and visual alignment (`manuscript/review_m5_opus.md`, pass-5/pass-6 figures), re-checked for inner-mechanism exposure and remaining verified biology (`7a359f2`).
  - **Neon Salt-Grain & Scope Filter:** All 12 Opus M5 steers triaged (`manuscript/m5_triage.md`) and adopted cleanly alongside the §2.2 Minimap2 protocol overhaul.
  - Converged prose draft locked prior to Neon M6.
- [ ] **M6 — Dual Independent Reference Verification (Independent Opus Agent + Independent Neon Agent)**
  - [x] Independent Opus reference-check report (`manuscript/refcheck_opus.md`, `52e0d0a`).
  - [ ] Independent Neon reference-check report (`manuscript/refcheck_neon.md`) — *pending go-ahead*.
  - **Paywall Triage List for O.J.R.:**
    - *Important paywalled papers needing O.J.R. gathering (core methods, numbers, or claims relied upon):* `<Pending Neon M6 merge — Opus flagged Pleasance 2020 & Lawson 2020>`
    - *Unaccessed paywalled papers explicitly accepted as low-consequence field-obvious citations (e.g., standard intro background):* `<Pending Neon M6 merge>`
- [ ] **M6.5 — Single-PDF Typesetting, Rendering & Visual Layout Audit (Claude Opus)**
  - Any M6 citation/wording fixes folded into the converged manuscript source first (plus scrubbing residual `DEV`/`VAL_DEV`/`VAULT_FINAL` labels on `plot_fig2..5.py`).
  - Deterministic build script (`scripts/build_manuscript_pdf.py` or `.typ`/`.tex`) compiles converged text + equations + tables + references + embedded main & Extended Data figures into one single PDF (`manuscript/weft_repair_manuscript.pdf`).
  - Claude Opus enforces §2.2 single-typeface typography (plain Roman + italic, sparing monospace, zero bold-for-emphasis in body prose) and visually audits every rendered page (zero clipped figures/legends, legible math, clean page breaks, page-height limits respected).
- [ ] **M7 — O.J.R. Deep Read, Sign-Off & Asset Release**
  - Final package assembled:
    - [ ] Final Main Figures + `Extended Data Figs. 1–3` (`edfig1_pancancer_atlas`, `edfig2_exploratory_ko`, `edfig3_governance`) (`PNG` + `PDF`/`SVG`, with baked-in for-dummies legends in axis-label font size)
    - [ ] Single Typeset Manuscript PDF (`M6.5`) + source (`Markdown`/`TeX`/`Typst`) with Methods §4.1 procedural governance lead-in
    - [ ] Tool / Data / Database Packaging (`rust/` `weft` CLI + `weft-repair` Python package + frozen archives)
    - [ ] Resource Website *(N/A — skipped by default per `MANUSCRIPT_PROTOCOL.md` §3)*
  - O.J.R. completes full read & approval → Zenodo DOI minted → Assets released!
