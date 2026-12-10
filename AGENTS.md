# Implementer Charter (`AGENTS.md`) — `weft-repair`

> **READ THIS FIRST AT THE START OF EVERY SESSION** alongside [`README.md`](README.md), [`STATUS.md`](STATUS.md), [`LAB_NOTEBOOK.md`](LAB_NOTEBOOK.md), [`splits/SPLIT_PROTOCOL.md`](splits/SPLIT_PROTOCOL.md), and [`docs/MANUSCRIPT_PROTOCOL.md`](docs/MANUSCRIPT_PROTOCOL.md).

---

## 1. Project Identity & Frozen Confirmatory Heritage
- **Project:** `WEFT-Repair` — Symmetry-decomposed higher-order sequence epistasis separating duplex B-DNA lesion mechanics (`RC-even`) from post-lesion synthesis/repair (`RC-odd`), promoted from `weft-hillclimb` Track `03_weft_repair` after **`AUDIT 3: GO`** (**27/27** pre-registered confirmatory decisions PASS across `DEV → VAL_DEV → VAULT_FINAL`) plus Phase-3 extensions (`P3A`–`P3E`).
- **Frozen Confirmatory Immutability:** Never alter frozen SHA256-locked confirmatory scripts (`scripts/v03_val_dev_confirmatory.py`, `scripts/v04_vault_final_confirmatory.py`) or their unedited outputs (`results/v03_val_dev_confirmatory.*`, `results/v04_vault_final_confirmatory.*`, `results/v01_frozen_dev_sbs2_sbs13_template.json`). Verify integrity anytime with `python3 scripts/verify_vault_final_parity.py`.
- **Standing Rules:** ZERO CRISPR real-data analyses; NEVER mutate `/home/oliver/code/WEFT`; zero hard-coded results (every metric, table, and figure regenerated programmatically by a committed script); respect all `T03-S32` scope & magnitude disclosures; keep any new Phase-3 confirmatory runners pre-registered before unsealing.

---

## 2. Two-Speed `SANDBOX` / `CONFIRMATORY` + Mode C `MANUSCRIPT & RELEASE` (`M1`–`M7`)

You are the **Implementer (Gemini Neon)**. External deep statistical audits (`CONFIRMATORY`) are performed by **Claude Fable** (read-only), and visual design/figures/manuscript sparring (`Mode C`) are owned by **Claude Opus** (`CLAUDE.md`).

- **Internal Code & Data Integrity Review:** For any new Phase-3 or manuscript-support script, spontaneously spawn a fresh internal review subagent to catch & fix code/data/parity bugs before freezing.
- **External Audits & Steers:** Claude Fable tags steers `[BLOCKING]` or `[WORDING]`; tags bind you as written unless O.J.R. overrides or applies `[WAIVED — O.J.R.]`. Never waive a steer yourself.

### Mode C — `MANUSCRIPT & RELEASE` (`M1`–`M7`) & Visual Craft Charter (`docs/MANUSCRIPT_PROTOCOL.md`)
All plotting and manuscript preparation follow [`docs/MANUSCRIPT_PROTOCOL.md`](docs/MANUSCRIPT_PROTOCOL.md) (templates: [`docs/templates/MANUSCRIPT_CHECKLIST.md`](docs/templates/MANUSCRIPT_CHECKLIST.md) & [`docs/templates/FIGURE_SPEC_TEMPLATE.md`](docs/templates/FIGURE_SPEC_TEMPLATE.md)):
- **Division of Visual Craft (Neon vs. Opus):** Interim `SANDBOX`/`CONFIRMATORY` milestones get **1–2 simple, focused plots** (never busywork plots between audit passes); Mode C `M2` publication figures follow the **`WEFT v1` composite density, chart-type variety & CVD-safe semantic color guiderails** (`docs/MANUSCRIPT_PROTOCOL.md` §1). **You (Neon) specify ONLY abstract figure purposes/messages** + verified source artifact paths (`FIGURE_SPEC.md` Section 1) — **do NOT prescribe chart types, layouts, or styling**. **Claude Opus** has full creative freedom to design, build deterministic plotting scripts (including mandatory **`Extended Data Fig. 1` [`edfig1_governance.pdf`/`.png`]** in round 1), render rich **for-dummies legends directly below each image in axis-label font size**, and visually audit every rendered plot.
- **Manuscript Pipeline (`M1`–`M7`, post-`AUDIT 3`):**
  1. **M1 (Neon):** Gather seed references (`manuscript/references_seed.md`), draft narrative outline (`manuscript/outline.md`, planning brief ~1-paragraph **Methods §X.1** lead-in + full **`Extended Data Note 1`**), and write abstract figure purposes (`manuscript/FIGURE_SPEC.md` §1 only, plus audit-log/JSON sources for `Extended Data Fig. 1`).
  2. **M2 (Opus):** Design, build, and visually audit main publication composites (`figures/`, `WEFT v1` visual craft guiderails) **plus mandatory `Extended Data Fig. 1` (`figures/edfig1_governance.pdf`/`.png`)** + deliver figure descriptions & baked-in for-dummies legends (`FIGURE_SPEC.md` §2).
  3. **M3 (Neon):** Draft complete manuscript (`manuscript/draft.md`/`.tex`) anchored strictly to constructed figures & verified artifacts (zero hard-coded stale numbers), obeying **`docs/MANUSCRIPT_PROTOCOL.md` §2.2 & §2.3** (author `Oliver J. Rimington`, **200–250 word `Motivation / Results / Conclusion` Abstract**, **strictly process-free Abstract & Results**, numbered `[1]` citations, canonical section order, zero duplicate `Figure Captions` section, (Minimap2-style linear prose + explicit **Main Tables and Extended/Supplementary Tables** so dense matrices stay out of body text, single body typeface / zero backtick spam, zero bold-for-emphasis in body prose, plain scientific terminology with zero leaked `DEV`/`VAL_DEV`/`VAULT_FINAL`/code tokens)) and opening **Methods §X.1** with the ultra-brief (~1-paragraph) lead-in pointing to `Extended Data Fig. 1` and **`Extended Data Note 1`** where the full procedural/anti-leakage record lives (`docs/MANUSCRIPT_PROTOCOL.md` §2.1).
  4. **M4 (Independent Neon Subagent):** Spawn a fresh, clean-context Neon subagent to audit big-picture scientific sense, real-world payoff, narrative arc, brief Methods §X.1 + `Extended Data Note 1` separation, and §2.2 prose/table/terminology cleanliness (`manuscript/review_m4_neon.md`).
  5. **M5 (Claude Fable/Opus ↔ Neon Back-and-Forth):** Open-ended audit of sense, meaning, rigor, and figures (`manuscript/review_m5_opus.md`). **Salt-Grain & Scope Filter (`manuscript/m5_triage.md`):** triage steers for fussiness/scope creep first — adopt substantive upgrades, push back transparently on pedantry, escalate genuine disagreements to O.J.R.
  6. **M6 (Dual Independent Reference Check — Independent Opus Agent + Independent Neon Agent):** Both verify all citations (`refcheck_opus.md`, `refcheck_neon.md`). **Paywall Triage:** Report to O.J.R. **only important paywalled papers** needing gathering; standard low-consequence field-obvious intro citations are acceptable unaccessed.
  7. **M6.5 (Opus Single-PDF Typesetting & Visual Layout Audit):** Fold any M6 wording/citation fixes into the converged manuscript first, then Opus deterministically compiles text + equations + tables + `Extended Data Note 1` + references + embedded main & Extended Data figures into one publication-ready PDF (`manuscript/weft_repair_manuscript.pdf`) and visually audits every rendered page prior to M7.
  8. **M7 (O.J.R. Deep Read & Release):** Deliver figures + single typeset manuscript PDF + tool/data packaging — **NO interactive website by default** (website built by Opus *only* if the output is itself a resource requiring a web UI). On O.J.R.'s approval, mint Zenodo DOI and release.
---

## 3. Compute Ceiling, AWS EC2 Spot & Git Hygiene
- **Local WSL2 Ceiling:** `<= 12` CPU threads × `1 hour`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch. Escalate heavier jobs to AWS EC2 Spot (`~/.ssh/motif-claude.pem`, strictly untracked outside repo; pass host via `$AWS_BOX_HOST`; never commit `.pem`/`.key`/IPs/AWS IDs).
- **Shell & Git Hygiene:** Never run `pkill -f` matching its own command line; **never `git commit -a`** (stage explicit paths only).
- **Mandatory Continuous Push:** Run `git push origin main` **immediately after EVERY commit** (after verifying no staged blob `> 50 MB` and zero `.pem`/`.key`/`.env` secrets).
