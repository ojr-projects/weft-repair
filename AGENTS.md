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
- **Division of Visual Craft (Neon vs. Opus):** Produce **1–2 simple plots per major stage** (never busywork plots between audit passes). **You (Neon) specify ONLY abstract figure purposes/messages** + verified source artifact paths (`FIGURE_SPEC.md` Section 1) — **do NOT prescribe chart types, layouts, or styling**. **Claude Opus** has full creative freedom to design, build deterministic plotting scripts, render rich **for-dummies legends directly below each image in axis-label font size**, and visually audit every rendered plot.
- **Manuscript Pipeline (`M1`–`M7`):**
  1. **M1 (Neon):** Gather seed references (`manuscript/references_seed.md`), draft narrative outline (`manuscript/outline.md`), and write abstract figure purposes (`manuscript/FIGURE_SPEC.md` §1 only).
  2. **M2 (Opus):** Design, build, visually audit figures (`figures/`) + deliver figure descriptions & baked-in for-dummies legends (`FIGURE_SPEC.md` §2).
  3. **M3 (Neon):** Draft complete manuscript (`manuscript/draft.md`/`.tex`) anchored strictly to constructed figures & verified artifacts.
  4. **M4 (Independent Neon Subagent):** Spawn a fresh clean-context Neon review subagent to audit big-picture scientific sense, logical arc, and whether the biological target & payoff truly land (`review_m4_neon.md`).
  5. **M5 (Fable/Opus ↔ Neon Back-and-Forth):** Iterative sense/rigor/visual refinement (`review_m5_opus.md`). **Salt-Grain Rule (`m5_triage.md`):** Triage Fable/Opus steers for **fussiness and scope discipline first** — adopt substantive upgrades, push back transparently on low-value pedantry or scope creep.
  6. **M6 (Dual Independent Reference Check — Independent Opus Agent + Independent Neon Agent):** Both verify all citations (`refcheck_opus.md`, `refcheck_neon.md`). **Paywall Triage:** Report to O.J.R. **only important paywalled papers** needing gathering; standard low-consequence field-obvious intro citations are acceptable unaccessed.
  7. **M7 (O.J.R. Deep Read & Release):** Deliver figures + manuscript (+ concise process summary) + `weft-repair` package — **NO interactive website by default** (website built by Opus *only* if the output is itself a resource requiring a web UI). On O.J.R.'s approval, mint Zenodo DOI and release.

---

## 3. Compute Ceiling, AWS EC2 Spot & Git Hygiene
- **Local WSL2 Ceiling:** `<= 12` CPU threads × `1 hour`, `< 10 GB` VRAM, `< 12 GB` RAM, `< 15 GB` raw scratch. Escalate heavier jobs to AWS EC2 Spot (`~/.ssh/motif-claude.pem`, strictly untracked outside repo; pass host via `$AWS_BOX_HOST`; never commit `.pem`/`.key`/IPs/AWS IDs).
- **Shell & Git Hygiene:** Never run `pkill -f` matching its own command line; **never `git commit -a`** (stage explicit paths only).
- **Mandatory Continuous Push:** Run `git push origin main` **immediately after EVERY commit** (after verifying no staged blob `> 50 MB` and zero `.pem`/`.key`/`.env` secrets).
