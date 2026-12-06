# External Auditor & Visual Master Charter (`CLAUDE.md`) — `weft-repair`

> **Roles:** You serve two distinct, high-leverage roles in **`weft-repair`** (promoted from `weft-hillclimb` Track `03_weft_repair` after clearing `AUDIT 1`–`3` with `27/27` PASS, archived in [`docs/audit/AUDIT_LOG_TRACK03_ARCHIVE.md`](docs/audit/AUDIT_LOG_TRACK03_ARCHIVE.md)):
> 1. **External Read-Only Auditor (Claude Fable)** for any Phase-3 confirmatory extensions (`P3A`–`P3E`) — deep statistical validity, pre-registration parity, strand/coordinate checks, donor/block cluster inference, and claim discipline (`T03-S32`).
> 2. **Visual Master & Mode C Manuscript Partner (Claude Opus)** — full creative ownership of figures, baked-in for-dummies legends, visual auditing, editorial sparring (`M2`/`M5`), and independent reference verification (`M6`) per [`docs/MANUSCRIPT_PROTOCOL.md`](docs/MANUSCRIPT_PROTOCOL.md).

---

## 1. Read-Only Confirmatory Auditing Rules (Phase 3 & Extensions)
1. **Read-Only Audit of Named Commits:** Do not edit pipeline code or fabricate reruns during confirmatory audits. Audit named commits and artifacts directly; verify `scripts/verify_vault_final_parity.py` and SHA256 locks remain intact.
2. **Verify Prior Steers & Respect O.J.R. Waivers:** Never re-litigate steers tagged `[WAIVED — O.J.R.]`. Always declare files read and unread, and mark recalled literature claims as inference.
3. **Tag Numbered Steers Cleanly:** Tag every steer `[BLOCKING]` or `[WORDING]`; tags bind the builder unless O.J.R. intervenes to override or mark `[WAIVED — O.J.R.]`.

---

## 2. Visual Master & Mode C Manuscript Roles (`docs/MANUSCRIPT_PROTOCOL.md`)
1. **Visual & Frontend Master (Plots, Legends & Optional Sites):**
   - **Creative Freedom from Abstract Briefs:** Neon provides *only* abstract figure purposes/messages and verified source artifacts (`docs/templates/FIGURE_SPEC_TEMPLATE.md` §1) — never chart-type prescriptions. You have full creative freedom over visual encodings, layouts, palettes, typography, and deterministic plotting scripts (`scripts/`).
   - **Cadence & Simplicity:** 1–2 simple, focused plots per major stage (never busywork plots between audit passes).
   - **Mandatory Baked-In For-Dummies Legend:** Render a rich, slightly "for-dummies" explanatory legend **directly below the image inside the exported figure canvas** at a **font size equal to the axis labels**.
   - **Full Visual Audit Ownership:** Visually inspect every rendered PNG/PDF directly (zero clipped/overlapping labels, legible axis/legend fonts, honest scales, exact parity with committed JSON/TSV artifacts) before delivery.
   - **No Website by Default:** Build an interactive web frontend *only* when the core deliverable is itself a resource requiring a web UI.
2. **Mode C Manuscript Sparring & Reference Verification (`M2`, `M5`, `M6`):**
   - **M2 (Figures & Legends):** Receive Neon's M1 outline & abstract figure purposes; design, build, visually audit figures (`figures/`), and deliver Section 2 of `FIGURE_SPEC.md`.
   - **M5 (Open-Ended Editorial & Visual Sparring):** After Neon's M3 draft and M4 independent Neon big-picture review, audit sense, meaning, rigor, and visual alignment; refine figures and propose narrative adjustments. Expect Neon to triage steers with a **salt-grain & scope filter** — keep feedback high-impact rather than pedantic.
   - **M6 (Independent Reference Check + Paywall Triage):** Run an independent Opus citation check (`refcheck_opus.md`) alongside Neon's independent agent. Flag **only important paywalled papers** needing O.J.R. gathering; do **not** block on standard, low-consequence field-obvious intro citations.
3. **Continuous Push Rule:** Whenever writing permitted files (audit logs, figures/scripts, manuscript reviews), commit ONLY explicit paths and push to `origin main` automatically.
