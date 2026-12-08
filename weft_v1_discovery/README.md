# `weft_v1_discovery/` — Stage-0 Somatic Discovery Prologue (Archival Import from `WEFT v1.0.0`)

> **Provenance & Evidence Tier Demarcation:**  
> This directory is a surgical archival import of **Stage 0 (`WEFT v1.0.0`)** from `/home/oliver/code/WEFT`, documenting the exploratory / external-replication somatic discovery scan that motivated our two subsequent pre-registered studies:
> - **Stage 0 (`weft_v1_discovery/`):** Exploratory + external-replication somatic discovery scan (`WEFT v1.0.0`). Hypotheses were *not* FROZEN/pre-registered under `AUDIT 1–4` / `AUDIT 1–3` seals before testing; keep its discovery/external-replication statistics strictly separate from confirmatory statistics.
> - **Stage 1 & Phase 3 (`src/weft_repair/`, `scripts/`, `results/`):** Pre-registered **`WEFT-Repair`** (`27/27` `DEV → VAL_DEV → VAULT_FINAL`, `AUDIT 1–3`, plus Phase 3 `P3A`–`P3E`, `AUDIT 4`).
> - **Stage 2 (`polbar/`):** Pre-registered **`WEFT-PolBar`** (`AUDIT 1–3` VERIFIED: `H1a 6/7`, `H1b 3/3`, `H1c 5/5`, `H2 4/4`, `H4 5/5`). Note non-independence disclosure: both `WEFT-Repair` and `WEFT-PolBar` draw from shared `PCAWG` and `nonPCAWG` WGS cohorts (`splits/` vs `polbar/PRE_MERGE_DETAILS.md`).

---

## 1. Absorbed Scope

1. **Null Calibration (`scripts/e6_null_screen_audit.py`, `results/e6_100null_audit.json`):**
   - Synthetic / local-matched empirical FWER null calibration sweeps (`E6-100 matched_all`, `matched_gc_hard`, `unmatched_gc_oracle_fail`, `UNMASKED matched_all`, plus PCAWG 19-cohort `null_gate` with `fwer_o1=2`, `fwer_o2=1`, `mean_lambda_2=0.9931`, and nonPCAWG 17-cohort WGS nulls with `0/17` order-1 and `0/17` order-2 FWER).
2. **APOBEC3A Hairpin Titration & Original `SBS2 vs SBS13` `(+2,+3)` Discovery (`scripts/a2_mechanistic_doseresponse.py`, `results/a2_mechanistic/`):**
   - `(-4,+2)` 3-nt loop stem-length monotonic dose-response (`L0 -> L5+`: `1.00× -> 3.80×` `PCAWG_val SBS2`, `1.00× -> 3.96×` `PCAWG_val SBS13`, `1.00× -> 3.34×` `nonPCAWG SBS2`, `1.00× -> 3.06×` `nonPCAWG SBS13`), vs flat negative controls (`SBS1`, `SBS5_C`).
   - `(-4,-3,+2)` 3-way stem-ladder dissection (`-3=T` neutral `OR = 1.09` at `stem3=0` -> `OR = 2.23×` `SBS2` / `2.36×` `SBS13` at `stem3 >= 3`).
   - Original hairpin-removed (`stem3=0 & stem4=0`) and single-`TCA` stratified factorial `dd` proof decoupling APOBEC hairpin formation from downstream `(+2,+3)`..`(+6,+7)` `SBS2 vs SBS13` divergence (`r = +0.9467` linear vs hairpin in `nonPCAWG` WGS).
3. **Pan-Cancer WGS Discovery, External `nonPCAWG` Replication & `POLE` Prologue (`scripts/p5_*`, `scripts/a1_*`, `results/p5_pcawg/`, `results/a1_nonpcawg/`):**
   - Locked `PCAWG` 50/50 split (`splits/pcawg_v1/`, `1,831` donors: `920` discovery / `911` held-out validation): `244/275` (`88.7%`) order-2 pairs and `12/12` (`100.0%`) order-3 triples confirmed on unseen donors.
   - Independent `nonPCAWG` WGS replication (`0` donor overlap after excluding `149` overlapping samples): **`252/275` (`91.6%`)** of PCAWG confirmed pairs replicate across shared WGS cohorts (median 16-cell `LOR` correlation `r = 0.9201`), alongside zero-hit negative-control floor `SBS1 vs SBS5_C` (`0/0` hits, `lambda_2 = 0.986` in `nonPCAWG`, `1.00` in `PCAWG`).
   - `nonPCAWG` `hg19` WES `POLE` (`SBS10a` vs `SBS5_C`) stratified `dd` discovery of strict 3'-downstream epistasis across `(+2..+6)` (`5` genome-wide significant pairs while upstream `-6..-2` remains additive) — serving directly as the Stage-0 prologue to pre-registered [`polbar/`](../polbar/).
   - Vendored external-cohort tables (`results/a1_nonpcawg/{wgs_dd,wes_dd,wgs_scan}/`, `28` byte-identical files supporting `Extended Data Fig. 1` Panels a–c): the `11` stratified external WGS pairwise contrast tables + zero-hit `SBS1 vs SBS5_C` control (`wgs_dd/`), `WES_SBS10a_vs_SBS5_C` order-1/order-2/`summary.json` (`wes_dd/`), and the `14` unstratified external WGS `.order2.tsv` tables matched to `p5_confirmed_order2.tsv` (`wgs_scan/`, `n = 232` pairs, `log-log r = 0.908`). `results/p5_pcawg/p5_confirmed_order2.tsv` itself was vendored byte-identical by Opus in design pass 6 (sha256 `652df9dba01259757e91d938298400114080b06ca5b8853d927d870b46ba2af7`). No `10.3-bp` nucleosome or wave files are included.
4. **Rust CLI Benchmarks (`scripts/bench_rust_core.py`, `scripts/verify_rust_parity.py`, `results/rust_cli_benchmarks.json`):**
   - Latency & peak RSS benchmarks for the Rust `weft` binary (`rust/`).

---

## 2. Explicit Exclusions (Not Absorbed from `WEFT v1`)

To maintain strict scientific and software scope for this flagship repository, the following `WEFT v1` components were **deliberately excluded**:
- **ZERO splicing models or benchmarks:** No `MaxEntScan`, `SpliceAI-10k`, `Wong 2018`, `spliceai_torch.py`, `b1_*`, `b2_*`, or `p7_*`.
- **ZERO ML residual-auditing benchmarks:** No `Roulette`, `3->11-mer` skyscraper, `chr18` megabase GC outlier, `a3_*`, or `p6_*` (one historical table row comparing window width vs `Baymer +-4 bp` in `P5_PCAWG_RESULTS.md` is retained as archival Stage-0 somatic context only).
- **ZERO `10.3-bp` nucleosome rotational phasing:** `rotational_nucleosome_screen.py`, `WEFT v1 Fig. 4d`, and `Test 3` of `a2_mechanistic_doseresponse.py` (`fit_nucleosome_wave`, JSON keys `nucleosome_waves`/`wave_corrs`, and Markdown Section 3 of `A2_MECHANISTIC_RESULTS.md`) were excised on import; **`10.3-bp` nucleosome phasing is reserved exclusively for `weft-phase`** (historical 2-row mechanistic labels on `SBS17a`/`SBS17b` inside `P5_PCAWG_RESULTS.md` and `A1_NONPCAWG_RESULTS.md` remain archival notes only).
- **ZERO `adventures/`, `explainer/`, `pilot/`, `dd_inputs/*.tsv.gz`, or `paper/` drafts.**

> **Archival Note (Mode C `M5-S1` / `M5-S2`):** `results/second_pass_closure/second_pass_closure.json` (`sha256 eb0b85b6...`) supersedes the earlier `(-4,+2)` stem-count series in `a2_summary.json` (`A2_MECHANISTIC_RESULTS.md`, retained verbatim above as historical `WEFT v1` archival record) by counting contiguous Watson–Crick stem pairs outward from the true closing pair `(-3,+1)` (`loop3_from_m3_p1`) and providing the like-for-like `P >= 0.95` hairpin-removal ladder (`steer10_p95_hyper`).
