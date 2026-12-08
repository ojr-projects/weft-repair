# M5 Editorial & Visual Review (`review_m5_opus.md`)

**Reviewer:** Claude Opus (Visual Master / Mode C partner), stage M5 per `docs/MANUSCRIPT_PROTOCOL.md`
**Audited:** `manuscript/draft.md` at `445b1d3`, `manuscript/review_m4_neon.md`, `manuscript/FIGURE_SPEC.md`, and figure scripts and renders. Numbers were spot-checked against the result JSONs named below.
**Not read in full:** `manuscript/outline.md` (headings only), `LAB_NOTEBOOK.md`, and the individual pre-registration documents. Recalled literature points are marked *(inference)*.
**Verifiers re-run at `445b1d3` (read-only):**

| Verifier | Result |
|---|---|
| `verify_vault_final_parity.py` | 57/57 |
| `verify_audit1_pass2_parity.py` | 105/105 |
| `verify_phase3_parity.py` | 179/179 |
| `verify_polbar_archive_parity.py` | 85/85 |

The total is 426 PASS, which matches §4.7. I did not re-run the Rust tests.

## Verdict

The draft reads as one paper now, and M4's enclosure work landed: audit codes stay inside §4.1. The science holds up.

Five steers are `[BLOCKING]`:
- One is a correctness carry-over from the WEFT v1 audit that also affected my Fig. 1. That figure is now fixed.
- Four are claim-discipline points, where a sentence says more than its test supports.

The main `[WORDING]` theme is interpretation. RC-even and RC-odd are symmetry classes, not mechanisms. The draft treats them as an "exact physical dichotomy", while the data support "strand-symmetric vs strand-polar, with mechanism localised only where the contrast design localises it."

Steers are ordered by impact. Anything not listed was judged fine or too minor to raise.

---

## A. `[BLOCKING]` steers

**M5-S1 `[BLOCKING]` — The stem titration uses the series that WEFT v1 audit steer 8 replaced (§2.1, §4.2, Fig. 1d/f).**

What steer 8 found (`../WEFT/docs/interim_audit.md`, steer 8 and the seventh pass, "Simple code and protocol items"):
- The APOBEC hairpin loop is −2..0, with the C at its 3′ end.
- The closing pair is (−3,+1); (−4,+2) is the *second* pair.
- The a2 `loop3_stem` count used by the draft and the old Fig. 1d therefore starts one pair late.

The corrected series is in `second_pass_closure.json`. I have now vendored it byte-identical to `weft_v1_discovery/results/second_pass_closure/` (sha256 `eb0b85b6…`).

| Series | Old (a2) | Corrected (closure) |
|---|---|---|
| PCAWG val SBS2, ≥5 pairs | 3.80× | 4.23× |
| PCAWG val SBS13, ≥5 pairs | 3.96× | 4.04× |
| nonPCAWG SBS2, ≥5 pairs | 3.34× | 4.13× |
| nonPCAWG SBS13, ≥5 pairs | 3.06× | 3.57× |
| One closing pair alone | 1.26× (an effect) | 0.98–1.00× (none) |
| SBS5 control, ≥5 pairs | — | 1.17× [0.98, 1.39] |

The two series differ in meaning at the first step: on the corrected count, a single closing pair has no effect.

Fixes:
- **§2.1:** replace the numbers. Delete the parenthetical "noting that in a 3-nt unpaired loop … rather than isolating an independent three-body apex term" and say plainly that stem length counts from the closing pair (−3,+1).
- **§4.2:** "count contiguous Watson–Crick base pairing extending outward from (−4,+2) (`loop3_stem` …, matching Fig. 1d)" should now read "outward from the closing pair (−3,+1) (`second_pass_closure.json`, `loop3_from_m3_p1`)".
- **Order-3 triples:** keep "12/12 pure order-3 triples replicated" as a count only. Steer 8 showed that the flagship APOBEC triple is two adjacent stem pairs, so it must not be read as a three-body effect.
- **Figure (done):**
  - Fig. 1d is replotted.
  - The Fig. 1f cartoon now shows loop −2..0, closing pair (−3,+1), and the C at the 3′ end.
  - The "3-way (−4,−3,+2)" evidence bullet is removed.
  - FIGURE_SPEC discrepancy 6 is marked superseded; my pass-1 note there was wrong.
- **Non-manuscript docs:** `weft_v1_discovery/README.md` and `A2_MECHANISTIC_RESULTS.md` still quote 3.80× and the three-way framing (discrepancy 19). Neon should decide whether to annotate them.

**M5-S2 `[BLOCKING]` — The "strictly linear, non-hairpin DNA" rung mixes two analyses (§2.1).**

The draft's "stem3 = 0 & stem4 = 0" class is the a2 definition. It can still be paired at the closing pair (−3,+1), so "strictly linear" is not true. Its TCA rung (G² 123.7 / 147.8) is also the a2 run at P ≥ 0.70. The WEFT v1 seventh-pass audit flagged exactly this mix.

The like-for-like ladder from `second_pass_closure.json` (P ≥ 0.95, 49 hyper-APOBEC tumours, nonPCAWG):

| Rung | (+2,+3) G² | p_adj |
|---|---|---|
| All sites | 1010.0 | — |
| Hairpins removed | 458.6 | — |
| Hairpin-free TCA | 161.9 | 1.4×10⁻¹⁰ |

The WEFT audit gives r = 0.83 for the TCA rung against the full pattern. The conclusion survives: (+2,+3) is the top pair at every rung.

Fixes:
- Quote the closure ladder.
- Relabel the a2 comparison "no stem pair at (−4,+2)", not "strictly linear".
- r = 0.947 can stay, described as "no-(−4,+2)-stem vs stem ≥ 2".

Fig. 1e is relabelled accordingly and carries the closure ladder in its legend (done).

**M5-S3 `[BLOCKING]` — PolBar counts and their unit (abstract, §2.2, Discussion, FIGURE_SPEC §1 brief).**

Per `vault_final_audit3_results.json`:
- **H1a:** 6/7 *arms* over 6 signatures. SBS7a is two arms (p23, m32), so 5 of 6 signatures pass; SBS40 fails.
- **H1c:** 5/5 *arms* over 3 trinucleotide contexts. SBS17b CTT>G appears at two purity cuts, and SBS7a TCC>T appears at p23 and m32.

The draft says "6/7 major cancer signature classes" and "5/5 single-trinucleotide contexts" while listing three contexts.

The abstract also says "RC-odd structure generalizes across 6/7". That is not what H1a tests: H1a is ΔLL(M3 vs M2), the whole 9-df interaction (RC-even + RC-odd). Only PolBar-H2 (γ_te onto the RC-odd template) is RC-odd-specific.

Fix:
- Use "(+2,+3)/(−3,−2) interaction replicated in 6/7 arms (5/6 signatures)".
- Reserve "RC-odd" for H2 and the decomposition.

Fig. 2's title and opening legend made the same slip and are fixed: "The (+2,+3) flank interaction generalises…".

**M5-S4 `[BLOCKING]` — The POG570 replication-strand result is post-unblinding; label it as such wherever it leaves §2.3.**

- **What the text gets right:** §2.3 and Table 2 handle v1 and v2 honestly.
- **What is missing:** the abstract's "|Δγ| < 0.30 across four OK-Seq lineages despite 1.44×–1.95× lagging-strand excess" and Discussion point (2) rest on the v2_strandfix rerun with no qualifier. The pre-registered, as-first-executed result was a FAIL.
- **Sourcing problem:** the numbers do not mean what the sentence says.
  - 1.437 (PCAWG VAL_DEV) to 1.952 (POG570 pooled constitutive) is a *cross-cohort* range.
  - The four lineages individually are 1.553–1.624×, from `rfd_per_lineage` in the v2 JSON.
  - Pooled exceeding every lineage is plausible: the constitutive class keeps only regions where the lineages agree *(inference)*.
- **Fix:**
  - In the abstract, cite the pre-registered cohorts: |Δγ| < 0.30 in PCAWG DEV, VAL_DEV and nonPCAWG, at 1.44–1.54× lagging excess.
  - Mention POG570 only with "after a post-unblinding strand-indexing fix".
  - In §2.3, say "1.55–1.62× in each of four OK-Seq lineages".

**M5-S5 `[BLOCKING]` — Disclose that the anti-mixture rule was tightened between VAL_DEV and VAULT_FINAL, and what it gives on PCAWG (§2.2 or §4.4).**

`polbar/PRE_MERGE_DETAILS.md` (≈ line 68) records three changes, all pre-registered before the unseal:
- PolBar-H1b moved from 4 arms under the base rule to 3 claim arms. SBS7a m32 was demoted to diagnostic after it failed on VAL_DEV at 0.709.
- A floor of M ≥ 7, K_eff ≥ 3.0 was added.
- The pass rule became `R_proj_ci_lo > max_expected_R_proj`.

Under the locked rule, PCAWG passes **2/3 (DEV)** and **1/3 (VAL_DEV)**; only nonPCAWG passes 3/3.

The draft reports only the 3/3 and mentions the m32 demotion as a caveat. This is legitimate procedure: the rule was locked before VAULT and the floors fail on power, not on effect. But the paper sells itself on anti-sandbagging, and a reader who finds this in the repository will read the omission as selective.

Fix: add one sentence plus the DEV/VAL_DEV pass counts under the locked rule.

---

## B. `[WORDING]` steers (high impact)

**M5-S6 `[WORDING]` — Symmetry is not mechanism (title, abstract, §2.3, Discussion).**

What the decomposition shows is that a context effect is strand-symmetric (RC-even) or strand-polar (RC-odd). Mechanism is localised only where the *contrast design* localises it:
- **RC-even → duplex:** directly supported only where the fixed 3-df ΔG/Roll/Twist subspace captures the signal (Mech-H4a, (−5,−4)). Mech-H4b (−5,−3) shows RC-even dominance, not physics.
- **RC-odd → post-lesion:** supported where two outcomes of *the same lesion* are contrasted (APOBEC-H1a, Yeast-E1b/E1e). The deaminase acts on polar ssDNA too, so RC-odd alone does not mean "post-lesion" *(inference; standard APOBEC3 substrate biology)*.
- **Germline VCN-H5:** the lesions behind germline C>G vs C>T are unknown, so Discussion (3), "directional post-lesion polymerase selection operates broadly … in the human germline", overreaches.

Suggested phrasing:
- Discussion (3): "a strand-polar (+2,+3) difference between transversions and transitions that is consistent with, but does not by itself establish, post-lesion polymerase choice".
- "Exact physical dichotomy" → "an exact symmetry split that lines up with duplex energetics upstream and with outcome choice downstream".
- Title, for example: *Strand-symmetric and strand-polar sequence context separate DNA duplex energetics from mutation-outcome choice across tumours, germline and yeast.*

**M5-S7 `[WORDING]` — SBS17b proves non-mixing, not mechanism (§2.2 item 1, M4 §2.3).**

"demonstrates that directional downstream (+2,+3) epistasis is a general repair/polymerase property" should read "shows the (+2,+3) interaction is not a signature-mixing artefact outside APOBEC as well". One non-APOBEC signature makes "general" a stretch, and the anti-mixture test says nothing about which enzyme acts.

**M5-S8 `[WORDING]` — Abstract length and typography.**

- **Length:** the abstract is about 330 words of near-continuous statistics. Nature allows about 150–200 *(inference)*.
- **Cut:**
  - orthogonality 6.9e-16;
  - all p-values except at most one;
  - the cohort roll-call in parentheses.
- **Keep:** the three claims (reach, non-mixing, symmetry split) plus the yeast transfer.
- **Typography:** throughout the draft, nearly every number, cohort and signature is in code font. For a Nature-style read, keep code font only for file paths and script names in Methods. Remove it from all prose, tables and the title.

**M5-S9 `[WORDING]` — Correct the P3-D framing (§4.1 item 1).**

The draft says P3-D and P3-F "remained unexecuted after Phase 3 prioritization triage in `docs/PHASE3_DATA_HUNT_AND_TRIAGE.md`". That document actually:
- ranks P3-D at 9.5/10 ("Wildcard Killer Proof");
- puts P3-D in the recommended execution order;
- lists P3-F as Tier 3.

No document says why either was dropped (FIGURE_SPEC discrepancy 20). Fix: state that they were not run, give the real reason (O.J.R. to supply), and do not attribute the decision to the triage.

**M5-S10 `[WORDING]` — Unresolvable sibling-repo paths in §4.1.**

`../WEFT/docs/interim_audit.md`, `../weft-hillclimb/TRIAGE.md` and `IDEATION_INTAKE_…` cannot be reached by a reader. Either vendor them under `docs/provenance/` (ED Fig. 1 also reads them; discrepancy 18), or cite the archived release DOI at M7.

**M5-S11 `[WORDING]` — Normal-tissue strength in the abstract.**

"operates in pre-neoplastic human epithelium" rests on three cohorts, none of them clean:
- Wang: 3/4, with APOBEC-H1b failing.
- Lawson: passes on t₉, but the exact sign-flip gives p = 0.064.
- Moore: not independent.

Fix: "is detectable in normal human epithelium".

**M5-S12 `[WORDING]` — Small correctness points.**

- **§2.3:** "three independent autosomes of the same individuals" contradicts itself. Use "three disjoint autosomes from the same individuals".
- **§2.1:** "244/244 cannot be represented by position-independent order-1 models" is true by construction. Say so ("by construction"), as the Fig. 1c legend does, so it doesn't read as a finding.
- **§4.1:** ref [34] (Dwork et al., reusable holdout) is cited for "Freedman's paradox". Freedman's paradox is Freedman 1983 (*Am. Stat.*) *(inference)*. Either re-cite it or rename the concept "adaptive data analysis". M6 will check this independently.
- **§2.4:** introduce *mph1Δ* in one clause (why this background) before quoting its γ.

---

## C. Visual alignment: figure changes made in this pass (pass 5)

| Figure | Change | Why |
|---|---|---|
| Fig. 1d | Stem series counted from closing pair (−3,+1) (closure JSON); SBS5 control from the same run; end labels 4.23/4.04/4.13/3.57× | M5-S1 |
| Fig. 1e | "no stem pair at (−4,+2)" label; legend carries the P ≥ 0.95 like-for-like ladder | M5-S2 |
| Fig. 1f | Hairpin cartoon: loop −2..0, C at 3′ end, closing pair (−3,+1); "3-way" bullet removed | M5-S1 |
| Fig. 1b | Legend notes that the closing pair touches +1, which the scan excludes | M5-S1 |
| Fig. 2 | Title and opening legend: the "(+2,+3) interaction" generalises, not "RC-odd"; H-code prefix note | M5-S3, M4 §1.2 |
| Figs 3–5 | Legends map figure H-codes to the text's Mech-/VCN-/APOBEC-/RFD-/Yeast-/AID- names; Fig. 4a on-plot labels read APOBEC-H1a/H1b | M4 §1.2 |
| Fig. 4b | Strand key moved to the middle right of panel b (O.J.R. request: it read as part of a) | O.J.R. |

All renders were inspected (crops of 1d–f, the Fig. 1 legend, 2-legend, 4a and 4b). There are no clipped or overlapping labels. FIGURE_SPEC §2 has the Design pass 5 bullet, refreshed verbatim legends, and resolution notes on discrepancies 6, 9 and 11.

Discrepancies 9 and 11 are now resolved:
- **9:** 920/911 *is* in `splits/pcawg_v1/pcawg_split_v1_summary.json`. My earlier search missed it.
- **11:** the 426 parity checks are verified (table above).

**Size note, unchanged:** with legends baked in, Fig. 2 is 262 mm and ED Fig. 1 is 260 mm. Both fit once the legend moves into the typeset caption.

## D. Things I checked and found fine

- The VAL_DEV TOST "bounded, not zero" wording.
- APOBEC-H1a magnitudes per cohort.
- The Moore donor shares.
- H2 AUC ranges and the control definition.
- The anti-mixture R_proj values and the 32-draw maxima.
- The deCODE parental split.
- Disambiguation of H2a vs H2b.
- §4.1 enclosure of audit codes.

The shared-cohort disclosure is in the right places.
