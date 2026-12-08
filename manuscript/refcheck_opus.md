# M6 Independent Reference Check — Opus (`refcheck_opus.md`)

**Checker:** Claude Opus, independent of Neon's `refcheck_neon.md` (not read before writing this).
**Target:** `manuscript/draft.md` at `a02123b`: §5 References 1–34, plus every in-text citation marker. Citation contexts were extracted by script; `[32,4,4]` is the `Opp` array, not a citation.

**Method:**
1. **Existence and metadata.** Each DOI was resolved against the Crossref REST API. Each reference without a DOI was found by Crossref bibliographic search and checked for:
   - title,
   - first author,
   - journal,
   - volume, pages and year.
2. **Attribution.** I read each in-text context against what the cited work is. Where I rely on my own knowledge of a paper's content rather than a fetched abstract, the item is marked *(inference)*.
3. **Open-access status** comes from the Unpaywall API, queried with a generic contact address only.
4. **Data provenance** was cross-checked against `docs/PHASE3_DATA_HUNT_AND_TRIAGE.md` and the confirmatory scripts.

**Not done:**
- I did not read full texts.
- One abstract was fetched: Puzon 2026 (Crossref). The Palsson 2025 data link comes from the triage doc only; I did not fetch its Zenodo record.

Tags follow the charter: `[BLOCKING]` = wrong reference or misattribution; `[WORDING]` = metadata or completeness.

---

## 1. Summary

| Status | Refs |
|---|---|
| Verified exactly (DOI resolves, metadata match) | 1, 3, 4, 5, 6, 7, 8, 9, 11, 13, 14, 15, 16, 18, 19, 20, 21, 22, 25, 26, 27, 29, 30, 32, 34 |
| Verified; DOI to add (placeholder `[VERIFY_DOI_IN_M6]`) | 2, 10, 17, 23, 28, 33 |
| No DOI exists (book); keep as is | 12 |
| **Metadata wrong** | **24** (title and pages), **31** (DOI does not resolve) |
| **Cited in the wrong place** | **23** (at the lagging-strand sentence), **10 and 11** (at the PCAWG cohort sentence) |
| **Missing citation** | OK-Seq lineages; lagging-strand APOBEC primary papers |

No reference is fabricated: all 34 exist.

---

## 2. Steers

**R-S1 `[BLOCKING]` — Ref 24 (Wang 2023) has the wrong title and pages.**

The DOI `10.1038/s41588-022-01296-5` resolves to Wang, Y. *et al.* **APOBEC mutagenesis is a common process in normal human small intestine.** *Nat. Genet.* **55**, **246–254** (2023).

The draft has "Somatic mutagenesis in the human small intestine", 47–58. The DOI is right; correct the title and pages.

**R-S2 `[BLOCKING]` — Ref 23 is cited for APOBEC's lagging-strand preference (§2.3: "deaminate single-stranded DNA preferentially on the lagging-strand replication template (Fig. 4b) [11, 23]").**

Ref 23 is Knijnenburg 2009, about permutation p-values and GPD tails. It is correctly used in §2.1 and §4.2 but has nothing to do with replication. Haradhvala [11] is right here. Replace 23 at this sentence with the primary lagging-strand papers, both verified on Crossref:
- Seplyarskiy, V. B. *et al.* APOBEC-induced mutations in human cancers are strongly enriched on the lagging DNA strand during replication. *Genome Res.* **26**, 174–182 (2016). https://doi.org/10.1101/gr.197046.115
- Hoopes, J. I. *et al.* APOBEC3A and APOBEC3B preferentially deaminate the lagging strand template during DNA replication. *Cell Rep.* **14**, 1273–1282 (2016). https://doi.org/10.1016/j.celrep.2016.01.021

**R-S3 `[BLOCKING]` — Two citations at the PCAWG cohort sentence (§2.1: "…PCAWG catalog (1,831 donors, …; Fig. 1a) [2, 10, 11]") do not support it.**
- [10] (Amari, information geometry) is a method reference and belongs at the G² definition in §4.2, where it is already cited.
- [11] (Haradhvala, strand asymmetries) has no bearing on the PCAWG catalogue or the ±15 bp design.

Fix: cite [2] alone here, and [1] if the signature assignments are meant.

**R-S4 `[BLOCKING]` — The OK-Seq lineages are not covered by ref 13 (§4.6 table "POG570 + OK-Seq + RNA [13, 20]"; §2.3 lineage list).**

- **What ref 13 covers:** Petryk 2016 provides OK-Seq for HeLa and GM06990 *(inference)*.
- **Where the data came from:** the POG570 analysis uses IMR90, GM06990, K562 and HeLa_S3 RFD bigWigs (`scripts/p3b_pog570_somatic_confirmatory.py` → `okseq_rfd`). The triage doc sources them from the CL-CHEN-Lab multi-lineage compendium (ENA `PRJEB25180`, GEO `GSE186675`).
- **Fix:** add the compendium paper (verified on Crossref):
  - Liu, Y., Wu, X., d'Aubenton-Carafa, Y., Thermes, C. & Chen, C.-L. OKseqHMM: a genome-wide replication fork directionality analysis toolkit. *Nucleic Acids Res.* **51**, e22 (2023). https://doi.org/10.1093/nar/gkac1239
  - Authors after the first three are *(inference)*; Neon to confirm from the article.
- **Mislabel in the triage doc:** `docs/PHASE3_DATA_HUNT_AND_TRIAGE.md` cites this as "*NAR Genomics & Bioinformatics* 2023". Crossref has it in *Nucleic Acids Research* 51:e22. This is not in the manuscript, but fix it if the doc is released.

**R-S5 `[WORDING]` — Ref 31 (Holm 1979): the DOI `10.2307/4615733` returns 404 at doi.org and is not in Crossref.**

4615733 is a JSTOR stable ID, not a DOI. Replace it with `https://www.jstor.org/stable/4615733`, or drop the link. The bibliographic data (*Scand. J. Stat.* 6, 65–70, 1979) are standard *(inference)*.

**R-S6 `[WORDING]` — Add the verified DOIs for the placeholders.**

| Ref | DOI | Check |
|---|---|---|
| 2 PCAWG Consortium, *Nature* 578, 82–93 (2020) | `10.1038/s41586-020-1969-6` | Crossref: title, volume and pages match; author = the consortium |
| 10 Amari, *IEEE Trans. Inf. Theory* 47, 1701–1711 (2001) | `10.1109/18.930911` | match |
| 17 Palsson *et al.*, *Nature* 639, 700–707 (2025) | `10.1038/s41586-024-08450-5` | match |
| 23 Knijnenburg *et al.*, *Bioinformatics* 25, i161–i168 (2009) | `10.1093/bioinformatics/btp211` | match |
| 28 Puzon *et al.*, *PNAS* 123(31), e2609794123 (2026) | `10.1073/pnas.2609794123` | match; published 28 Jul 2026. Authors: Puzon, Raval, Cordero, Schiefen, Mieczkowski, Roberts, Mertz |
| 33 Schuirmann, *J. Pharmacokinet. Biopharm.* 15, 657–680 (1987) | `10.1007/BF01068419` | match |
| 12 Westfall & Young (Wiley, 1993) | none (book) | Crossref's top hit is a 1993 *Technometrics* review of the book, not the book. Keep as a book citation; adding the ISBN is optional |

**R-S7 `[WORDING]` — Ref 3 is a narrow source for "single-base substitution spectra integrated over trinucleotide contexts [1–3]".**

Chan 2015 is about separating A3A from A3B by YTCA/RTCA tetranucleotide context. It is apt for APOBEC, but it is not the canonical trinucleotide-spectrum reference. Consider adding or substituting Alexandrov, L. B. *et al.* Signatures of mutational processes in human cancer. *Nature* **500**, 415–421 (2013). https://doi.org/10.1038/nature12477 (Crossref-verified). Keep Chan 2015 if the YTCA/RTCA point is wanted elsewhere: it fits the POG570 YTCN/RTCN secondary analysis in §2.3.

**R-S8 `[WORDING]` — Check that the mph1Δ clones are in the Puzon 2026 deposit.**

The Puzon 2026 abstract (Crossref) covers what the draft attributes to it:
- APOBEC3A in yeast;
- UNG-dependent abasic sites;
- TLS bypass;
- DNVs and deletions.

It does not mention *mph1Δ*. The draft's main yeast arm is *mph1Δ* (29 clones), so Neon should confirm that those clones are from this paper's data release and not from an earlier Mertz/Roberts dataset that would need its own citation. For the ung1Δ arm, the triage doc also lists Taylor 2013 and Chan 2012/2013 as sources of `ung1Δ`/`rev1Δ` lists.

**R-S9 `[WORDING]` — Confirm that Taylor 2013 [29] is the source of the "AID*/A3G*" strains.**

The P3-E JSON keys (`BY4741_AIDs_plus_A3Gs`, `AIDs_alone`) fit a hyperactive-AID/A3G yeast panel. I recall Taylor *et al.* 2013 expressing several deaminases in yeast, but I am not certain it included A3G *(inference)*. A one-line check against the data source would settle it.

---

## 3. Attribution checks that passed

These are context-level checks against what each paper is; content recall is *(inference)* except where an abstract was fetched.

| Ref | Context | Verdict |
|---|---|---|
| 1 | nonPCAWG WGS cohort and COSMIC v3 joint extractions | consistent (the nonPCAWG set was distributed with the signature release) *(inference)* |
| 4, 5, 6, 7 | pmsignature order-1; mutation_motif ±2; 7-mer; ERV model | consistent |
| 8, 9 | SantaLucia NN ΔG (10 Watson–Crick parameters); Olson Roll/Twist | consistent |
| 12, 23 (§2.1, §4.2) | Westfall–Young max-T; GPD tail | consistent |
| 14, 15 | APOBEC3A hairpin-loop preference (stem titration) | consistent |
| 16, 18, 19 | 1000G 30×; CEPH three-generation DNMs; HGDP 929 genomes | consistent |
| 17 | deCODE 2025 DNMs and non-crossover (oNCO) annotation | consistent: the triage doc sources the DNM release from this paper's Zenodo record `10.5281/zenodo.14025565` |
| 20 | POG570 | consistent |
| 21 | Petljak REV1-intact / REV1-KO clones | consistent: `scripts/v02_petljak_causal_ko.py` parses Petljak 2022 Supplementary Table 1 |
| 22 | Zou 2021 knockouts (SBS18) | consistent |
| 25, 26, 27, 30 | Lawson bladder, NanoSeq, Moore pan-body, Machado lymphocytes | consistent |
| 28 | Puzon: UNG-dependent abasic sites, TLS bypass | consistent (abstract) |
| 32, 33, 31 | CR1 cluster-robust SEs; TOST; Holm | consistent |
| 34 | "adaptive data analysis" (re-worded after M5) | consistent |

---

## 4. Paywall triage for O.J.R. (only references we rely on for specifics)

Unpaywall open-access status was checked for all DOIs. Closed: refs 10, 20, 25 and 34. Ref 12 is a book; refs 3, 6, 11, 16 and 31 were not checked. Only these two matter:

1. **Pleasance *et al.* 2020, *Nat. Cancer* (POG570) — closed.** The cohort description (metastatic, treatment-exposed, donor-resolved) and data-use terms rest on it. **Worth gathering** to confirm the cohort wording and any required data-access statement.
2. **Lawson *et al.* 2020, *Science* (normal bladder) — closed.** Donor and biopsy counts (10 donors / 17 WGS biopsies) and the APOBEC-in-normal-urothelium framing rest on it. **Worth gathering** to confirm the counts match the source's description.

**Not worth gathering** (standard, low-consequence background):
- Amari 2001 [10]: G² is defined in our own Methods.
- Dwork 2015 [34]: conceptual citation.
- Westfall & Young 1993 [12]: standard method.

---

## 5. Suggested reference-list edits (for Neon to apply)

**Corrections:**
- **Ref 24 → corrected title and pages:** "APOBEC mutagenesis is a common process in normal human small intestine. *Nat. Genet.* **55**, 246–254 (2023)."
- **Ref 31:** replace the DOI with `https://www.jstor.org/stable/4615733`.
- **Refs 2, 10, 17, 23, 28, 33:** fill in the DOIs from R-S6.

**New references:**
- **New A — Seplyarskiy 2016** and **New B — Hoopes 2016:** replace [23] at the §2.3 lagging-strand sentence.
- **New C — Liu *et al.* 2023 NAR:** add alongside [13] wherever the OK-Seq lineages are cited (§2.3, §4.6).
- **Optional New D — Alexandrov 2013:** at "[1–3]" in the Introduction.

**Citation removed:**
- §2.1 "[2, 10, 11]" → "[2]".
