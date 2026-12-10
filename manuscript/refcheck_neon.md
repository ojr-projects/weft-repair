# Stage M6 — Independent Reference Verification Report (Gemini Neon)

## 1. Executive Summary & Counts

Independent verification of all 34 references (`[1]`–`[34]`) in `manuscript/draft.md` against `manuscript/references_seed.md` and live web/DOI/PubMed Central records yielded the following counts:

- **`verified_exact`**: **27** (`[1], [3]–[9], [11], [13]–[16], [18]–[22], [24], [25], [27]–[29], [31]–[34]`)
- **`metadata_or_doi_corrections`**: **7** (`[2]`, `[10]`, `[12]`, `[17]`, `[23]`, `[26]`, `[30]`) — resolving all 6 `[VERIFY_DOI_IN_M6]` placeholders and catching **1 major title + pagination error** on `[26]` (Wang *et al.* 2023)
- **`in_text_attribution_issues`**: **4** (3 citation misplacements/misattributions in Introduction/Results + 1 missing in-text pointer to `[3]` at Results §2.3, alongside 4 sequential numbering slips `[23]`, `[24–25]`, `[29]`, `[34]`)
- **`missing_citations_to_add`**: **3** core methods references (**Cameron & Miller 2015** for CR1 clustered variance and **Schuirmann 1987** for TOST — both present in `references_seed.md` #32–33 but dropped from `draft.md` — plus a canonical IPF reference such as **Deming & Stephan 1940** / **Darroch & Ratcliff 1972**; plus optional Fisher-information/score-test citation in §4.3)

---

## 2. Complete 34-Reference Audit Table

| Ref # | Status | Exact Verified DOI / URL | Issues Found & Required Fix |
|---|---|---|---|
| **[1]** | `VERIFIED_EXACT` | `https://doi.org/10.1038/s41586-020-1943-3` (PMC7054213) | None. Alexandrov, L. B. *et al.* *Nature* **578**, 94–101 (2020) verified exact. |
| **[2]** | `FIX_REQUIRED` (`[VERIFY_DOI_IN_M6]`) | `https://doi.org/10.1038/s41586-020-1969-6` (PMC7025898) | Replace `[VERIFY_DOI_IN_M6]` with `https://doi.org/10.1038/s41586-020-1969-6`. Title, journal, vol. **578**, pp. 82–93 (2020) verified exact. |
| **[3]** | `VERIFIED_EXACT` (metadata) | `https://doi.org/10.1038/ng.3378` (PMC4594173) | Bibliographic metadata exact (Chan *et al.*, *Nat. Genet.* **47**, 1067–1072, 2015). **In-text placement error** (see §3). |
| **[4]** | `VERIFIED_EXACT` | `https://doi.org/10.1371/journal.pgen.1005657` | None. Shiraishi, Y. *et al.* *PLoS Genet.* **11**, e1005657 (2015) verified exact. |
| **[5]** | `VERIFIED_EXACT` | `https://doi.org/10.1534/genetics.116.195677` (PMC5289855) | None. Zhu, Y., Neeman, T. M., Yap, V. B. & Huttley, G. A. *Genetics* **205**, 843–856 (2017) verified exact. |
| **[6]** | `VERIFIED_EXACT` | `https://doi.org/10.1038/ng.3511` (PMC4811712) | None. Aggarwala, V. & Voight, B. F. *Nat. Genet.* **48**, 349–355 (2016) verified exact. |
| **[7]** | `VERIFIED_EXACT` | `https://doi.org/10.1038/s41467-018-05936-5` | None. Carlson, J. *et al.* *Nat. Commun.* **9**, 3753 (2018) verified exact. |
| **[8]** | `VERIFIED_EXACT` | `https://doi.org/10.1073/pnas.95.4.1460` (PMC19045) | None. SantaLucia, J. Jr. *Proc. Natl Acad. Sci. USA* **95**, 1460–1465 (1998) verified exact. |
| **[9]** | `VERIFIED_EXACT` | `https://doi.org/10.1073/pnas.95.19.11163` (PMC21613) | None. Olson, W. K., Gorin, A. A., Lu, X.-J., Hock, L. M. & Zhurkin, V. B. *Proc. Natl Acad. Sci. USA* **95**, 11163–11168 (1998) verified exact. |
| **[10]** | `FIX_REQUIRED` (`[VERIFY_DOI_IN_M6]`) | `https://doi.org/10.1109/18.930911` | Replace `[VERIFY_DOI_IN_M6]` with `https://doi.org/10.1109/18.930911`. Amari, S.-I., *IEEE Trans. Inf. Theory* **47**(5), 1701–1711 (2001) verified exact. (Also see §3 for in-text misplacement on line 23.) |
| **[11]** | `VERIFIED_EXACT` (metadata) | `https://doi.org/10.1016/j.cell.2015.12.050` (PMC4753048) | Bibliographic metadata exact (Haradhvala *et al.*, *Cell* **164**, 538–549, 2016). Flagged for questionable placement on line 23 (see §3). |
| **[12]** | `FIX_REQUIRED` (`[VERIFY_DOI_IN_M6]`) | No native book DOI; ISBN `978-0-471-55761-6` (`0-471-55761-7`) | 1993 Wiley monograph lacks a publisher book-level DOI. Remove `[VERIFY_DOI_IN_M6]`, expand full title to *Resampling-Based Multiple Testing: Examples and Methods for p-Value Adjustment* (Wiley, New York, 1993), and add ISBN `978-0-471-55761-6`. |
| **[13]** | `VERIFIED_EXACT` | `https://doi.org/10.1038/ncomms10208` | None. Petryk, N. *et al.* *Nat. Commun.* **7**, 10208 (2016) verified exact. |
| **[14]** | `VERIFIED_EXACT` | `https://doi.org/10.1126/science.aaw2872` (PMC6731024) | None. Buisson, R. *et al.* *Science* **364**, eaaw2872 (2019) verified exact. |
| **[15]** | `VERIFIED_EXACT` | `https://doi.org/10.1038/s41467-021-21891-0` | None. Langenbucher, A. *et al.* *Nat. Commun.* **12**, 1602 (2021) verified exact. |
| **[16]** | `VERIFIED_EXACT` | `https://doi.org/10.1016/j.cell.2022.08.004` (PMC9439720) | None (minor note: full *Cell* electronic pagination is `3426–3440.e19`, omitting `.e19` is standard). |
| **[17]** | `FIX_REQUIRED` (`[VERIFY_DOI_IN_M6]`) | `https://doi.org/10.1038/s41586-024-08450-5` (PMC11919782) | Replace `[VERIFY_DOI_IN_M6]` with `https://doi.org/10.1038/s41586-024-08450-5`. Palsson, G. *et al.*, *Nature* **639**, 700–707 (2025) verified exact. |
| **[18]** | `VERIFIED_EXACT` | `https://doi.org/10.7554/eLife.46922` | None. Sasani, T. A. *et al.* *eLife* **8**, e46922 (2019) verified exact. |
| **[19]** | `VERIFIED_EXACT` | `https://doi.org/10.1126/science.aay5012` (PMC7115999) | None. Bergström, A. *et al.* *Science* **367**, eaay5012 (2020) verified exact. |
| **[20]** | `VERIFIED_EXACT` | `https://doi.org/10.1038/s43018-020-0050-6` | None. Pleasance, E. *et al.* *Nat. Cancer* **1**, 452–468 (2020) verified exact. |
| **[21]** | `VERIFIED_EXACT` | `https://doi.org/10.1038/s41586-022-04972-y` (PMC9329121) | None. Petljak, M. *et al.* *Nature* **607**, 799–807 (2022) verified exact. |
| **[22]** | `VERIFIED_EXACT` (metadata) | `https://doi.org/10.1038/s43018-021-00200-0` (PMC7611045) | Metadata exact (Zou, X. *et al.*, *Nat. Cancer* **2**, 643–657, 2021). **In-text placement issue** on line 66 (see §3). |
| **[23]** | `FIX_REQUIRED` (`[VERIFY_DOI_IN_M6]`) | `https://doi.org/10.1093/bioinformatics/btp211` (PMC2687965) | Replace `[VERIFY_DOI_IN_M6]` with `https://doi.org/10.1093/bioinformatics/btp211`. Knijnenburg, T. A. *et al.*, *Bioinformatics* **25**, i161–i168 (2009) verified exact. |
| **[24]** | `VERIFIED_EXACT` | `https://doi.org/10.1101/gr.197046.115` (PMC4728370) | None. Seplyarskiy, V. B. *et al.* *Genome Res.* **26**(2), 174–182 (2016) verified exact. |
| **[25]** | `VERIFIED_EXACT` | `https://doi.org/10.1093/nar/gkac1239` | None. Liu, Y., Wu, X., d'Aubenton-Carafa, Y., Thermes, C. & Chen, C.-L. *Nucleic Acids Res.* **51**, e22 (2023) verified exact. |
| **[26]** | `FIX_REQUIRED` (WRONG TITLE & PAGES) | `https://doi.org/10.1038/s41588-022-01296-5` (PMC9894982) | **Major metadata error:** `draft.md` cites title *"Somatic mutagenesis in the human small intestine"* and pages `47–58`. Actual title is **"APOBEC mutagenesis is a common process in normal human small intestine"** and actual pagination in *Nat. Genet.* **55** is **246–254** (2023). (Also update `references_seed.md` #19.) |
| **[27]** | `VERIFIED_EXACT` | `https://doi.org/10.1126/science.aba8347` (PMC7895240) | None. Lawson, A. R. J. *et al.* *Science* **370**, 75–82 (2020) verified exact. |
| **[28]** | `VERIFIED_EXACT` | `https://doi.org/10.1038/s41586-021-03477-4` (PMC8136932) | None. Abascal, F. *et al.* *Nature* **593**, 405–410 (2021) verified exact. |
| **[29]** | `VERIFIED_EXACT` | `https://doi.org/10.1038/s41586-021-03822-7` (PMC8452427) | None. Moore, L. *et al.* *Nature* **597**, 381–386 (2021) verified exact. |
| **[30]** | `FIX_REQUIRED` (`[VERIFY_DOI_IN_M6]`) | `https://doi.org/10.1073/pnas.2609794123` | Replace `[VERIFY_DOI_IN_M6]` and add volume + article ID: *Proc. Natl Acad. Sci. USA* **123**, e2609794123 (2026). `https://doi.org/10.1073/pnas.2609794123` (Puzon, A. *et al.*, Issue 31, Aug 2026; OA). |
| **[31]** | `VERIFIED_EXACT` | `https://doi.org/10.7554/eLife.00534` | None. Taylor, B. J. M. *et al.* *eLife* **2**, e00534 (2013) verified exact. |
| **[32]** | `VERIFIED_EXACT` | `https://doi.org/10.1038/s41586-022-05072-7` (PMC9402440) | None. Machado, H. E. *et al.* *Nature* **608**, 724–732 (2022) verified exact. |
| **[33]** | `VERIFIED_EXACT` | `https://doi.org/10.2307/4615733` | None. Holm, S. *Scand. J. Stat.* **6**, 65–70 (1979) verified exact. |
| **[34]** | `VERIFIED_EXACT` | `https://doi.org/10.1126/science.aaa9375` (arXiv:1506.02629) | None. Dwork, C. *et al.* *Science* **349**, 636–638 (2015) verified exact. |

---

## 3. In-Text Attribution & Missing-Citation Audit

### A. Misattributed or Misplaced In-Text Citations
1. **Introduction (line 11): `[1–3]` includes `[3]` (Chan *et al.* 2015) on general trinucleotide spectra**
   - *Text:* `"Somatic and germline mutagenesis are conventionally summarized by single-base substitution spectra over trinucleotide (±1 bp) contexts [1–3]..."`
   - *Issue:* Chan *et al.* 2015 (`[3]`) established the APOBEC3A (`YTCA`) vs APOBEC3B (`RTCA`) -2 flanking distinction—not general 96-channel trinucleotide spectra. Moreover, `[3]` is never cited where `YTCN`/`RTCN` is actually tested (Results §2.3, line 68).
   - *Fix:* Change `[1–3]` to `[1, 2]` (or add Alexandrov *et al.* 2013 *Nature* 500:415–421 if a third general 96-channel citation is desired) and cite `[3]` at line 68 (`"...in both YTCN and RTCN motifs [3]..."`).

2. **Results §2.1 (line 23): `[2, 10, 11]` appends Amari 2001 (`[10]`) and Haradhvala 2016 (`[11]`) to the PCAWG 50/50 split**
   - *Text:* `"...50/50 donor split of the open-access PCAWG cancer catalog covering ±15 bp around each mutated pyrimidine while excluding immediate ±1 bp neighbors (1,831 donors; Fig. 1a) [2, 10, 11]."`
   - *Issue:* `[10]` (Amari 2001, information geometry) does not belong on the PCAWG 1,831-donor catalog; it belongs in the immediately following sentence on `"exact multi-marginal iterative proportional fitting"` (and/or Methods §4.3). `[11]` (Haradhvala *et al.* 2016, strand asymmetries) also has no role on the PCAWG 50/50 split sentence and is already properly cited at line 68.
   - *Fix:* Leave `[2]` (and optionally `[1]`) on the PCAWG catalog sentence, move `[10]` to `"exact multi-marginal iterative proportional fitting [10]"` (and cite `[10]` in Methods §4.3 as well), and remove `[11]` from line 23.

3. **Results §2.3 (line 66): `[21, 22]` conflates Petljak 2022 (`[21]`) and Zou 2021 (`[22]`)**
   - *Text:* `"...consistent with exploratory development-set observations in REV1-proficient vs REV1-knockout human cell clones [21, 22]). Across those fenced development-set cell-line knockout benchmarks, APOBEC3A clones reproduced downstream (+2,+3) through (+6,+7) asymmetry and UNG2 deletion eliminated transversions, while frozen 1-df projections rescued 1.5–2.67× more hits than unconstrained 9-df tests across OGG1 and mismatch-repair knockouts alongside elevated ATP2B4 background controls..."`
   - *Issue:* Only Petljak *et al.* 2022 (`[21]`) studied *REV1*-KO, *APOBEC3A*, and *UNG2* clones; Zou *et al.* 2021 (`[22]`) is the *OGG1*/MMR/*ATP2B4* CRISPR screen described in the next sentence, which currently has no citation.
   - *Fix:* Cite `[21]` alone on `*REV1*-proficient vs *REV1*-knockout human cell clones [21]` (and optionally on the *APOBEC3A*/*UNG2* clause), and move `[22]` to `...across OGG1 and mismatch-repair knockouts alongside elevated ATP2B4 background controls [22]`.

4. **Methods §4.6 (line 145): Named cohort studies lack bracketed numbers**
   - *Note:* `Wang 2023, Lawson 2020, NanoSeq, and Moore 2021`, `deCODE 2025, CEPH 2019`, `Puzon 2026 and Taylor 2013`, `Machado 2022`, and `Petljak 2022 and Zou 2021` are named in text without `[#]` pointers; adding their citation numbers (`[26–29]`, `[17–19]`, `[30–32]`, `[21, 22]`) improves cross-referencing.

### B. Sequential Numbering Slips (for M6.5 Typesetting)
If numbered sequentially by order of first appearance (standard *Nature* / *Nature Genetics* style):
- `[23]` (Knijnenburg 2009) first appears on **line 23**, before `[13]`–`[22]` (lines 27–68).
- `[13]` (Petryk 2016) first appears on **line 68**, after `[14]–[22]` and `[24]`.
- `[29]` (Moore 2021) first appears on **line 74** immediately before `[28]` (Abascal 2021).
- `[34]` (Dwork 2015) first appears on **line 109** (§4.1) before `[33]` (Holm 1979) on **line 139** (§4.5).
- Once the missing citations below are added and `[3]`, `[10]`, `[22]` are relocated, renumber the entire bibliography in strict order of first appearance prior to M6.5 PDF compilation.

### C. Missing Canonical Methods Citations to Add
1. **Cluster-Robust Variance (`CR1`) — Methods §4.5 (line 137–139) [CRITICAL]:**
   - `references_seed.md` (#32) included **Cameron, A. C. & Miller, D. L.** *A practitioner's guide to cluster-robust inference.* *J. Hum. Resour.* **50**, 317–372 (2015), `https://doi.org/10.3368/jhr.50.2.317`, which was accidentally dropped when `draft.md` replaced two slots with `[24]` (Seplyarskiy) and `[25]` (Liu). Restore and cite at `"via cluster-robust variance (CR1)"` in §4.5.
2. **Schuirmann's Two One-Sided Tests (`TOST`) — Methods §4.5 (line 139) [CRITICAL]:**
   - `references_seed.md` (#33) included **Schuirmann, D. J.** *A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability.* *J. Pharmacokinet. Biopharm.* **15**, 657–680 (1987), `https://doi.org/10.1007/BF01068419`, also accidentally dropped from `draft.md`. Restore and cite at `"Schuirmann's two one-sided tests (TOST)"` in §4.5.
3. **Iterative Proportional Fitting (`IPF`) — Methods §4.2 (line 115):**
   - `"exact iterative proportional fitting (IPF)"` has no canonical citation. Add **Deming, W. E. & Stephan, F. F.** *On a least squares adjustment of a sampled frequency table when the expected marginal totals are known.* *Ann. Math. Statist.* **11**, 427–444 (1940), `https://doi.org/10.1214/aoms/1177731829` (and/or **Darroch, J. N. & Ratcliff, D.** *Generalized iterative scaling for log-linear models.* *Ann. Math. Statist.* **43**, 1470–1480, 1972, `https://doi.org/10.1214/aoms/1177692379`).
4. **Fisher Information / Generalized Score Statistic — Methods §4.3 (line 123) [Recommended]:**
   - `"IPF-reweighted score vectors U ... and Fisher information matrices I"` and `"Schur complement of I"` can cite Amari `[10]` (exponential-family Fisher information / dual coordinates) and optionally a standard categorical data / score-test text (e.g., Rao 1948 or Agresti).

---

## 4. Paywall Triage (For O.J.R.)

Following `docs/MANUSCRIPT_PROTOCOL.md` §2 M6:

### Category A — Important Paywalled Papers Potentially Needing O.J.R. Gathering
- **`[20]` Pleasance, E. *et al.* (2020) — *Nat. Cancer* 1, 452–468 (`10.1038/s43018-020-0050-6`):**
  - *Why flagged:* Paywalled on Springer Nature (no PMCID located; PMID: 35121966; ResearchGate listing exists). This is the primary publication for the **POG570** metastatic WGS + RNA-seq cohort, one of our four core somatic replication cohorts (`P3-B`, 199 retained donors, Table 2, Fig. 4). Note that we analyzed the primary public POG570 somatic/RNA dataset directly with zero-mismatch reference verification, so gathering is only necessary if O.J.R. wants to inspect the full published text/methods for clinical/therapy annotation details.

### Category B — Low-Consequence / Field-Obvious Paywalled Citations Acceptable Unaccessed
- **`[10]` Amari, S.-I. (2001) — *IEEE Trans. Inf. Theory* 47(5), 1701–1711 (`10.1109/18.930911`):** Publisher page is paywalled at IEEE Xplore, though a free course-hosted PDF is openly indexed via MIT CSAIL (`people.csail.mit.edu/dsontag/courses/ml12/papers/Amari01.pdf`); foundational exponential-family geometry background.
- **`[12]` Westfall, P. H. & Young, S. S. (1993) — *Resampling-Based Multiple Testing* (Wiley, ISBN `978-0-471-55761-6`):** Print/publisher monograph; canonical max-$T$ permutation FWER algorithm implemented directly in our Rust scanner.
- **`[33]` Holm, S. (1979) — *Scand. J. Stat.* 6, 65–70 (`10.2307/4615733`):** Paywalled on JSTOR/Wiley; canonical textbook step-down Bonferroni procedure.
- **`[34]` Dwork, C. *et al.* (2015) — *Science* 349, 636–638 (`10.1126/science.aaa9375`):** Paywalled at *Science*, with extended full text freely accessible at **arXiv:1506.02629**; conceptual framing for adaptive data analysis.
- ***(To-be-added canonical methods references)*:** **Cameron & Miller (2015)** (`10.3368/jhr.50.2.317`, CR1 variance), **Schuirmann (1987)** (`10.1007/BF01068419`, TOST), and **Deming & Stephan (1940)** / **Darroch & Ratcliff (1972)** (IPF) — all standard statistical/econometric definitions implemented explicitly from closed-form equations in Methods.

### Category C — Open-Access / Freely Accessible Papers Verified Online (29 of 34)
- **Gold Open Access Journals (8):** `[4]` Shiraishi 2015 (*PLoS Genet.*), `[7]` Carlson 2018 (*Nat. Commun.*), `[13]` Petryk 2016 (*Nat. Commun.*), `[15]` Langenbucher 2021 (*Nat. Commun.*), `[18]` Sasani 2019 (*eLife*), `[25]` Liu 2023 (*Nucleic Acids Res.*), `[30]` Puzon 2026 (*Proc. Natl Acad. Sci. USA*, Open Access), `[31]` Taylor 2013 (*eLife*).
- **Freely Readable via PubMed Central (21):** `[1]` (PMC7054213), `[2]` (PMC7025898), `[3]` (PMC4594173), `[5]` (PMC5289855), `[6]` (PMC4811712), `[8]` (PMC19045), `[9]` (PMC21613), `[11]` (PMC4753048), `[14]` (PMC6731024), `[16]` (PMC9439720), `[17]` (PMC11919782), `[19]` (PMC7115999), `[21]` (PMC9329121), `[22]` (PMC7611045), `[23]` (PMC2687965), `[24]` (PMC4728370), `[26]` (PMC9894982), `[27]` (PMC7895240), `[28]` (PMC8136932), `[29]` (PMC8452427), `[32]` (PMC9402440).
