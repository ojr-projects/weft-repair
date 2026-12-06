# Phase 3 Bioinformatics Data Hunt & Impact Triage

> **Purpose:** Identify genuinely open, directly downloadable (zero dbGaP/EGA/DAC wall) datasets for `WEFT-Repair` Phase 3 follow-ups that directly resolve the remaining `T03-S32` scope caveats or open high-upside mechanistic extensions.
> **Burned-Vault Reminder:** `PCAWG validation`, `nonPCAWG` (`WGS_Other.20180413`), and `1000G chr18`/`chr20` are permanently **burned** for confirmatory claims. All Phase 3 confirmatory work requires fresh pre-registration on unburned cohorts.

---

## 1. Impact Triage Summary

| Priority | Track ID | Dataset / Cohort | Impact / Friction | Core Gap Closed or Discovery Unlocked |
|---|---|---|---|---|
| **Tier 1 (Do First)** | `P3-A` | **HGDP 929** + **deCODE 2019 / 2025** + **CEPH 2019** DNMs | **9.5 / 10** · Low friction | Eliminates Family 2's same-individual & standing-polymorphism/gBGC caveats; unlocks maternal vs. paternal & NCO-associated `RC-even`/`RC-odd` DNM splits. |
| **Tier 1 (Do First)** | `P3-B` | **POG570** WGS + RNA-seq + **RPE-1 / Multi-Lineage OK-Seq** + **4DN Repli-Seq** | **9.0 / 10** · Low friction | Fresh unburned donor-resolved somatic WGS (147 breast) + matched `A3A/A3B/UNG/REV1/REV3L` RNA-seq + normal epithelial RFD; diagnoses `H1a` `0.93 -> 0.82 -> 0.64` shift. |
| **Tier 1 (Do First)** | `P3-C` | **Lawson 2020** Normal Bladder + **Abascal 2021** NanoSeq + **SomaMutDB 2.0** / **Lee-Six 2019** | **8.5 / 10** · Low friction | Proves `(+2,+3)` `RC-odd` APOBEC epistasis in histologically normal urothelium (~22% APOBEC-active) and verifies `<5e-9` duplex-seq immunity to calling artifacts. |
| **Tier 2 (High-Upside Multipliers)** | `P3-D` | **Damage-seq + XR-seq** (`GSE98025`, `GSE82213`) + **AP-seq** (`GSE121005`) vs. Fixed Mutations | **9.5 / 10** · Med-High friction | **Wildcard Killer Proof:** Direct 3-stage test across primary lesion (`Damage-seq`) → enzymatic/abasic intermediate (`AP-seq`/`XR-seq`) → fixed mutations (`Kucab`/melanoma). *(Requires 1-day adapter-ligation kill gate.)* |
| **Tier 2 (High-Upside Multipliers)** | `P3-E` | **Yeast** `ung1Δ`/`rev1Δ`/`rev3Δ` + ***C. elegans* 53 KO×11 Mutagens** + **Kucab 2019** + **Machado 2022** AID | **8.5 / 10** · Low-Med friction | Cleanly separates `UNG` vs. `REV1` vs. `Polζ (REV3L)`; tests factorial Damage×Repair across 2,717 *C. elegans* + 324 iPSC clones and whether off-target B-cell AID (`WRC`) shares the `(+2,+3)` `RC-odd` switch. |
| **Tier 3 (Supporting / Lower Priority)** | `P3-F` | **Foster 2018** *E. coli* MMR + **Lujan/Kunkel** Yeast MMR + **Cagan 2022** / **Bergeron 2023** + **gnomAD v4.1** + **Ju 2014** mtDNA + **Guo 2022** FFPE | **6.5–7.5 / 10** · Low-Med | Cross-kingdom polymerase/MMR separation, 16-mammal & vertebrate conservation, `AC=1` vs. `AF>5%` frequency stratification, and mtDNA / chemical deamination controls. |

**Recommended Execution Order:** `P3-A` → `P3-B` → `P3-C` → `P3-D`/`P3-E` (each locked under a fresh pre-registration before touching held-out data).

---

## 2. Tier 1 — Immediate High-ROI Tracks

### `P3-A`: Independent-Individual Germline & Selection-Free Human Trio DNMs
Directly closes the two structural caveats of Family 2 (`1000G chr22 -> chr18 -> chr20`): shared individuals across chromosomes and standing polymorphism (selection / GC-biased gene conversion / genealogy).

1. **deCODE 2019 Human Trio DNMs (Halldorsson et al., *Science* 2019)**
   - **Access:** Confirmed open supplement: `https://www.science.org/doi/suppl/10.1126/science.aau1043/suppl_file/aau1043_datas5_revision1.tsv` (DOI `10.1126/science.aau1043`); also mirrored in UCSC Genome Browser `hg38` (`recombRate` / `recombDenovo.bb`). *(Raw BAMs/genealogy are restricted, not the DNM table.)*
   - **Scale & Build:** **200,435** high-confidence germline DNMs across **2,976 WGS trios** (5,748 on chrX), **79,685 phased for parent-of-origin (maternal vs. paternal)**; **GRCh38 / hg38**.
   - **WEFT-Repair Question:** Confirmatory test of `RC-even` `(-5,-4)`/`(-5,-3)` and `VCN` `RC-odd` `(+2,+3)` on true *de novo* mutations + maternal (oocyte DSB/NCO-enriched) vs. paternal (spermatogonial replication-enriched) `RC-odd` asymmetry.
   - **Caveats:** Icelandic founder cohort; account for sibling overlap across trios when clustering by proband/family.

2. **deCODE 2025 Expanded Recombination & DNM Release (Palsson et al., *Nature* 2025)**
   - **Access:** Confirmed open Zenodo `https://zenodo.org/records/14025565` (DOI `10.5281/zenodo.14025565`); code at `https://github.com/DecodeGenetics/PalssonEtAl_Nature_2024`.
   - **Scale & Build:** **5,420 parent-offspring trios** from **2,132 Icelandic families** (~2× Halldorsson 2019), including DNMs, proband info, recombination maps, and observed non-crossovers (oNCOs); **GRCh38**.
   - **WEFT-Repair Question:** Massive-$N$ DNM confirmation + test of whether recombination/NCO-associated DNMs (11.3% of maternal, 1.8% of paternal DNMs) show distinct `RC-even` vs. `RC-odd` epistasis compared to non-recombination DNMs.
   - **Caveats:** Overlaps Halldorsson 2019 (treat as superseding cohort, not independent of 2019); verify exact DNM file schema inside Zenodo `14025565` before pre-registration.

3. **CEPH Three-Generation Pedigree DNMs (Sasani et al., *eLife* 2019)**
   - **Access:** Confirmed open GitHub `https://github.com/quinlan-lab/ceph-dnm-manuscript`.
   - **Scale & Build:** **33 large 3-generation Utah/CEPH families** (~70 DNMs/individual, high-confidence germline + gonosomal/post-zygotic mosaic DNMs; vast majority parent-of-origin phased via 3rd-generation transmission); **GRCh37 / hg19**.
   - **WEFT-Repair Question:** Independent non-Icelandic DNM replication (disjoint from deCODE and 1000G) + germline vs. post-zygotic mosaic comparison.
   - **Caveats:** Smaller total $N$ than deCODE; best used as an orthogonal replication cohort or pooled under cross-cohort invariance.

4. **HGDP 929 High-Coverage PCR-Free Genomes (Bergström et al., *Science* 2020)**
   - **Access:** Confirmed open Sanger FTP (`ftp://ngs.sanger.ac.uk/production/hgdp/hgdp_wgs.20190516/`) and gnomAD v3.1 harmonized HGDP+1KG (`gs://gcp-public-data--gnomad/release/3.1/secondary_analyses/hgdp_1kg/`, using project labels to isolate **HGDP-only**); alignments at ENA `PRJEB6463` / IGSR.
   - **Scale & Build:** **929 unrelated high-coverage PCR-free WGS genomes** across 54 diverse populations, **67.3M SNVs**; **GRCh38**.
   - **WEFT-Repair Question:** Independent-individual replication of `RC-even` `(-5,-4)`/`(-5,-3)` and `RC-odd` `VCN (+2,+3)` on **unburned autosomes** (e.g., chr1–17, 19, 21), including `AC=1` singleton stratification.
   - **Caveats:** Standing polymorphism (`AC=1` minimizes selection/gBGC); strictly exclude any overlapping 1000G samples if reading the joint gnomAD bucket.

5. **Supporting DNM Benchmarks:**
   - **CEPH 1463 Four-Generation Multi-Technology DNMs (Porubsky et al., *Nature* 2025, `10.1038/s41586-025-08922-2`):** Open processed DNM tables across short-read, HiFi/ONT long-read, and Strand-seq (28-member 4-gen pedigree, ~74.5 SNVs/transmission) — ideal for short-read artifact immunity check (too small in $N$ for standalone 9-df estimation).
   - **`denovo-db` (v1.6.1 / v1.8, `https://denovo-db.gs.washington.edu/denovo-db/download.jsp`):** Open literature compendium — usable only after strict filtering to `WGS` + control/non-coding cohorts and deduplication against deCODE/CEPH/SSC.

---

### `P3-B`: Unburned Donor-Resolved Somatic WGS + Matched RNA-seq + Normal Epithelial RFD
Directly resolves Family 1's sample-level clustering caveat in `nonPCAWG`, HeLa tissue mismatch in `H3`, and omitted PCAWG RNA-seq expression, while diagnosing the `0.93 -> 0.82 -> 0.64` `H1a` shift.

1. **POG570 Metastatic Pan-Cancer WGS + RNA-seq (Pleasance et al., *Nature Cancer* 2020)**
   - **Access:** Confirmed open direct download at `https://www.bcgsc.ca/downloads/POG570/` (`POG570_mutations.maf.gz`, ~640 MB compressed WGS small-mutation catalog + matched RPKM RNA-seq + CNA + clinical tables); also mirrored on cBioPortal (*BCGSC, Nature Cancer 2020*). *(Raw BAMs are EGA `EGAS00001001159`.)*
   - **Scale & Build:** **570 advanced/metastatic cancer patients** with unique donor IDs (`PN`-series), including **147 breast cancers** (25.8% of cohort, heavily enriched in SBS2/SBS13 APOBEC) plus lung, colorectal, head/neck; GRCh37/hg19 compatible (verify header build on download). **Zero overlap** with burned PCAWG or 2018 `WGS_Other.20180413`.
   - **WEFT-Repair Question:**
     1. Fresh donor-clustered somatic WGS confirmation of `H1a`, `H1b`, `H2a`, `H2b`, and `H3`.
     2. Matched tumor RNA-seq RPKM (`APOBEC3A`, `APOBEC3B`, `UNG`, `REV1`, `REV3L`) + clinical treatment metadata to explain why `H1a` varies (`0.93 -> 0.82 -> 0.64`) across cohorts.
   - **Pre-Registration Schema Gate & Caveats:** Inspect `POG570_mutations.maf.gz` `Variant_Classification` first to confirm full non-coding (`Intron`/`IGR`/`Flank`) WGS coverage across the ~640 MB file; filter or adjust for prior systemic therapy signatures (platinum, etc.).

2. **Tissue-Matched & Multi-Lineage Replication Fork Directionality (OK-Seq & High-Res Repli-Seq)**
   - **RPE-1 Normal Diploid Epithelial OK-Seq (Chen et al., *Nat Struct Mol Biol* 2019):** Confirmed open on NCBI GEO **`GSE114017`** (`GSM3130725`, `GSM3130726`). Replaces cervical cancer HeLa with normal diploid epithelial RFD.
   - **CL-CHEN-Lab Multi-Lineage OK-Seq Compendium (Liu & Wu et al., *NAR Genomics & Bioinformatics* 2023):** Confirmed open at `https://github.com/CL-CHEN-Lab/OK-Seq`, ENA `PRJEB25180`, GEO `GSE186675` across **10 human lines** (`HeLa MRL2/S3`, `IMR90` normal lung fibroblast, `GM06990`, `K562`, `TF1`, `Raji`, `BL79`, `IARC385`, `IB118`, `TLSE19`). Enables a **constitutive/conserved RFD mask** across RPE-1 + IMR90 + HeLa + K562 (since breast/bladder OK-Seq lines are absent).
   - **High-Res 16-Fraction Repli-Seq (Zhao, Sasaki & Gilbert, *Genome Biology* 2020):** Confirmed open via **4D Nucleome (4DN)** (`https://data.4dnucleome.org/`) for derivative-based RFD (`dRT/dx`) orthogonal validation.

---

### `P3-C`: Normal-Tissue APOBEC & Single-Molecule Duplex Sequencing
Tests whether `(+2,+3)` `RC-odd` asymmetry holds in histologically normal, non-aneuploid human tissues and at single-molecule duplex error rates (`<5e-9`).

1. **Normal Human Small Intestine & Bladder Urothelium (Wang et al., *Nature Genetics* 2023; Lawson et al., *Science* 2020)**
   - **Access:** Verified open processed VCFs & metadata at GitHub `https://github.com/YichenWang1/small_bowel` (345 WGS crypts: 286 Normal across 33 donors; 57 `APOBEC_positive` Normal crypts across 21 donors) and SomaMutDB 2.0 `https://somamutdb.org/static/vcf/hg19_16.tar.gz` (`Paper_ID == 16`, 73 WGS microbiopsies across 19 donors + 579 WES excluded; raw BAMs EGA-controlled; GitHub code `https://github.com/im3sanger/Lawson_etal_2020_somatic_mutations_bladder`).
   - **WEFT-Repair Question:** Tests whether `(+2,+3)` `RC-odd`/`off` APOBEC epistasis is already present in histologically normal non-cancerous epithelium (ruling out tumor aneuploidy/cancer-specific replication stress).

2. **NanoSeq Duplex & Pan-Body Normal-Tissue Compendia**
   - **Abascal et al. (*Nature* 2021) NanoSeq:** Verified open WGS VCFs at SomaMutDB 2.0 `https://somamutdb.org/static/vcf/hg19_33.tar.gz` (`Paper_ID == 33`, 67 duplex WGS samples across 37 donors, `<5e-9` error rate; code: `https://github.com/fa8sanger/NanoSeq_Paper_Code`, summary ESM `MOESM3`, Cambridge Apollo PDF `https://doi.org/10.17863/CAM.66293`).
   - **SomaMutDB 2.0 (`https://somamutdb.org/SomaMutDB/`):** ~8.57–8.77M normal somatic SNVs standardized to both `hg19` and `hg38`. *(Must stratify strictly by sequencing technology to exclude MDA/PTA single-cell amplification artifacts.)*
   - **Lee-Six et al. (*Nature* 2019) / Olafsson et al. (*Cell* 2020) Colon Crypts:** SomaMutDB 2.0 `hg19_18.tar.gz` (`1,139,172` LCM-WGS SNVs across 53 donors).
   - **Moore et al. (*Nature* 2021) Pan-Body Somatic & Germline:** Verified open WGS VCFs at SomaMutDB 2.0 `https://somamutdb.org/static/vcf/hg19_35.tar.gz` (`Paper_ID == 35`, 560 LCM-WGS microbiopsies across 14 donors & 17 tissues; exclude `Small intestine` when paired with `Wang 2023`).

---

## 3. Tier 2 — High-Upside Mechanistic Multipliers

### `P3-D`: Wildcard Killer Proof — Direct Lesion vs. Enzymatic Intermediate vs. Fixed Mutation
Applies `V_4` (`RC-even` vs. `RC-odd`) across all three physical stages of mutagenesis:
1. **UV & Cisplatin Damage-seq + XR-seq (Hu et al., *PNAS* 2017; Adar et al., *PNAS* 2016):** NCBI GEO **`GSE98025`**, **`GSE82213`** (single-nucleotide primary lesions vs. NER excision oligos in NHF1/GM12878).
2. **AP-seq Direct Abasic-Site Mapping (Poetsch et al., *Genome Biology* 2018):** NCBI GEO **`GSE121005`** (maps the exact abasic/AP intermediate between UNG2 excision and REV1/Polζ bypass).
3. **OG-seq (Ding et al., *JACS* 2017, PMC5440228) & SSiNGLe SSBs (Cao et al., *Nat Comms* 2019; `GSE190735`, `GSE220621`):** Direct 8-oxoG and SSB maps.
- **Hypothesis:** `RC-even` duplex mechanics dominates physical lesion formation (`Damage-seq`), whereas `RC-odd` emerges specifically at directional enzymatic excision/bypass intermediates (`AP-seq`/`XR-seq`) and fixed mutations (`Kucab 2019` / melanoma).
- **Mandatory Kill Gate:** Run a 1-day adapter-ligation / naked-DNA background bias audit on `Damage-seq`/`XR-seq`/`AP-seq` before scaling; requires exact offset alignment across ~26–30-mer XR-seq reads.

### `P3-E`: Causal Genetic Dissection (`UNG` vs. `REV1` vs. `Polζ`) & Factorial Damage×Repair
1. **Yeast APOBEC + `ung1Δ` / `rev1Δ` / `rev3Δ` WGS:**
   - **Hoopes et al. (*Cell Reports* 2016, `10.1016/j.celrep.2016.01.021`):** A3A & A3B lagging-strand deamination in yeast.
   - **Taylor et al. (*eLife* 2013, `10.7554/eLife.00534`)** & **Chan et al. (*PLoS Genetics* 2012; *DNA Repair* 2013):** Explicit **`ung1Δ`, `rev1Δ`, `rev3Δ`** APOBEC WGS mutation lists.
   - **Question:** Cleanly isolates pure deamination (`ung1Δ`) vs. REV1 dCMP transferase (`rev1Δ`) vs. Polζ extension (`rev3Δ`) using 1-df frozen human `H1a` transfer. *(Requires pooling clones per genotype due to 12 Mb genome.)*
2. ***C. elegans* 53 Repair-KO × 11 Mutagens (Volkova et al., *Nat Comms* 2020):**
   - **Access:** Confirmed open GitHub `https://github.com/gerstung-lab/signature-interactions` (2,717 genomes, ~163k mutations).
   - **Question:** Factorial `Damage × Repair` test: does `RC-even` track mutagen chemistry while `RC-odd` switches specifically with repair/TLS knockouts (`ung-1`, `rev-1`, `mlh-1`, `xpc-1`, `ogg-1`)?
3. **Human iPSC Mutagen Compendium (Kucab et al., *Cell* 2019):**
   - **Access:** Mendeley Data `https://doi.org/10.17632/m7r4msjb4c.3` (324 WGS clones × 79 environmental mutagens).
   - **Question:** Maps `RC-even` vs. `RC-odd` across 40+ chemical lesion classes in an identical human genome.
4. **B-Cell AID Somatic Hypermutation (Machado et al., *Nature* 2022):**
   - **Access:** GitHub `https://github.com/machadoheather/lymphocyte_somatic_mutation`.
   - **Question:** AID targets `WRC` (vs. APOBEC `TCW`) via the **same UNG2 + REV1 + Polη** machinery — tests whether `(+2,+3)` `RC-odd` generalizes to AID (`SBS84`/`SBS85`), proving it belongs to the shared UNG2/REV1 complex.

---

## 4. Tier 3 — Supporting & Longer-Horizon Options

- **Prokaryotic & Yeast MMR MA Lines:** *E. coli* `mutL`/`mutS`/`mutH` vs. WT (~30,000 substitutions; **Foster et al., *Genetics* 2018 / *G3* 2013**) and yeast Polδ/Polε ± `msh2Δ` MA lines (**Lujan & Kunkel, NIEHS**). Clean leading/lagging replication strand around `oriC`/`ARS`.
- **Cross-Species Conservation:** **Cagan et al. (*Nature* 2022)** 16-mammal intestinal crypts (Zenodo `https://doi.org/10.5281/zenodo.5554777`, 208 crypts / 56 individuals) and **Bergeron et al. (*Nature* 2023)** vertebrate trios (`10.1038/s41586-023-05752-y`).
- **Ultra-High-$N$ Frequency Stratification:** **gnomAD v4.1** site-only VCFs (76,215 GRCh38 WGS genomes, `gs://gcp-public-data--gnomad/release/v4.1/`), comparing `AC=1` vs. `AF>5%` after subtracting 1000G sites. *(No individual IDs for donor clustering.)*
- **Organellar Extreme Strand-Asymmetry & Chemical Controls:** **Ju et al. (*eLife* 2014, `https://elifesciences.org/articles/02935`)** somatic mtDNA substitutions; **Guo et al. (*Nat Comms* 2022, FFPEsig)** chemical deamination reference *(open human paired FFPE/FF WGS VCFs need verification before committing pipeline work)*.

---

## 5. Quarantined Traps (Do Not Spend Time Here)

| Dataset | Temptation | Actual Trap / Action |
|---|---|---|
| **Hartwig Medical Foundation (HMF)** | ~5,000+ metastatic WGS | **Controlled Access:** Requires formal institutional DAR + DUA. |
| **Genomics England / Degasperi 2022** | 12,222 WGS tumor-normal pairs | **Strictly Walled:** Only runs inside GEL Research Environment; no local VCF download. |
| **Mutographs of Cancer** (Moody 2021, Senkin 2024, Díaz-Gay 2025) | Large international WGS cohorts | **EGA Controlled:** Even filtered VCFs require DAC (`EGAC00001000000`) approval. |
| **Neville et al. 2025 (*Nature*) Sperm NanoSeq** | Duplex-seq human sperm | **EGA / TREC Controlled:** Code is open, but data (`EGAD00001015590/91/92`) require TREC + EGA approval. |
| **TCGA Open-Access MAFs (GDC / MC3)** | Easy open download | **Coding-Only (WXS) Trap:** Open MAFs strip non-coding flanks; raw TCGA WGS requires dbGaP. |
| **DepMap / CMP Portal CSVs** | Easy open CSVs | **Coding-Only Trap:** Portal CSVs are coding-only; raw `s3://depmap-omics-ccle` VCFs are tumor-only/unfiltered. |
| **SSC Full WGS (An 2018 *Science*)** | Large autism trio WGS | **SFARI Base Controlled:** Only published subsets appear in open `denovo-db`. |
| **BRCA560 (`Nik-Zainal 2016`) & Legacy `ICGC 25K` (`s3://icgc25k-open`)** | Open GRCh37 somatic calls | **Burn-Overlap Risk:** Heavy overlap with burned PCAWG (`BRCA-EU`) and `WGS_Other.20180413`; quarantine unless strictly subtracted. |
| **Raw BAMs of Sanger Normal-Tissue / KO Studies** | Re-calling from reads | **Raw BAMs = EGA Controlled**, **BUT** processed coordinate tables are **open** (Zenodo / Mendeley / Apollo / Nature Supplements / SomaMutDB). |
