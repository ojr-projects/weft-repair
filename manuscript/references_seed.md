# Seed References (`manuscript/references_seed.md`) — `WEFT` / `WEFT-Repair` / `WEFT-PolBar`

> **Mode C Stage M1 Deliverable** (`docs/MANUSCRIPT_PROTOCOL.md` §2).  
> Every DOI listed without a tag was verified directly during Stage M1 web lookups; references marked `[VERIFY_DOI_IN_M6]` are tagged for dual independent verification by Opus and Neon in Stage M6 (`refcheck_opus.md` / `refcheck_neon.md`).

---

## A. Mutational Signatures, Pan-Cancer Catalogs & Context Comparators

1. **Alexandrov, L. B. et al.** *The repertoire of mutational signatures in human cancer.* **Nature** 578, 94–101 (2020). DOI: `10.1038/s41586-020-1943-3`  
   - *Manuscript role:* Core COSMIC v3 / PCAWG SigProfiler signature definitions (`SBS1`, `SBS2`, `SBS5`, `SBS7a`, `SBS10a`, `SBS13`, `SBS17a/b`, `SBS18`, `SBS40`, artifact `SBS43–60`) and `PCAWG`/`nonPCAWG` exposure assignments.  
   - *Provenance caveat (`T11-S32`):* Although `nonPCAWG` has zero sample/donor overlap with `PCAWG`, both cohorts' COSMIC v3 signature labels originate from this shared joint SigProfiler extraction (explicitly disclosed in Methods & Results).
2. **ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium.** *Pan-cancer analysis of whole genomes.* **Nature** 578, 82–93 (2020). `[VERIFY_DOI_IN_M6]`  
   - *Manuscript role:* Primary `PCAWG` WGS catalog provenance (`splits/pcawg_v1/`, `DEV`, `VAL_DEV`).
3. **Shiraishi, Y. et al.** *A simple model-based approach to inferring and visualizing cancer mutation signatures.* **PLoS Genetics** 11, e1005657 (2015). DOI: `10.1371/journal.pgen.1005657`  
   - *Manuscript role:* Standard position-independent order-1 flanking signature comparator (`pmsignature`, Stage-0 benchmark `0/244` pairwise hits recovered).
4. **Zhu, Y., Neeman, T. M., Yap, V. B. & Huttley, G. A.** *Statistical methods for identifying sequence motifs affecting point mutations.* **Genetics** 205, 843–856 (2017). DOI: `10.1534/genetics.116.195677`  
   - *Manuscript role:* Narrow-window (`±2 bp`) log-linear contingency model comparator (`mutation_motif`, Stage-0 benchmark `7/244` pairwise hits recovered).
5. **Aggarwala, V. & Voight, B. F.** *An expanded sequence context model broadly explains variability in polymorphism levels across the human genome.* **Nature Genetics** 48, 349–355 (2016). DOI: `10.1038/ng.3511`  
   - *Manuscript role:* Canonical heptanucleotide (`±3 bp`) germline sequence-context background comparator.
6. **Carlson, J. et al.** *Extremely rare variants reveal patterns of germline mutation rate heterogeneity in humans.* **Nature Communications** 9, 3753 (2018). DOI: `10.1038/s41467-018-05936-5`  
   - *Manuscript role:* Canonical large-scale rare-variant 7-mer germline mutation-rate comparator (also cited for `Baymer` / local-k-mer context motivation; note ML-residual auditing itself is excluded from this paper).

---

## B. APOBEC3A/3B, DNA Hairpins, Strand Asymmetry & Repair Cohorts

7. **Chan, K. et al.** *An APOBEC3A hypermutation signature is distinguishable from the signature of background mutagenesis by APOBEC3B in human cancers.* **Nature Genetics** 47, 1067–1072 (2015). DOI: `10.1038/ng.3378`  
   - *Manuscript role:* Defines the canonical `YTCA` (APOBEC3A) vs `RTCA` (APOBEC3B) -2 flanking specificity baseline tested across our cohorts to rule out A3A/A3B isoform mixture confounding.
8. **Haradhvala, N. J. et al.** *Mutational strand asymmetries in cancer genomes reveal mechanisms of DNA damage and repair.* **Cell** 164, 538–549 (2016). DOI: `10.1016/j.cell.2015.12.050`  
   - *Manuscript role:* Foundational transcriptional (`T-class`) vs replicative (`R-class`) lagging-strand asymmetry framework for APOBEC, `POLE`, and MMR mutagenesis.
9. **Buisson, R. et al.** *Passenger hotspot mutations in cancer driven by APOBEC3A and mesoscale genomic features.* **Science** 364, eaaw2872 (2019). DOI: `10.1126/science.aaw2872`  
   - *Manuscript role:* Upstream APOBEC3A DNA stem-loop hairpin substrate specificity (`(-4,+2)` / `(-5,+2)` closure) contrasted against our hairpin-independent `(+2,+3)` `RC-odd` post-lesion synthesis switch.
10. **Langenbucher, A. et al.** *An extended APOBEC3A mutation signature in cancer.* **Nature Communications** 12, 1602 (2021). DOI: `10.1038/s41467-021-21891-0`  
    - *Manuscript role:* Extended secondary-structure/stem-loop APOBEC3A targeting; contrasted with our downstream `(+2,+3)` linear-DNA epistatic bifurcation between `SBS2` (`C>T`) and `SBS13` (`C>G`).
11. **Petljak, M. et al.** *Mechanisms of APOBEC3 mutagenesis in human cancer cells.* **Nature** 607, 799–807 (2022). DOI: `10.1038/s41586-022-04972-y`  
    - *Manuscript role:* Fenced `DEV`-only experimental KO exploration (`WT` / `UNG2_KO` / `REV1_KO` / `A3A_KO` / `A3B_KO` clones); provides mechanistic `DEV` context (`REV1_intact +14.12`, attenuated `REV1_KO RC-odd`) explicitly fenced outside our 27 + 43 promoted confirmatory claims.
12. **Zou, X. et al.** *A systematic CRISPR screen defines mutational mechanisms underpinning signatures caused by replication errors and endogenous DNA damage.* **Nature Cancer** 2, 643–657 (2021). DOI: `10.1038/s43018-021-00200-0`  
    - *Manuscript role:* Fenced `DEV`-only BER/MMR KO low-df matched-$\alpha$ rescue benchmark (`OGG1`, `MSH6`, `PMS2`, `MLH1`, `EXO1`, pre-specified `ATP2B4`).
13. **Petryk, N. et al.** *Replication landscape of the human genome.* **Nature Communications** 7, 10208 (2016). DOI: `10.1038/ncomms10208`  
    - *Manuscript role:* Defines OK-Seq replication fork directionality (`RFD`) convention (`lag_sign = +1`; lagging-strand `>1.4×` APOBEC enrichment) used in confirmatory `H3` TOST equivalence tests (`HeLa_S3`, `GM06990`, `IMR90`, `K562`).
14. **Pleasance, E. et al.** *Pan-cancer analysis of advanced patient tumors reveals interactions between therapy and genomic landscapes.* **Nature Cancer** 1, 452–468 (2020). DOI: `10.1038/s43018-020-0050-6`  
    - *Manuscript role:* Primary unburned donor-resolved metastatic somatic WGS + matched RNA-seq cohort (`POG570`, Track `P3-B`).

---

## C. Human Germline, Trio DNMs & Normal Human Tissues

15. **Byrska-Bishop, M. et al.** *High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios.* **Cell** 185, 3426–3440 (2022). DOI: `10.1016/j.cell.2022.08.004`  
    - *Manuscript role:* Core germline confirmation cohort (`1000G 30x` across three independent chromosomes: `chr22` `DEV` → `chr18` `VAL_DEV` → `chr20` `VAULT_FINAL`).
16. **Palsson, G. et al.** *Complete human recombination maps.* **Nature** (2025). `[VERIFY_DOI_IN_M6]`  
    - *Manuscript role:* Selection-free human trio *de novo* mutation catalog (`deCODE 2025`, `P3A-1`, `GRCh38` DNMs & `non-oNCO` control).
17. **Sasani, T. A. et al.** *Large, three-generation human families reveal post-zygotic mosaicism and variability in germline mutation accumulation.* **eLife** 8, e46922 (2019). DOI: `10.7554/eLife.46922`  
    - *Manuscript role:* Second trio DNM cohort (`CEPH 2019`, `P3A-2`, underpowered `0/4` primary at `N = 9,372` with directional alignment and significant pooled transversion secondary).
18. **Bergström, A. et al.** *Insights into human genetic variation and population history from 929 diverse genomes.* **Science** 367, eaay5012 (2020). DOI: `10.1126/science.aay5012`  
    - *Manuscript role:* Independent PCR-free germline individuals on unused chromosome (`HGDP 929` `chr21`, `P3A-3`, `4/4` PASS incl. `AC == 1` singletons; `REF->ALT` unpolarised disclosure).
19. **Wang, Y. et al.** *APOBEC mutagenesis is a common process in normal human small intestine.* **Nature Genetics** 55, 246–254 (2023). DOI: `10.1038/s41588-022-01296-5`  
    - *Manuscript role:* Normal small-intestine crypt WGS (`P3C-1A`, `APOBEC_positive` crypts; `1.3:1` `C>G:C>A` `SBS18` co-occurrence disclosure).
20. **Lawson, A. R. J. et al.** *Extensive heterogeneity in somatic mutation and selection in the human bladder.* **Science** 370, 75–82 (2020). DOI: `10.1126/science.aba8347`  
    - *Manuscript role:* Normal bladder urothelium WGS (`P3C-1B`, `6.1:1` `C>G:C>A`; fragile `K_inf = 10`, sign-flip `p = 0.06445` always co-reported).
21. **Abascal, F. et al.** *Somatic mutation landscapes at single-molecule resolution.* **Nature** 593, 405–410 (2021). DOI: `10.1038/s41586-021-03477-4`  
    - *Manuscript role:* Error-corrected `<5e-9` duplex `NanoSeq` WGS cohort (`P3C-2A`, `0/4` PASS at `N = 10,597`, `H4a` `T_3_sand = 8.76` / `p_holm = 0.1304` honestly reported).
22. **Moore, L. et al.** *The mutational landscape of human somatic and germline cells.* **Nature** 597, 381–386 (2021). DOI: `10.1038/s41586-021-03822-7`  
    - *Manuscript role:* Pan-body normal LCM-WGS (`P3C-2B`, small intestine excluded, `3/4` PASS; `A4-S2` disclosure of `89.5%` 3-donor concentration shared with `Wang 2023`, `K_eff = 2.77`, and non-excluded residual germline leakage).

---

## D. Causal Yeast Genetics & Human B-Cell AID

23. **Puzon, A. et al.** *Distinct repair processes produce APOBEC-induced deletions, tandem substitutions, and complex mutations in yeast and human cells.* **PNAS** (2026). `[VERIFY_DOI_IN_M6]`  
    - *Manuscript role:* Cross-kingdom causal yeast genetics (`P3E-1`, `mph1Δ`/`WT`/`ung1Δ`, `5/5` PASS: `E1a`/`E1b`/`E1e` consistent with post-Ung1 bypass + `(+2,+3)` directional transfer at reduced magnitude `+0.245`).
24. **Taylor, B. J. M. et al.** *DNA deaminases induce break-associated mutation showers with implication of APOBEC3B and 3A in breast cancer kataegis.* **eLife** 2, e00534 (2013). DOI: `10.7554/eLife.00534`  
    - *Manuscript role:* Yeast multi-deaminase comparator (`P3E-2`, `AID*`/`A3G*` `0/2` inconclusive at `N = 7,399`; `A3A+A3B` unclustered secondary `T_odd = 14.24`).
25. **Machado, H. E. et al.** *Diverse mutational landscapes in human lymphocytes.* **Nature** 608, 724–732 (2022). DOI: `10.1038/s41586-022-05072-7`  
    - *Manuscript role:* Human B-cell AID (`WRC`) & non-AID lymphocyte comparator (`P3E-3`, Memory B AID `0/3` inconclusive at `N`; non-AID endogenous `VCN` replication in post-hoc checks).

---

## E. B-DNA Thermodynamics & Structural Mechanics

26. **SantaLucia, J. Jr.** *A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics.* **PNAS** 95, 1460–1465 (1998). DOI: `10.1073/pnas.95.4.1460`  
    - *Manuscript role:* Empirically fixed nearest-neighbor dinucleotide duplex free-energy ($\Delta G^\circ_{37}$) basis spanning 3 df of the `RC-even` subspace in `scripts/weft_phys.py`.
27. **Olson, W. K., Gorin, A. A., Lu, X.-J., Hock, L. M. & Zhurkin, V. B.** *DNA sequence-dependent deformability deduced from protein–DNA crystal complexes.* **PNAS** 95, 11163–11168 (1998). DOI: `10.1073/pnas.95.19.11163`  
    - *Manuscript role:* Crystal-derived symmetric `Roll` and `Twist` dinucleotide mechanics parameters paired with SantaLucia $\Delta G^\circ$ (explicitly noting `Shift`/`Tilt` are RC-odd and orthogonal to `RC-even`).

---

## F. Information Geometry, Cluster-Robust / Equivalence Statistics & Adaptive Governance

28. **Amari, S.-I.** *Information geometry on hierarchy of probability distributions.* **IEEE Trans. Inf. Theory** 47, 1701–1711 (2001) [and monograph *Information Geometry and Its Applications*, Springer 2016]. `[VERIFY_DOI_IN_M6]`  
    - *Manuscript role:* Dual $m$-/$e$-orthogonal exponential-family Pythagorean factorization ($D_{\mathrm{KL}} = \Delta_{\mathrm{diag}} + \Delta_{\mathrm{o1}} + \Delta_{\mathrm{o2}} + \dots$) underlying `weft` IPF and exact `V_4` ANOVA decomposition.
29. **Westfall, P. H. & Young, S. S.** *Resampling-Based Multiple Testing.* Wiley (1993). `[VERIFY_DOI_IN_M6]`  
    - *Manuscript role:* Stratified permutation max-$T$ FWER control in the Rust `weft` discovery scanner.
30. **Knijnenburg, T. A. et al.** *Fewer permutations, more accurate P-values.* **Bioinformatics** 25, i161–i168 (2009). `[VERIFY_DOI_IN_M6]`  
    - *Manuscript role:* Generalized Pareto distribution (GPD) tail-approximation algorithm implemented in `rust/src/gpd.rs`.
31. **Holm, S.** *A simple sequentially rejective multiple test procedure.* **Scandinavian Journal of Statistics** 6, 65–70 (1979). DOI: `10.2307/4615733`  
    - *Manuscript role:* Pre-registered family-wise $\alpha = 0.05$ multiplicity control across all confirmatory tests in `WEFT-Repair` (`27/27`, Phase 3 `11` families) and `WEFT-PolBar`.
32. **Cameron, A. C. & Miller, D. L.** *A practitioner's guide to cluster-robust inference.* **Journal of Human Resources** 50, 317–372 (2015). DOI: `10.3368/jhr.50.2.317`  
    - *Manuscript role:* `CR1` donor/sample cluster-robust variance estimator (`t_{K-1}` small-$K$ degrees of freedom + delete-1 jackknife) guarding against within-donor correlation (`A4-S1`, `T03-S25`).
33. **Schuirmann, D. J.** *A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability.* **Journal of Pharmacokinetics and Biopharmaceutics** 15, 657–680 (1987). `[VERIFY_DOI_IN_M6]`  
    - *Manuscript role:* Two one-sided tests (`TOST`) equivalence procedure with pre-registered margin $|\Delta\gamma| < 0.30$ for `H3` replication-fork independence (`OK-Seq` RFD).
34. **Dwork, C., Feldman, V., Hardt, M., Pitassi, T., Reingold, O. & Roth, A.** *The reusable holdout: preserving validity in adaptive data analysis.* **Science** 349, 636–638 (2015). DOI: `10.1126/science.aaa9375`  
    - *Manuscript role:* Theoretical statistical foundation for adaptive overfitting / "freedman's paradox" / Goodharting during iterative hypothesis search — grounding our Methods §4.1 anti-leakage vault & one-shot `VAL_DEV`/`VAULT_FINAL` governance under AI-assisted hillclimbing.
