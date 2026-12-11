# Higher-order sequence epistasis separates DNA duplex mechanics from post-lesion repair

Oliver J. Rimington

11 December 2026

## Abstract

**Motivation:** Standard 96-channel mutational signatures, additive flanking models, and narrow sequence windows miss long-range context dependencies around point mutations, while unconstrained contingency tables pool duplex DNA stability motifs with directional replication and repair footprints.

**Results:** Combining the fast anchored $4^k$ log-linear scanner weft with a parameter-free reverse-complement symmetry decomposition of pairwise dinucleotide epistasis into orthogonal strand-symmetric (RC-even, 6 df) and strand-polar (RC-odd, 3 df) subspaces isolates duplex energetics from post-lesion synthesis without training data. In external whole-genome tumours, downstream (+2,+3) and upstream (−3,−2) pairwise couplings replicate across six of seven cancer arms, frozen RC-odd templates classify unseen tumours (area under the curve 0.83–0.96 versus 0.49–0.53 for additive controls), and purity-retention tests separate SBS17b and SBS13 from two calibrated synthetic mixture models. Across human germline variants and selection-free trio *de novo* mutations, upstream (−5,−4) epistasis localises to RC-even duplex energetics ($\Delta G^\circ_{37}$, Roll, Twist), whereas downstream (+2,+3) RC-odd context splits transversions from transitions across chromosome 20 (*Z* = +7.05 and +6.95) and distinguishes APOBEC SBS13 C>G from C>A across four cancer cohorts ($\hat\gamma = +0.6375$ in external tumours, $\hat\gamma = +0.6529$ in metastatic POG570; both Holm *p* $\le 1.79 \times 10^{-21}$). Although tumour catalogues share jointly extracted signatures, replication in POG570, normal human epithelium, and yeast *mph1Δ* clones establishes independent biological generality. This downstream asymmetry persists independently of hairpins and remains bounded within ±0.30 across replication strands across all cancer cohorts, including POG570 once a strand-indexing error was corrected.

**Conclusion:** Reverse-complement symmetry separates physical B-DNA mechanics upstream from strand-polar lesion bypass downstream across genomes and kingdoms.

---

## 1. Introduction

Somatic and germline mutagenesis are conventionally summarised by single-base substitution spectra over trinucleotide (±1 bp) contexts [1–3] or parametric models that extend local windows through position-independent additive marginals [4] and sparse higher-order rates over 5-mer to 9-mer contexts [5–9]. These extended-context frameworks improve baseline rate prediction, yet two structural gaps remain when assigning biological mechanism. First, additive and narrow local models overlook epistatic interactions between non-adjacent positions several bases away from the lesion, such as base-paired DNA hairpins or polymerase–template contacts downstream. Second, unconstrained $4^2$ interaction tables (9 degrees of freedom per base pair) pool distinct strand symmetries into one statistic.

Even where studies correlate sequence-dependent DNA shape and intrinsic curvature with genome-wide mutation rates [10–13], they aggregate duplex features without resolving strand-inversion parity. On intact B-DNA duplexes prior to melting, nearest-neighbour stacking free energy ($\Delta G^\circ_{37}$) and symmetric helical parameters (Roll and Twist) are invariant under reverse-complement exchange [10, 11]. By contrast, single-stranded deamination, replication-fork synthesis, base excision, and translesion bypass operate on a polar 5′ → 3′ template–primer junction, inverting across strands. Without an exact operator separating strand-symmetric from strand-polar interactions, duplex stability and directional repair footprints remain mathematically entangled, while pooling additive signatures creates spurious correlations via Simpson's paradox.

Here we pair the fast Rust interaction scanner weft with a parameter-free four-group ($V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$) symmetry decomposition across somatic cancers, human germline genomes, trio *de novo* mutations (DNMs), normal human tissues, and causal yeast knockouts. We organise our findings across an exploratory long-range scan separating APOBEC hairpins from downstream (+2,+3) branching (Fig. 1), out-of-sample pan-signature generalisation and mixture checks across tumour cohorts (Fig. 2), and orthogonal separation of upstream duplex mechanics from downstream repair choice across species and cohorts (Figs 3–5).

---

## 2. Results

### 2.1 Exhaustive context scanning uncovers long-range epistasis and separates APOBEC hairpin targeting from downstream branching

We first scanned a balanced split of open-access PCAWG whole-genome cancers covering ±15 bp around each mutated pyrimidine while excluding immediate ±1 bp neighbours (1,831 donors; Fig. 1a) [2]. Using iterative proportional fitting [14, 15] calibrated with 2,000 stratified Westfall–Young permutations [16] and generalised Pareto tails [17], control-versus-control null screens remained flat across 19 PCAWG cohorts (mean $\lambda_2 = 0.9931$) and 17 external whole-genome sequencing cohorts (zero order-1 or order-2 false hits; Fig. 1a,c).

Across held-out PCAWG donors, 244 of 275 exploratory discovery order-2 pairs (88.7%) and 12 of 12 pure order-3 triples replicated at family-wise error rate below 0.05 (Fig. 1b,c; the order-3 APOBEC triple reflects adjacent hairpin stem pairs rather than a three-body loop-apex coupling). By construction, position-independent order-1 models [4] omit pairwise epistasis, and empirical comparisons highlight complementary scope beyond narrow motifs [5–9]: 237 of 244 confirmed pairs span beyond ±2 bp, 159 reach beyond ±4 bp, and 141 link non-adjacent bases up to 15 bp apart (Fig. 1b,c). In strictly non-overlapping external whole genomes (1,529 tumours, excluding 149 shared PCAWG donors), 252 of 275 PCAWG-confirmed pairs replicated independently (median 16-cell log-odds correlation *r* = 0.9201), whereas clock-like SBS1 versus SBS5 controls yielded zero hits in both cohorts (Fig. 1c). Across 11 mutational processes in external tumours, confirmed maps ranged from 4 to 58 pairs with quantitative effect-size correlation against PCAWG (232 pairs, log-log *r* = 0.908), while POLE exonuclease mutagenesis (SBS10a) restricted all five significant pairs strictly downstream (+2..+6; Extended Data Fig. 1).

Matched background departures at (+2,+3) occur across diverse signatures (including SBS1, SBS5, and SBS40), so the APOBEC bifurcation lies specifically in the stratified 2×2 difference-in-differences contrast comparing SBS2 (C>T) against SBS13 (C>G and C>A) alongside upstream hairpin geometry (Fig. 1b,d–f). Counting contiguous Watson–Crick stems outward from the true closing pair (−3,+1) around the 3-nt loop (−2..0) [18, 19], a single closing pair gave null enrichment, whereas stems of five or more base pairs rose monotonically across held-out PCAWG donors (4.04–4.23×) and external tumours (3.57–4.13×) while SBS5 stayed flat (1.17×; Fig. 1d; Supplementary Table S1). Conversely, restricting 49 hyper-APOBEC external tumours step by step to linear, hairpin-free single-TCA sites preserved the downstream (+2,+3) SBS2-versus-SBS13 divergence ($G^2_{\mathrm{dd}} = 1010.0 \to 161.9$, adjusted *p* = $1.41 \times 10^{-10}$; Fig. 1e; Supplementary Table S1), with near-identical 16-cell patterns between hairpin-free and hairpin targets (*r* = +0.9467 externally, +0.7656 in held-out PCAWG donors). Upstream hairpin geometry therefore drives deamination propensity, whereas downstream (+2,+3) sequence bifurcates substitution outcomes (Fig. 1f).

---

### 2.2 Symmetry decomposition generalises across signatures and tests calibrated additive mixtures

To resolve (+2,+3) and (−3,−2) epistasis without fitted parameters, we orthogonally split the 9-df pairwise log-odds space ($V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$) into a 6-df strand-symmetric subspace (RC-even) and a 3-df strand-polar subspace (RC-odd) (Fig. 2a). Mapping a dinucleotide to its complementary strand maps (G,T) at (+2,+3) onto (A,C) at (−3,−2); on development-set SBS17b T>G mutations, RC-even assigns equal weights to strand partners (−0.16 and −0.16) whereas RC-odd flips sign (−0.29 and +0.29).

We evaluated nested (+2,+3) and (−3,−2) models against single-site additive and pentanucleotide-opportunity baselines across development PCAWG donors, held-out PCAWG donors, and external tumours (Fig. 2b–e; Table 1; Supplementary Table S2). Because this pan-signature screen (Fig. 2) and the somatic biophysical analyses below (Fig. 4) share PCAWG and external tumour catalogues alongside jointly extracted COSMIC v3 signatures [1], they probe complementary properties of overlapping tumour cohorts rather than providing separate APOBEC replications.

In PCAWG development donors, the RC-odd share of interaction variance varied broadly around the isotropic one-third baseline across 31 signature–substitution arms (Fig. 2d). In external tumours (zero nestedness failures across 90 checks), full 9-df class transfer replicated in six of seven arms spanning five signatures (SBS17b, SBS7a at both flanks, SBS13, SBS2, and SBS1; Fig. 2e; Table 1), alongside five of five single-trinucleotide arms and positive SBS5 transfer onto chromosome 20 of 1000 Genomes relative to additive baselines (Supplementary Table S2). Scoring unseen tumours solely on frozen RC-odd templates separated all four tested signature pairs accurately (area under the curve 0.83–0.96 versus 0.49–0.53 for additive zero-odd controls; Fig. 2c; Table 1).

### Table 1 | Pan-signature generalisation, classification and anti-mixture tests in held-out data

| Test class | Signature arm or contrast | Held-out metric (95% CI) | Baseline or ceiling | Outcome |
|---|---|---|---|---|
| Class transfer (9-df gain) | SBS17b T>G at (+2,+3) (160,045 SNVs) | +2,085.41 nats (cosine 0.9996) | Additive baseline (5/5 folds) | Replicated |
| Class transfer (9-df gain) | SBS7a C>T at (+2,+3) / (−3,−2) | +2,260.91 / +1,565.90 nats | Additive baseline (5/5 folds) | Replicated (purity caveats) |
| Class transfer (9-df gain) | SBS13 C>G / SBS2 C>T / SBS1 C>T | +449.92 / +194.01 / +98.78 nats | Additive baseline (5/5 folds) | Replicated |
| Class transfer (non-replication) | SBS40 C>A at (+2,+3) (45,222 SNVs) | +8.20 nats (transfer +13.51) | Adequate power (3/5 folds < 4/5) | Not replicated |
| Anti-mixture purity retention | SBS17b T>G at (+2,+3) (32 samples) | *R* = 1.0473 (1.0205–1.0767) | Ceiling 0.6825 (draws ≤ 0.771) | Replicated (primary anchor) |
| Anti-mixture purity retention | SBS13 C>G at (+2,+3) (57 samples) | *R* = 1.0399 (1.0084–1.0906) | Ceiling 0.7300 (draws ≤ 0.864) | Replicated (APOBEC anchor) |
| Anti-mixture purity retention (downgraded) | SBS2 C>T at (+2,+3) (25 samples) | *R* = 0.9577 (0.8339–1.0454) | Ceiling 0.6514 (draws ≤ 0.843) | Subset of SBS13; CI < max draw |
| Unseen-tumour RC-odd classification | SBS17b vs 5 / 40; SBS13 vs 5; SBS7a vs 2 | AUC = 0.959 / 0.894 / 0.828 / 0.919 | Additive zero-odd ctrl 0.494–0.526 | Replicated (4/4 pairs) |
| Germline transfer above additive model | PCAWG SBS5 → 1000G chr20 (5 classes) | +13.57 to +86.99 nats | > +5.0 nats above additive baseline | Replicated (above M2 only) |

To test whether pairwise signals reflect spurious signature pooling, the purity-retention test compares projected interaction amplitude between moderate ($P \ge 0.70$) and high ($P \ge 0.95$) attribution purity across matched samples against two calibrated synthetic mixture families (Methods 4.3; Fig. 2b; Supplementary Table S2). On external tumours, non-APOBEC SBS17b in gastric and oesophageal cancers cleanly exceeded both its calibrated mixture ceiling and all 32 empirical draws (*R* = 1.0473, 95% CI 1.0205–1.0767 versus ceiling 0.6825; Fig. 2b). Breast-enriched SBS13 similarly exceeded both its ceiling and all 32 synthetic draws (1.0399 versus 0.7300). By contrast, SBS2 (25 samples, every one a subset of the 57 SBS13 samples) had a lower confidence bound of 0.8339 that dipped below the highest synthetic draw (0.8430) and is therefore treated as a coupled subset rather than an independent anchor. Equally informative negative results—including SBS40 non-replication at adequate power (3/5 folds), held-out SBS7a purity loss (0.709), and a non-replicating exploratory polarity correlation (*p* = 0.1134; Fig. 2e)—are summarised in Supplementary Note 1.

---

### 2.3 Strand-symmetric and strand-polar context separate in germline genomes, trio DNMs, and four cancer cohorts

We next tested whether RC-even and RC-odd separate upstream duplex mechanics from downstream mutation-outcome choice across human germline chromosomes, selection-free trio DNMs, and four cancer cohorts (Figs 3–4; Table 2; Supplementary Table S3).

Across 1000 Genomes high-coverage data spanning three disjoint autosomes from the same individuals (chromosomes 22, 18, and 20) [20], two trio DNM catalogues (deCODE 2025, 206,639 SNVs [21]; CEPH 2019, 9,372 SNVs [22]), and 929 PCR-free HGDP genomes on chromosome 21 (310,079 unpolarised variants including 137,694 singletons [23]; Fig. 3b), upstream and downstream epistasis cleanly partitioned into orthogonal channels (Fig. 3a,c–e):

1. Upstream RC-even symmetry and duplex energetics: At both (−5,−4) and (−5,−3), conditional enrichment was dominated by strand-symmetric RC-even rather than RC-odd across all powered germline and DNM cohorts (Fig. 3c; Supplementary Table S3). At (−5,−4), signal concentrated directly onto the fixed 3-df B-DNA energetics statistic $T_3$ ($\Delta G^\circ_{37}$, Roll, Twist) on chromosome 20 ($T_3 = 22.66$, Holm *p* = $4.765 \times 10^{-5}$), deCODE DNMs ($T_3 = 34.64$), and HGDP chromosome 21 ($T_3 = 27.07$), replicating inside HGDP singletons and outside oocyte non-crossover tracts.
2. Downstream RC-odd transition-versus-transversion split: Within non-APOBEC, non-CpG VCN trinucleotides (V = A, C, or G), projecting (+2,+3) contrasts onto the frozen RC-odd template orthogonalised against all six RC-even degrees of freedom separated transversions from transitions across chromosome 20 (C>G versus C>T *Z* = +7.05, C>A versus C>T *Z* = +6.95, Holm *p* $\le 7.49 \times 10^{-12}$), deCODE DNMs, and HGDP singletons (Fig. 3d; Supplementary Table S3). Conversely, C>G versus C>A stayed null (*Z* = +0.27), and deCODE parental 2×2 contrasts showed zero maternal–paternal asymmetry (*p* $\ge 0.83$; Fig. 3e). Small CEPH pedigrees were underpowered (0/4 primary tests) yet aligned directionally across all endpoints (pooled transversions *Z* = +2.88).

In somatic APOBEC mutagenesis, contrasting substitution outcomes of the same cytosine-deamination lesion localised (+2,+3) RC-odd context directly to outcome branching across PCAWG development donors (91), held-out PCAWG donors (81), external tumours (307 samples, 367,933 APOBEC SNVs), and the independent donor-resolved metastatic POG570 cohort (199 retained donors, 296,955 APOBEC SNVs [24]; Fig. 4a,c–d; Table 2). Across all four cohorts, projecting onto the frozen (+2,+3) RC-odd template yielded strong positive estimates for SBS13 C>G versus C>A ($\hat\gamma = +0.9259 \to +0.8242 \to +0.6375$ in external tumours and $+0.6529$ in POG570; Fig. 4c; split-dependent magnitude attenuation noted) while keeping SBS13 C>A versus SBS2 C>T below +0.25 ($+0.1052$ in external tumours, $+0.0630$ in POG570). Conditional 3-df RC-odd and 6-df off-diagonal chi-square tests replicated across all cohorts (Supplementary Table S3). In exploratory development-set cell-line knockouts [25–27], APOBEC3A clones reproduced (+2,+3) through (+6,+7) asymmetry and *UNG2* deletion eliminated transversions, while frozen 1-df projections rescued 1.5–2.67× more hits than unconstrained 9-df tests across *OGG1* and mismatch-repair knockouts alongside elevated *ATP2B4* background controls (Extended Data Fig. 2; Supplementary Table S4).

Because APOBEC enzymes preferentially target lagging-strand replication templates [28–30], we evaluated whether replication-fork directionality modulates conditional (+2,+3) $\gamma$ within equivalence bounds $|\Delta\gamma| < 0.30$ (Fig. 4b,d). Across PCAWG and external tumours, $|\Delta\gamma|$ stayed bounded within ±0.30 despite 1.44–1.54× lagging-strand rate bias (external tumours $\Delta\gamma = -0.0356 \pm 0.0366$, Holm *p* = $5.046 \times 10^{-13}$; held-out PCAWG CI −0.2808 to −0.0006, bounded within ±0.30 rather than zero; Fig. 4d). In POG570, an initial strand assignment carrying a minus-strand indexing error inverted half of the replication assignments, flattening lagging excess (0.992×) and failing equivalence (hollow row in Fig. 4d; Supplementary Note 1). Once corrected, POG570 showed 1.952× pooled constitutive lagging excess (1.55–1.62× individually across IMR90, GM06990, K562, and HeLa S3 [31, 32]) and passed equivalence both constitutively ($\Delta\gamma = -0.0496 \pm 0.0567$, Holm *p* = $9.008 \times 10^{-6}$) and in each individual cell lineage (Fig. 4d; Supplementary Table S3). Steady-state tumour RNA expression showed null correlations with downstream $\hat\gamma$ (Supplementary Table S3).

We also performed two post-hoc sensitivity analyses on these previously evaluated cohorts under pre-specified bounds and attribution rules (Methods 4.5; Supplementary Note 1; Supplementary Table S3). First, enforcing the full pentanucleotide +1 adenine (YTCA versus RTCA [33], correcting an earlier omission of the +1 base in POG570) preserved positive (+2,+3) SBS13 C>G versus C>A asymmetry in both YTCA ($\hat\gamma = +0.8639 \pm 0.0555$, 44 donors) and RTCA ($\hat\gamma = +0.7441 \pm 0.0783$, 44 donors; jackknife difference $+0.0663 \pm 0.0872$, equivalence *p* = 0.00368), as well as C>G versus C>T ($+0.7821$ and $+0.7283$); following Petljak *et al.* [25, 26], we interpret these conservatively as sequence motifs rather than binary enzyme assignments. Second, after verifying canonical transcriptional strand bias in positive controls in external tumours (SBS7a C>T ratio TS/NTS = 0.8035; SBS4 C>A pyrimidine ratio 1.4955), conditional Δγ(TS − NTS) on SBS13 C>G versus C>A remained bounded within ±0.30 in both external tumours ($\Delta\gamma = -0.1498$, 95% CI −0.2849 to −0.0147, Holm equivalence *p* = 0.0147) and POG570 ($\Delta\gamma = -0.0624$, 95% CI −0.2505 to +0.1256, Holm *p* = 0.0133), as did genic-versus-intergenic comparisons (Supplementary Table S3). Like the held-out PCAWG replication-strand interval, the external TS − NTS interval stays strictly inside ±0.30 while just excluding zero, so transcriptional effects are bounded within ±0.30 rather than proven zero, whereas direct SBS13 C>G versus SBS2 C>T TS − NTS differences centred near zero (+0.0421 and +0.0074, *p* $\le 3.18 \times 10^{-11}$). On germline chromosome 20, downstream VCN transversion splitting replicated strongly in intergenic regions (*Z* = +5.65 and +6.30) as well as unambiguous genes (*Z* = +4.19 and +3.91), with non-significant paired 50-kb TS − NTS differences (*p* = 0.054 and 0.410; Supplementary Table S3).

---

### 2.4 The (+2,+3) RC-odd switch is detectable in normal epithelium and transfers into yeast

We next traced (+2,+3) RC-odd asymmetry backward into normal human epithelium (Fig. 5a,d) and *S. cerevisiae* knockouts (Fig. 5b–c,e; Table 2; Supplementary Table S4). In normal small-intestine crypts (Wang 2023, 21 donors, 3/4 tests passing [34]) and normal bladder urothelium (Lawson 2020, 10 donors, 3/4 passing [35]), SBS13 C>G versus C>A and direct C>G versus C>T projections were positive ($\hat\gamma = +0.4152$ and $+0.5334$ for C>G versus C>A; Table 2). However, Lawson relies on 10 donors with exact sign-flip *p* = 0.06445, and Wang failed the C>A-versus-C>T bound (+0.3895) due to SBS18 C>A co-occurrence (C>G:C>A = 1.34:1; Fig. 5a). Among non-APOBEC normal tissues (Fig. 5d), Moore pan-body genomes passed 3/4 tests [36], yet 89.49% of mutations originate from three donors shared with Wang 2023 (effective donor count $K_{\mathrm{eff}} = 2.77$), precluding independent replication or exclusion of germline leakage, while duplex NanoSeq (10,597 SNVs [37]) yielded 0/4 passes.

### Table 2 | Upstream RC-even and downstream RC-odd tests across germline, somatic, normal-tissue and yeast cohorts

| Biological regime and cohort | Focal contrast | *N* / effective clusters | Headline estimate (95% CI) | Holm *p* / outcome |
|---|---|---|---|---|
| Germline 1000G chr20 | (−5,−4) B-DNA 3-df & (−5,−3) 9-df | 785,829 SNVs (1,225 blocks) | $T_3$ = 22.66 / $T_9$ = 105.98 | $4.765 \times 10^{-5}$ / $3.857 \times 10^{-18}$ (Pass) |
| Germline 1000G chr20 | (+2,+3) RC-odd VCN C>G / C>A vs C>T | 1,225 50-kb blocks | *Z* = +7.05 / +6.95 | $5.493 \times 10^{-12}$ / $7.488 \times 10^{-12}$ (Pass) |
| Trio DNMs deCODE 2025 | Upstream RC-even & downstream RC-odd | 206,639 SNVs | $T_3$ = 34.64, $T_9$ = 43.30; *Z* = +2.73, +4.50 | ≤ 0.00635 (4/4 Pass) |
| PCR-free HGDP chr21 | Upstream RC-even & downstream RC-odd | 310,079 SNVs (137k singletons) | $T_3$ = 27.07, $T_9$ = 59.34; *Z* = +4.34, +4.75 | ≤ $1.446 \times 10^{-5}$ (4/4 Pass) |
| Somatic non-PCAWG WGS | APOBEC C>G vs C>A / C>A vs C>T / RFD | 307 samples (78 inf.) | γ = +0.6375 / +0.1052 / Δγ −0.0356 | 5/5 Pass (C>G vs C>A *p* = $5.058 \times 10^{-36}$) |
| Somatic POG570 (corrected indexing) | APOBEC C>G vs C>A / RFD (4 lineages) | 199 donors (48 inf.) | γ = +0.6529 / Δγ −0.0496 | 5/5 Pass (4/5 before correction) |
| Normal Wang / Lawson | APOBEC C>G vs C>A & C>G vs C>T | 21 / 10 donors | +0.4152 / +0.5334 (direct +0.86/+0.74) | 3/4 / 3/4 (Lawson sign-flip *p* = 0.064) |
| Normal Moore / NanoSeq | Germline-spectrum normal somatic | 111,683 (eff. *K* = 2.77) / 10,597 | $T_9$ = 33.23, *Z* = +3.10, +3.02 / $T_3$ = 8.76 | 3/4 (3-donor conc.) / 0/4 |
| Yeast Puzon 2026 *mph1Δ* | TCN C>G vs C>T / C>G vs C>A / vs *ung1Δ* | 29 + 17 clones (100,055 SNVs) | +0.2452 / +0.8099 / +0.1577 | 5/5 Pass (post-Ung1) |
| Yeast Taylor / B-cell AID | AID*/A3G* & Memory B WRC (W = A/T, R = A/G) | 7,274 / 8,771 SNVs | −0.14 (−0.87–0.59) / +0.47 (−5.4–6.4) | 0/2 / 0/3 (inconclusive) |

To test genetic causality across kingdoms, we analysed yeast *mph1Δ* clones expressing human APOBEC alongside *ung1Δ* controls (100,055 SNVs [38]; Fig. 5b,c). Deleting Mph1 shifts abasic-site bypass from error-free template switching to translesion synthesis, boosting C>G and C>A mutations, whereas deleting uracil glycosylase (*ung1Δ*) blocks abasic-site formation and confines mutations to copy-over-uracil C>T events. Across 29 *mph1Δ* clones, frozen human (+2,+3) RC-odd templates transferred positively for both C>G versus C>T ($\hat\gamma = +0.2452$, Holm *p* = 0.00108) and C>G versus C>A ($+0.8099$, Holm *p* = 0.0116), passing all five tests (Fig. 5c; Table 2). Contrasting *mph1Δ* C>G against *ung1Δ* C>T confirmed transfer across the excision boundary ($+0.1577$, Holm *p* = 0.0114), consistent with (+2,+3) context acting downstream of uracil excision, whereas C>T excision controls were null (*p* $\ge 0.134$). Finally, Taylor 2013 yeast AID/A3G (0/2 passes [39]) and Machado 2022 human B-cell AID (0/3 passes [40]) yielded wide confidence intervals spanning the $\gamma \approx 0.25$ detection boundary (Fig. 5c,e), delineating sample-size limits rather than absent biology.

---

## 3. Discussion

Uniting a fast $4^k$ log-linear interaction scanner with parameter-free reverse-complement symmetry decomposition and calibrated mixture tests separates sequence context before lesion formation from sequence-dependent lesion processing. Multi-position couplings reach far past trinucleotide and 5-mer scales (97.1% of PCAWG-confirmed pairs span beyond ±2 bp), classify unseen tumours (AUC 0.83–0.96), and resist two calibrated synthetic mixture models in gastric/oesophageal SBS17b and breast-enriched SBS13 (with SBS2 forming a coupled subset). Splitting the 9-df pairwise table orthogonally reveals a physical division: duplex-symmetric RC-even energetics ($\Delta G^\circ_{37}$, Roll, Twist) govern upstream (−5,−4) context in human germline genomes and trio DNMs, whereas strand-polar RC-odd context governs (+2,+3) outcome branching across four cancer cohorts, normal human epithelium, and *S. cerevisiae* *mph1Δ* clones.

Compared with extended-context parametric models [4–9] and correlative DNA-shape predictors [10–13], the main methodological advance is isolating exact strand-inversion symmetry in closed form without training data. Because 96-channel deconvolution collapses sequential enzymatic steps sharing one trinucleotide (such as TCN), it conflates upstream substrate targeting with downstream repair choice. Dissecting those steps directly shows that: (1) APOBEC3A hairpin stems monotonically increase targeting without dictating substitution outcomes, whereas (+2,+3) RC-odd context distinguishes C>G from C>A and C>T even on linear single-TCA DNA and across both YTCA and RTCA motifs; (2) replication-fork bias (1.44–1.95×) and transcriptional strand modulate lesion exposure while leaving conditional (+2,+3) $\gamma$ bounded within ±0.30 across somatic cohorts; and (3) positive (+2,+3) RC-odd VCN transversion splitting across selection-free human DNMs and intergenic germline DNA indicates a pervasive strand-polar transversion-versus-transition preference in the human germline.

These conclusions carry explicit scope boundaries: the pan-signature and somatic biophysical arms share PCAWG, external non-overlapping tumours, and 1000 Genomes cohorts with jointly extracted COSMIC v3 signatures; mixture checks rest on two calibrated synthetic models and emulated external posteriors; APOBEC magnitude decays between PCAWG, external tumours, POG570, and yeast; YTCA/RTCA and transcription-strand sensitivity tests are post-hoc analyses on previously evaluated cohorts; Moore 2021 calls concentrate in three donors shared with Wang 2023; and low-count CEPH, NanoSeq, Taylor, and Machado cohorts reflect statistical power boundaries rather than negative biology.

---

## 4. Methods

### 4.1 Fast anchored log-linear interaction scanner and hairpin quantification

Mutations centred at canonical pyrimidines (±15 bp window, repeat-masked human genome build 37) are bit-packed and evaluated over single positions, all pairs excluding ±1 bp, and target triples using the compiled Rust weft engine (Code and data availability). Comparing foreground mutations against 1:2 locally matched background controls (±500 bp, matched for trinucleotide context and repeat masking), weft fits lower-order marginals by exact iterative proportional fitting (IPF) [14] and measures higher-order dependence via the Amari Kullback–Leibler divergence $G^2$ [15]. For comparing two mutation classes across trinucleotide strata *S*, stratified $S \times 2 \times 2 \times 4^k$ common-interaction IPF (9 df for pairs) eliminates Simpson pooling bias and defines the difference-in-differences statistic $G^2_{\mathrm{dd}}$, with multiplicity controlled via 1,000–2,000 within-stratum Westfall–Young max-*T* permutations [16] and generalised Pareto tail approximation [17]. Hairpin stems in Fig. 1d count contiguous Watson–Crick pairing outward from closing pair (−3,+1) of loop (−2..0), whereas Fig. 1e contrasts sites lacking pairing at (−4,+2) against stems of two or more base pairs alongside a high-purity ($P \ge 0.95$) linear restriction ladder (Supplementary Table S1).

---

### 4.2 Parameter-free orthogonal symmetry decomposition of $V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$

For any dinucleotide pair relative to the mutated pyrimidine, centred orthogonal contrasts map {A, C, G, T} onto three orthonormal single-base vectors $\mathbb{R}^3$ (purine–pyrimidine, keto–amino, strong–weak), spanning a 9-df two-body interaction space $V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$ orthogonal to all single-base marginals. Reverse-complement exchange $\mathcal{R}: V_4 \to V_4$ swapping $(b_1, b_2) \leftrightarrow (\overline{b_2}, \overline{b_1})$ satisfies $\mathcal{R}^2 = I$, partitioning $V_4$ orthogonally ($b_{\mathrm{odd}}^\top b_{\mathrm{even}} < 6.9 \times 10^{-16}$) into a 6-df strand-symmetric subspace (RC-even, eigenvalue +1) and a 3-df strand-polar subspace (RC-odd, eigenvalue −1). Three RC-even degrees of freedom are spanned directly by empirically fixed SantaLucia nearest-neighbour duplex free energy $\Delta G^\circ_{37}$ [10] and Olson symmetric helical Roll and Twist [11] (excluding strand-polar Shift and Tilt). An orthogonal diagonal split separates same-contrast pairs (3 df) from cross-base off-diagonal pairs (6 df). Across stratified contingency tables, IPF-reweighted score vectors $U \in \mathbb{R}^9$ and Fisher information matrices $I \in \mathbb{R}^{9 \times 9}$ [15] (stabilised at eigenvalue floor $10^{-12}$ and relative cutoff $10^{-3}$) define $T_{\mathrm{sub}} = (P_{\mathrm{sub}} U)^\top (P_{\mathrm{sub}} I P_{\mathrm{sub}})^+ (P_{\mathrm{sub}} U)$ ($T_3$ for B-DNA energetics; $T_9$ for the full 9-df table), while conditional tests orthogonal to a nuisance subspace invert the exact Schur complement of $I$.

---

### 4.3 Bilateral pan-signature modelling, directional attribution, and mixture checks

Across 32 pentanucleotide contexts at (+2,+3) and (−3,−2), counts are normalised against genome-wide pentanucleotide-by-flank opportunity tables (Code and data availability). Nested Poisson log-linear models step from uniform offset (M0), global base composition (M1), and context-specific single-site marginals (M2) up to full pairwise interactions (M3), plus a constrained mixture reference. Out-of-sample replication requires positive held-out log-likelihood gain $\Delta\mathrm{LL}(\mathrm{M3} - \mathrm{M2})$ in at least 4 of 5 cluster folds plus positive frozen-template transfer, while unseen-tumour classification scores held-out directional projection $\gamma_{\mathrm{te}}$ against additive controls sampled from M2 marginals.

For anti-mixture purity retention, matched tumour samples meeting fixed support floors ($M \ge 7$, $K_{\mathrm{eff}} \ge 3.0$) are contrasted between moderate ($P \ge 0.70$) and high ($P \ge 0.95$) posterior purity to compute $R_{\mathrm{proj}} = \alpha_{95}/\alpha_{70}$ with 2,000-replicate cluster bootstrap confidence intervals. Genuine signature context remains invariant ($R_{\mathrm{proj}} \approx 1$), whereas pooling artefact decays ($R_{\mathrm{proj}} < 1$). Two calibrated synthetic mixture families—combining an M2 or opposite-direction contaminant with either RC-even or flat structure matched to observed sample-level contamination—define the null expectation ceiling tested under the lower-bound pass rule (Supplementary Note 1; Supplementary Table S2). Two preserved IPF implementations produce identical symmetry outputs while retaining distinct archived stopping criteria (Code and data availability).

---

### 4.4 Cluster-robust inference, 50-kb block sandwich, equivalence testing, and multiplicity control

Confirmatory somatic directional statistics project cluster-stratified tables onto the frozen PCAWG development (+2,+3) RC-odd unit vector using cluster-robust variance (CR1) [41]:
$$\hat\gamma = \frac{\sum_{k=1}^K s_k}{\sum_{k=1}^K h_k}, \quad \mathrm{SE}_{\mathrm{CR1}}(\hat\gamma) = \frac{\sqrt{\frac{K}{K-1}\sum_{k=1}^K (s_k - \hat\gamma h_k)^2}}{\sum_{k=1}^K h_k},$$
taking $\mathrm{SE} = \max(\mathrm{SE}_{\mathrm{model}}, \mathrm{SE}_{\mathrm{CR1}})$ with Student $t_{K-1}$ degrees of freedom, effective cluster count $K_{\mathrm{eff}} = (\sum h_k)^2 / \sum h_k^2$, and exact $2^K$ ($K \le 20$) or 2,000-draw Monte Carlo sign-flip *p*-values. The reusable inference module enforces relative and floating-point information floors ($h_k > 10^{-12}\max h_k$ and $h_k > 10^{-14}$) so near-zero clusters cannot distort effective sample size. Germline and normal-tissue chromosome scans sum scores across contiguous 50-kb blocks to form sandwich covariance tests robust to linkage disequilibrium and clustering. Replication-strand and post-hoc transcription-strand equivalence use Schuirmann's two one-sided tests (TOST) [42] at symmetric ±0.30 bounds with delete-1 cluster jackknife SEs, and every primary family controls family-wise error at $\alpha = 0.05$ via Holm–Bonferroni [43].

---

### 4.5 Cohorts, held-out design, quality control, and post-hoc sensitivity controls

Development splits (PCAWG discovery donors, 1000 Genomes chromosome 22) were separated from held-out splits (PCAWG held-out donors, external tumours without PCAWG donor overlap, 1000 Genomes chromosomes 18 and 20) and independent validation cohorts (deCODE 2025, CEPH 2019, HGDP chromosome 21, metastatic POG570 WGS, normal epithelium, and yeast knockouts), with templates, outcome contrasts, and equivalence bounds fixed before inspecting held-out data and each tier evaluated once as designed; every miss, exclusion, cohort overlap, and bug correction is recorded in Supplementary Note 1 and Supplementary Table S5. Tumour catalogues [2, 24] were reference-checked against build 37 after excluding overlapping PCAWG donors, low-accuracy deconvolutions (< 0.70), and artefact signatures (> 5% SBS43–60). Germline chromosomes 22, 18, and 20 [20] paired 2:1 local GC- and trinucleotide-matched controls on build 38, while POG570 and four OK-Seq profiles [31, 32] passed zero-mismatch build-37 verification. Normal tissues [34–37], trio DNMs [21, 22], HGDP chromosome 21 [23], yeast knockouts on sacCer3 [38, 39], and B-cell AID on build 37 [40] passed zero-mismatch sequence checks, whereas Petljak 2022 and Zou 2021 knockouts [25, 27] serve strictly as exploratory development benchmarks.

For the post-hoc sensitivity controls (Code and data availability), true pentanucleotide YTCA and RTCA motifs in POG570 enforce adenine at +1 alongside thymine at −1. Transcription-strand (TS versus NTS) annotations use build-matched gene bodies (Ensembl GRCh37 release 87 for external tumours and POG570; GENCODE v46 on build 38 for chromosome 20), excluding any coordinate overlapping both genomic strands as ambiguous dual-strand prior to pyrimidine strand assignment (TS: pyrimidine on the minus strand inside plus-strand genes or the plus strand inside minus-strand genes), and confirming canonical strand polarity on external SBS7a and SBS4 positive controls before evaluating conditional $\Delta\gamma_{\mathrm{TS - NTS}}$ TOST at ±0.30.

---

## Code and data availability

The unified repository (https://github.com/ojr-projects/weft-repair) provides both the compiled Rust weft interaction scanner (`rust/`, `python/weft_cli.py`, demo `examples/run_demo.py`) and the installable weft-repair Python package (`src/weft_repair/`, `scripts/`, `polbar/`, `weft_v1_discovery/`). Core reproducibility utilities include the one-command germline projection runner (`examples/run_germline_projection.py`, reproducing 1000 Genomes chromosome 20 VCN statistics directly from VCF and FASTA inputs) and the post-hoc YTCA/RTCA and transcription-strand control runner (`scripts/p3_posthoc_ytca_and_tcr.py`, outputs in `results/p3_posthoc_ytca_and_tcr.json`). Archived artefacts include the Stage-0 pan-cancer atlas tables (`weft_v1_discovery/results/a1_nonpcawg/`), the primary hairpin-closure table (`weft_v1_discovery/results/second_pass_closure/second_pass_closure.json`), exploratory cell-line knockout benchmarks (`results/v02_petljak_causal_ko.json`, `results/v02_zou2021_lowdf_rescue.json`), symmetry and IPF reference modules (`scripts/weft_phys.py`, `polbar/scripts/weft_phys_ref.py`), bilateral opportunity cache (`polbar/cache/hg19_bilateral_opp_cache.npz`), frozen (+2,+3) unit vector (`results/v01_frozen_dev_sbs2_sbs13_template.json`), and CR1 inference module (`src/weft_repair/inference.py`), alongside automated parity and unit test suites (`scripts/verify_*.py`, `tests/`). Deterministic plotting scripts (`scripts/plot_*.py`) generate all publication figures (`figures/`), and `scripts/build_manuscript_pdf.py` compiles the manuscript.

Supplementary Table S5 maps every plain-language cohort and test label used here to its repository script or identifier. AI-assisted development and author responsibility: statistical implementation was carried out by Gemini Neon, independent statistical and code auditing by Claude Fable 5.2, and figure design and typesetting by Claude Opus 5.5, all under the direction of the author, who takes full responsibility for the analyses and their interpretation.

---

## References

[1] Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* **578**, 94–101. https://doi.org/10.1038/s41586-020-1943-3

[2] ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium (2020). Pan-cancer analysis of whole genomes. *Nature* **578**, 82–93. https://doi.org/10.1038/s41586-020-1969-6

[3] Alexandrov, L. B. et al. (2013). Signatures of mutational processes in human cancer. *Nature* **500**, 415–421. https://doi.org/10.1038/nature12477

[4] Shiraishi, Y. et al. (2015). A simple model-based approach to inferring and visualizing cancer mutation signatures. *PLoS Genet.* **11**, e1005657. https://doi.org/10.1371/journal.pgen.1005657

[5] Zhu, Y., Neeman, T. M., Yap, V. B. & Huttley, G. A. (2017). Statistical methods for identifying sequence motifs affecting point mutations. *Genetics* **205**, 843–856. https://doi.org/10.1534/genetics.116.195677

[6] Aggarwala, V. & Voight, B. F. (2016). An expanded sequence context model broadly explains variability in polymorphism levels across the human genome. *Nat. Genet.* **48**, 349–355. https://doi.org/10.1038/ng.3511

[7] Carlson, J. et al. (2018). Extremely rare variants reveal patterns of germline mutation rate heterogeneity in humans. *Nat. Commun.* **9**, 3753. https://doi.org/10.1038/s41467-018-05936-5

[8] Laursen, R., Maretty, L. & Hobolth, A. (2022). A flexible model-based framework for robust estimation of mutational signatures. *arXiv* arXiv:2207.02677. https://arxiv.org/abs/2207.02677

[9] Laursen, R., Pelizzola, M., Maretty, L. & Hobolth, A. (2026). Integrating opportunities and parametrized signatures for improved mutational processes estimation in extended sequence contexts. *arXiv* arXiv:2604.21662. https://arxiv.org/abs/2604.21662

[10] SantaLucia, J. Jr. (1998). A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. *Proc. Natl Acad. Sci. USA* **95**, 1460–1465. https://doi.org/10.1073/pnas.95.4.1460

[11] Olson, W. K., Gorin, A. A., Lu, X.-J., Hock, L. M. & Zhurkin, V. B. (1998). DNA sequence-dependent deformability deduced from protein–DNA crystal complexes. *Proc. Natl Acad. Sci. USA* **95**, 11163–11168. https://doi.org/10.1073/pnas.95.19.11163

[12] Duan, C., Huan, Q., Chen, X., Wu, S., Carey, L. B. & He, X. (2018). Reduced intrinsic DNA curvature leads to increased mutation rate. *Genome Biol.* **19**, 132. https://doi.org/10.1186/s13059-018-1525-y

[13] Liu, Z. & Samee, M. A. H. (2023). Structural underpinnings of mutation rate variations in the human genome. *Nucleic Acids Res.* **51**, 7184–7197. https://doi.org/10.1093/nar/gkad551

[14] Deming, W. E. & Stephan, F. F. (1940). On a least squares adjustment of a sampled frequency table when the expected marginal totals are known. *Ann. Math. Statist.* **11**, 427–444. https://doi.org/10.1214/aoms/1177731829

[15] Amari, S.-I. (2001). Information geometry on hierarchy of probability distributions. *IEEE Trans. Inf. Theory* **47**, 1701–1711. https://doi.org/10.1109/18.930911

[16] Westfall, P. H. & Young, S. S. (1993). *Resampling-based multiple testing: examples and methods for p-value adjustment*. Wiley, New York. ISBN 978-0-471-55761-6

[17] Knijnenburg, T. A. et al. (2009). Fewer permutations, more accurate P-values. *Bioinformatics* **25**, i161–i168. https://doi.org/10.1093/bioinformatics/btp211

[18] Buisson, R. et al. (2019). Passenger hotspot mutations in cancer driven by APOBEC3A and mesoscale genomic features. *Science* **364**, eaaw2872. https://doi.org/10.1126/science.aaw2872

[19] Langenbucher, A. et al. (2021). An extended APOBEC3A mutation signature in cancer. *Nat. Commun.* **12**, 1602. https://doi.org/10.1038/s41467-021-21891-0

[20] Byrska-Bishop, M. et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* **185**, 3426–3440. https://doi.org/10.1016/j.cell.2022.08.004

[21] Palsson, G. et al. (2025). Complete human recombination maps. *Nature* **639**, 700–707. https://doi.org/10.1038/s41586-024-08450-5

[22] Sasani, T. A. et al. (2019). Large, three-generation human families reveal post-zygotic mosaicism and variability in germline mutation accumulation. *eLife* **8**, e46922. https://doi.org/10.7554/eLife.46922

[23] Bergström, A. et al. (2020). Insights into human genetic variation and population history from 929 diverse genomes. *Science* **367**, eaay5012. https://doi.org/10.1126/science.aay5012

[24] Pleasance, E. et al. (2020). Pan-cancer analysis of advanced patient tumors reveals interactions between therapy and genomic landscapes. *Nat. Cancer* **1**, 452–468. https://doi.org/10.1038/s43018-020-0050-6

[25] Petljak, M. et al. (2022). Mechanisms of APOBEC3 mutagenesis in human cancer cells. *Nature* **607**, 799–807. https://doi.org/10.1038/s41586-022-04972-y

[26] Petljak, M. & Maciejowski, J. (2020). Molecular origins of APOBEC-associated mutations in cancer. *DNA Repair* **94**, 102905. https://doi.org/10.1016/j.dnarep.2020.102905

[27] Zou, X. et al. (2021). A systematic CRISPR screen defines mutational mechanisms underpinning signatures caused by replication errors and endogenous DNA damage. *Nat. Cancer* **2**, 643–657. https://doi.org/10.1038/s43018-021-00200-0

[28] Haradhvala, N. J. et al. (2016). Mutational strand asymmetries in cancer genomes reveal mechanisms of DNA damage and repair. *Cell* **164**, 538–549. https://doi.org/10.1016/j.cell.2015.12.050

[29] Seplyarskiy, V. B. et al. (2016). APOBEC-induced mutations in human cancers are strongly enriched on the lagging DNA strand during replication. *Genome Res.* **26**, 174–182. https://doi.org/10.1101/gr.197046.115

[30] Hoopes, J. I. et al. (2016). APOBEC3A and APOBEC3B preferentially deaminate the lagging strand template during DNA replication. *Cell Rep.* **14**, 1273–1282. https://doi.org/10.1016/j.celrep.2016.01.021

[31] Petryk, N. et al. (2016). Replication landscape of the human genome. *Nat. Commun.* **7**, 10208. https://doi.org/10.1038/ncomms10208

[32] Liu, Y., Wu, X., d'Aubenton-Carafa, Y., Thermes, C. & Chen, C.-L. (2023). OKseqHMM: a genome-wide replication fork directionality analysis toolkit. *Nucleic Acids Res.* **51**, e22. https://doi.org/10.1093/nar/gkac1239

[33] Chan, K. et al. (2015). An APOBEC3A hypermutation signature is distinguishable from the signature of background mutagenesis by APOBEC3B in human cancers. *Nat. Genet.* **47**, 1067–1072. https://doi.org/10.1038/ng.3378

[34] Wang, Y. et al. (2023). APOBEC mutagenesis is a common process in normal human small intestine. *Nat. Genet.* **55**, 246–254. https://doi.org/10.1038/s41588-022-01296-5

[35] Lawson, A. R. J. et al. (2020). Extensive heterogeneity in somatic mutation and selection in the human bladder. *Science* **370**, 75–82. https://doi.org/10.1126/science.aba8347

[36] Moore, L. et al. (2021). The mutational landscape of human somatic and germline cells. *Nature* **597**, 381–386. https://doi.org/10.1038/s41586-021-03822-7

[37] Abascal, F. et al. (2021). Somatic mutation landscapes at single-molecule resolution. *Nature* **593**, 405–410. https://doi.org/10.1038/s41586-021-03477-4

[38] Puzon, A. et al. (2026). Distinct repair processes produce APOBEC-induced deletions, tandem substitutions, and complex mutations in yeast and human cells. *Proc. Natl Acad. Sci. USA* **123**, e2609794123. https://doi.org/10.1073/pnas.2609794123

[39] Taylor, B. J. M. et al. (2013). DNA deaminases induce break-associated mutation showers with implication of APOBEC3B and 3A in breast cancer kataegis. *eLife* **2**, e00534. https://doi.org/10.7554/eLife.00534

[40] Machado, H. E. et al. (2022). Diverse mutational landscapes in human lymphocytes. *Nature* **608**, 724–732. https://doi.org/10.1038/s41586-022-05072-7

[41] Cameron, A. C. & Miller, D. L. (2015). A practitioner's guide to cluster-robust inference. *J. Hum. Resour.* **50**, 317–372. https://doi.org/10.3368/jhr.50.2.317

[42] Schuirmann, D. J. (1987). A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. *J. Pharmacokinet. Biopharm.* **15**, 657–680. https://doi.org/10.1007/BF01068419

[43] Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scand. J. Stat.* **6**, 65–70. https://www.jstor.org/stable/4615733

---

## Supplementary material

### Supplementary Note 1 | Negative results, analytical deviations, and data-processing corrections

To prevent adaptive overfitting across development, held-out, and external analyses, cohort splits (PCAWG discovery versus PCAWG held-out versus external tumours without donor overlap, alongside 1000 Genomes chromosomes 22, 18, and 20), test contrasts, frozen unit vectors, and equivalence bounds were locked before inspecting held-out data, with each evaluation tier executed once as designed. Across the full evaluation ledger, every negative result, analytical deviation, cohort caveat, and data-processing correction is retained alongside replicating claims:

1. Negative pan-signature and correlation results: SBS40 C>A failed to replicate out-of-sample in external tumours (+8.20 nats, 3/5 folds < 4/5 threshold) despite adequate sample size (45,222 SNVs across 203 samples). SBS7a C>T at (−3,−2) lost purity retention in held-out PCAWG donors (*R* = 0.709, below the lower-bound rule refined prior to external testing) and was relegated to diagnostic status, while SBS2 C>T (25 samples, all present inside the 57-sample SBS13 set) had a lower 95% confidence bound (0.8339) below the maximum synthetic draw (0.8430) and is downgraded to a coupled subset rather than an independent second anchor. An exploratory cross-signature rank correlation between RC-odd share and sample-level consistency fell from 0.6214 in PCAWG development donors to 0.3250 (*p* = 0.1134) in held-out PCAWG donors and is not claimed.
2. Underpowered and donor-concentrated normal or AID cohorts: Low-count CEPH 2019 trios (0/4 primary tests at 9,372 DNMs), duplex NanoSeq (0/4 at 10,597 SNVs), Taylor 2013 yeast AID/A3G (0/2 at 7,274 SNVs), and Machado 2022 B-cell AID (0/3 at 8,771 SNVs) fall above the $\gamma \approx 0.25$ detection boundary and remain statistically inconclusive rather than excluding biology. Moore 2021 pan-body laser-microdissected calls pass 3/4 tests yet draw 89.49% of calls from three donors shared with Wang 2023 ($K_{\mathrm{eff}} = 2.77$), preventing independent replication or exclusion of germline leakage; Lawson 2020 rests on 10 donors (exact sign-flip *p* = 0.06445), and Wang 2023 fails the C>A-versus-C>T bound (+0.3895) due to SBS18 C>A admixture.
3. Strand-indexing correction in POG570: The initial POG570 execution inverted minus-strand replication-fork offsets, flattening lagging-strand density bias (0.992×) and failing replication-strand equivalence ($\Delta\gamma = +0.2093 \pm 0.0787$, $p_{\mathrm{TOST}} = 0.125$). After correcting that single indexing offset, lagging bias restored to 1.952× (1.55–1.62× per OK-Seq lineage) and equivalence held constitutively ($\Delta\gamma = -0.0496 \pm 0.0567$) and across all four cell lineages; both initial and corrected runs are displayed together in Fig. 4d and Supplementary Table S3.
4. Post-hoc sensitivity controls: Enforcing the true pentanucleotide +1 adenine (YTCA versus RTCA in POG570), testing build-matched transcription-strand (TS versus NTS) conditional $\Delta\gamma$ TOST at ±0.30, and auditing relative information floors in the reusable CR1 estimator were carried out post hoc on previously evaluated cohorts and are reported separately in Supplementary Table S3 without altering primary confirmatory pass counts.

---

### Supplementary Table S1 | Stage-0 APOBEC closing-pair hairpin stem titration and high-purity linear restriction ladder

| Analysis series | Cohort / rung | L = 0 (baseline) | L = 1 (−3,+1) | L = 2 | L = 3 | L = 4 | L ≥ 5 (or $G^2_{\mathrm{dd}}$) | Notes |
|---|---|---|---|---|---|---|---|---|
| Closing-pair stem titration | Held-out PCAWG SBS2 | 1.00× | 0.98× | 1.49× | 1.86× | 2.56× | 4.23× (3.60–4.98) | 1 pair alone null |
| Closing-pair stem titration | Held-out PCAWG SBS13 | 1.00× | 1.00× | 1.55× | 2.00× | 2.42× | 4.04× (3.40–4.80) | Monotonic stem rise |
| Closing-pair stem titration | External tumours SBS2 | 1.00× | 0.99× | 1.55× | 1.89× | 2.45× | 4.13× (3.69–4.63) | Replicated externally |
| Closing-pair stem titration | External tumours SBS13 | 1.00× | 0.99× | 1.50× | 1.95× | 2.58× | 3.57× (3.17–4.03) | Replicated externally |
| Closing-pair stem titration | External tumours SBS5 control | 1.00× | 1.01× | 1.02× | 1.05× | 1.06× | 1.17× (0.98–1.39) | Flat negative control |
| P ≥ 0.95 restriction ladder | All sites (49 hyper-APOBEC tumours) | — | — | — | — | — | (+2,+3) $G^2_{\mathrm{dd}}$ = 1,010.0 | Adjusted *p* = $4.55 \times 10^{-163}$ |
| P ≥ 0.95 restriction ladder | No closing pair (−3,+1) hairpins | — | — | — | — | — | (+2,+3) $G^2_{\mathrm{dd}}$ = 458.6 | Adjusted *p* = $2.97 \times 10^{-74}$ |
| P ≥ 0.95 restriction ladder | Hairpin-free single-TCA sites | — | — | — | — | — | (+2,+3) $G^2_{\mathrm{dd}}$ = 161.9 | Adjusted *p* = $1.41 \times 10^{-10}$; *r* = 0.83 |

### Supplementary Table S2 | Pan-signature generalisation, classification and anti-mixture tests across development, held-out and external data

| Test category | Arm / contrast | Development donors | Held-out PCAWG donors | External tumours | Notes / status |
|---|---|---|---|---|---|
| Class transfer | SBS17b T>G at (+2,+3) | +2,826.02 (5/5) | +2,594.55 (5/5) | +2,085.41 (5/5; vs mixture null +329.28) | Pass (M3 > M2) |
| Class transfer | SBS7a C>T at (+2,+3) / (−3,−2) | +629.47 / +417.56 | +302.33 / +478.59 | +2,260.91 / +1,565.90 (5/5) | Pass (purity caveats) |
| Class transfer | SBS13 C>G / SBS2 C>T / SBS1 C>T | +148.8 / +52.8 / +55.9 | +115.2 / +62.7 (4/5) / +81.7 | +449.92 / +194.01 / +98.78 (5/5) | Pass (6/7 arms, 5/6 sigs) |
| Class transfer | SBS40 C>A at (+2,+3) | +54.04 (5/5) | +47.72 (5/5) | +8.20 (3/5 folds; N = 45,222) | Non-replication at power |
| Single-trinuc transfer | SBS17b CTT>G (P ≥ 0.70 / 0.95) | +1,764.9 / +1,472.0 | +1,677.1 / +1,188.4 | +1,363.46 / +963.77 (5/5) | Direction > M2 only |
| Single-trinuc transfer | SBS7a TCC>T (+2,+3 / −3,−2); SBS13 TCA>G | +313.6 / +506.4 / +102.4 | +233.2 / +440.2 / +92.9 | +1,354.5 / +1,828.9 / +289.5 | Pass (5/5 arms, 3 contexts) |
| Anti-mixture purity | SBS17b T>G at (+2,+3) (primary rule) | *R* = 1.052 (M=28, Pass) | *R* = 1.049 (M=27, Pass) | *R* = 1.0473 [1.021, 1.077] (M=32) | 20 stomach, 9 eso., 2 br., 2 panc. |
| Anti-mixture purity | SBS13 C>G at (+2,+3) (primary rule) | *R* = 0.984 (M=10, Pass) | *R* = 0.994 (M=7, $K_{\mathrm{eff}}$<3 Fail) | *R* = 1.0399 [1.008, 1.091] (M=57) | 52/58 breast; APOBEC anchor |
| Anti-mixture purity | SBS2 C>T at (+2,+3) (downgraded subset) | *R* = 0.973 (M=6, Floor Fail) | *R* = 0.962 (M=4, Floor Fail) | *R* = 0.9577 [0.834, 1.045] (M=25) | Subset of SBS13; draw ≤ 0.843 |
| Anti-mixture purity | SBS7a C>T at (−3,−2) (demoted) | *R* = 1.168 (base Pass) | *R* = 0.709 (0.536–0.892 Fail) | Diagnostic only (1.057) | Diagnostic after held-out loss |
| Calibration / False-Pass | Synthetic power & false-pass rates | — | — | Power 0.355–1.00; FPR 2.5–6.5% & 0.5–1.0% | Calibration of the pass rule |
| Unseen classification | 4 pairwise RC-odd AUCs vs M2 control | 0.854–0.974 | 0.836–0.933 | 0.828–0.959 vs 0.494–0.526 control | Pass (4/4) |
| Germline transfer | SBS5 → 1000G (C>G/T/A, T>A/G) | +16.0 to +46.9 nats | +32.1 to +123.6 nats | +13.6 to +87.0 nats (T>G vs mixture null −10.8) | Pass (5/5 above M2) |
| Cross-sig corr. | Polarity vs consistency rank corr. | ρ = 0.6214 | ρ = 0.3250 (*p* = 0.1134) | Not tested (not claimed) | Did not replicate |

### Supplementary Table S3 | Germline, trio DNM, four-cohort somatic, replication-strand and post-hoc sensitivity tests

| Cohort and split | Upstream RC-even | Downstream RC-odd | Somatic (+2,+3 / −3,−2 / *T* statistics) | Replication / transcription strand & post-hoc |
|---|---|---|---|---|
| 1000G chr22 (development set) | $T_3$ = 18.49 (RC-even 30.24 > RC-odd 3.45); $T_9$ = 55.28 (53.90 > 7.59) | *Z* = +6.20 / +4.87 (CG vs CA +1.39) | — | — |
| 1000G chr18 (held-out) | $T_3$ = 44.26 (RC-even 58.59 > RC-odd 3.95); $T_9$ = 103.27 (100.85 > 11.91) | *Z* = +6.72 / +8.84 (CG vs CA −1.47) | — | — |
| 1000G chr20 (independent test) | $T_3$ = 22.66 (RC-even 42.18 > RC-odd 7.51); $T_9$ = 105.98 (89.67 > 26.55) | *Z* = +7.05 / +6.95 (CG vs CA +0.27) | — | Genic/intergenic post-hoc: *Z* = +4.19/+5.65 (CG), +3.91/+6.30 (CA); paired TS−NTS *p* ≥ 0.0545 |
| deCODE 2025 DNMs | $T_3$ = 34.64 (RC-even 52.02 > RC-odd 13.00); $T_9$ = 43.30 (42.82 > 3.53) | *Z* = +2.73 / +4.50 (parental 2×2 contrast *p* ≥ 0.83) | — | outside oocyte NCO (+2.29/+3.83) |
| CEPH 2019 DNMs | RC-even > RC-odd (7.98 > 3.24; 4.24 > 1.89; *p* = 1.0 Holm) | *Z* = +1.52 / +1.82 (pooled TV +2.88) | — | 0/4 primary (*N* = 9,372) |
| HGDP 929 chr21 | $T_3$ = 27.07 (31.62 > 3.26; singletons 15.1); $T_9$ = 59.34 (42.48 > 18.31) | *Z* = +4.34 / +4.75 (singletons +2.84 / +2.26) | — | REF→ALT unpolarised |
| PCAWG development (91 donors) | — | — | +0.9259 / −0.1027 / *T* = 253.9, 414.4 | RFD +0.1006 ± 0.0921 (HeLa S3) |
| PCAWG held-out (81 donors) | — | — | +0.8242 / −0.0055 / *T* = 307.5, 408.2 | RFD −0.1407 ± 0.0715 (1.437× lag; CI excl. 0) |
| Non-PCAWG external (307) | — | — | +0.6375 / +0.1052 / *T* = 798.3, 1399.7 | RFD −0.0356 ± 0.0366 (1.54× lag; *p* = $5.05 \times 10^{-13}$) |
| POG570 initial run | — | — | Pass all 4 primary somatic arms | RFD +0.2093 ± 0.0787 (0.992×; $p_{\mathrm{TOST}}$ = 0.125) |
| POG570 corrected rerun | — | — | +0.6529 / +0.0630 / *T* = 815.9, 1211.1 | RFD −0.0496 ± 0.0567 (1.952×; *p* = $9.01 \times 10^{-6}$) |
| POG570 4 OK-Seq lineages | — | — | Legacy YTCN/RTCN +0.693/+0.593; RNA null | IMR90 −0.025 (1.56×), GM06990 +0.077 (1.58×), K562 −0.038 (1.62×), HeLa S3 −0.012 (1.55×) |
| Post-hoc POG570 true YTCA / RTCA (+1 = A) | — | — | YTCA +0.8639 ± 0.0555 (44 donors); RTCA +0.7441 ± 0.0783 (44 donors) | YTCA−RTCA Δγ = +0.0663 ± 0.0872 ($p_{\mathrm{TOST}}$ = 0.00368); C>G/C>T +0.7821 / +0.7283 |
| Post-hoc transcription-strand TOST (TS vs NTS) | Positive controls (external): SBS7a 0.8035; SBS4 1.4955 | — | External CG/CA: TS +0.5668, NTS +0.7435; POG570: TS +0.6833, NTS +0.6903 | Δγ(TS−NTS) −0.1498 [−0.2849, −0.0147] (ext., Holm *p* = 0.0147) / −0.0624 [−0.2505, +0.1256] (POG, *p* = 0.0133); Genic−Intergenic ≤ $3.72 \times 10^{-6}$ |

### Supplementary Table S4 | Normal epithelium, donor concentration, yeast genetics, AID power boundaries and exploratory knockouts

| Dataset / lineage | Sample / donor concentration | Key confirmatory / secondary estimates | Guardrails and interpretation |
|---|---|---|---|
| Wang 2023 small intestine | 57 crypts / 21 donors | C>G vs C>A +0.4152 (*p* = 0.0012); C>A vs C>T +0.3895 (fail); C>G vs C>T +0.8593 | C>G:C>A = 1.34:1 (SBS18 C>A co-occurrence) |
| Lawson 2020 bladder | 17 WGS / 10 donors | C>G vs C>A +0.5334 ($t_9$ *p* = 0.013; sign-flip *p* = 0.06445); C>G vs C>T +0.7446 | C>G:C>A = 6.1:1; fragile sample count (*K* = 10) |
| Moore 2021 pan-body | Top-3 donors 89.49%; $K_{\mathrm{eff}}$ = 2.77 | 3-df B-DNA 6.05 (fail); 9-df (−5,−3) 33.23 (RC-even 27.64 > RC-odd 9.72); RC-odd C>G +3.10; C>A +3.02 | PD28690 (54.4%), PD42565/PD43851 (20.3%), PD43850 (14.8%) shared w/ Wang |
| Abascal 2021 NanoSeq | 67 samples / 37 donors ($K_{\mathrm{eff}}$ = 17.15) | 3-df RC-even $T_3$ = 8.76 (Holm *p* = 0.1304); remaining 3 arms null | 0/4 primary pass; donor-clustered variance non-evaluable (effective clusters ≈ 1) |
| Puzon 2026 yeast | 29 *mph1Δ* / 52 WT / 17 *ung1Δ* clones | C>G/C>T +0.2452; C>G/C>A +0.8099; vs *ung1Δ* +0.1577; C>T controls −0.0530 / −0.0186 | Post-Ung1 directional transfer; (+5,+6) +0.3139 |
| Taylor 2013 / Machado 2022 | 7,274 yeast / 8,771 memory B-cell WRC SNVs | Yeast AID/A3G −0.14 / −0.13; Human B-cell WRC +0.47 [−5.4, +6.4] (secondary −0.14) | Inconclusive power boundary; non-AID VCN replicates |
| Petljak 2022 & Zou 2021 | 194 clones (125k) & 13k matched | REV1-intact +2..+7 *Z* = +3.2..+14.1; SBS18 *Z* = +4.00 | Strictly exploratory development-set benchmark only |

### Supplementary Table S5 | Provenance and traceability: cohort accessions, shared-cohort ledger and repository artefact keys

| Manuscript concept / cohort | Genome and accessions | Repository script, result or identifier key | Notes and shared-cohort linkage |
|---|---|---|---|
| Stage-0 PCAWG 50/50 and hairpin closure | hg19 (1,831 donors: 920/911 split) | `splits/pcawg_v1/`; `weft_v1_discovery/results/second_pass_closure/second_pass_closure.json` | Supersedes `a2_summary.json` stem index via `loop3_from_m3_p1` |
| Pan-signature three-tier suite | hg19 + 1000G (chr22/chr18/chr20) | `polbar/scripts/` & `polbar/results/` (`H1a`–`H4`, `R_proj_matched`, `max_expected_R_proj`) | Shares PCAWG, non-PCAWG, 1000G & COSMIC v3 w/ biophysical arm |
| Biophysical core, three tiers | PCAWG + nonPCAWG + 1000G | `scripts/v03_*.py`, `scripts/v04_*.py`; `results/v0{1,3,4}_*.json` (`H1a`–`H5b`) | Shared cancer & 1000G individuals; germline demo `examples/run_germline_projection.py` |
| Trio DNMs and PCR-free germline | deCODE (GRCh38), CEPH (hg19), HGDP (GRCh38) | `scripts/p3a_germline_dnm_hgdp_confirmatory.py`; `results/p3a_*.json` (`P3-A`) | Independent cohorts; zero reference mismatches |
| Metastatic WGS and multi-lineage OK-Seq | POG570 + IMR90/GM06990/K562/HeLa S3 | `scripts/p3b_pog570_somatic_confirmatory.py`; archived `v1` & `*_v2_strandfix.json` (`P3-B`) | Independent metastatic cohort; strand-indexing fix archived |
| Normal tissues and cross-kingdom yeast | Wang/Lawson/NanoSeq/Moore; Puzon/Taylor/Machado | `scripts/p3{c,e}_*.py`; `results/p3{c,e}_*.json`; `results/p3_posthoc_*.json` | Includes variance-floor & `p3_posthoc_ytca_and_tcr.json` sensitivity checks |
