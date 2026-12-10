# Strand-symmetric and strand-polar sequence context separate DNA duplex energetics from mutation-outcome choice across human tumours, germline genomes and yeast

Oliver J. Rimington

10 December 2026

## Abstract

**Motivation:** Standard 96-channel mutational signatures, additive flanking models, and narrow sequence windows miss most long-range context dependencies around point mutations, while unconstrained contingency tables conflate duplex DNA physics, lesion targeting, post-lesion synthesis, and signature mixing. Without an exact way to separate strand-symmetric from strand-polar context, duplex-stability motifs and directional repair footprints look interchangeable.

**Results:** We combine the fast anchored $4^k$ log-linear scanner weft with a parameter-free symmetry decomposition that splits pairwise dinucleotide epistasis into orthogonal reverse-complement-even (RC-even, 6 df) and reverse-complement-odd (RC-odd, 3 df) subspaces, together with calibrated mixture falsification. In external tumours held out from all model fitting, (+2,+3) and (−3,−2) pairwise interactions replicate in six of seven cancer arms, frozen RC-odd templates classify unseen tumours (area under the curve 0.83–0.96 vs 0.49–0.53 for additive controls), and purity-retention testing refutes calibrated additive mixtures for SBS17b and for coupled SBS13/SBS2. Upstream (−5,−4) germline epistasis aligns with RC-even duplex energetics (ΔG, Roll, Twist), whereas downstream (+2,+3) RC-odd context separates APOBEC SBS13 C>G from SBS13 C>A and SBS2 C>T in external tumours ($\hat\gamma = +0.6375$, Holm $p = 5.058 \times 10^{-36}$). This downstream asymmetry is independent of hairpins and of replication-fork direction ($|\Delta\gamma| < 0.30$ across cancer cohorts, including POG570 once a strand-indexing error was corrected). It is detectable in normal human epithelium and transfers to *Saccharomyces cerevisiae* *mph1Δ* clones, consistent with action after Ung1 uracil excision.

**Conclusion:** Exact reverse-complement symmetry separates DNA duplex energetics upstream of a mutated base from mutation-outcome choice downstream, giving a closed-form, training-free way to dissect sequential mutagenic steps directly from genomic mutation catalogues.

---

## 1. Introduction

Somatic and germline mutagenesis are conventionally summarised by single-base substitution spectra over trinucleotide (±1 bp) contexts [1–3], position-independent additive flanking models [4], or narrow 5-mer (±2 bp) and 7-mer (±3 bp) contingency tables [5–7]. Although expanded local models improve marginal rate prediction, they leave two structural gaps that obscure biological mechanism. First, additive and short-window models miss epistatic interactions between non-adjacent positions, such as base-paired DNA hairpins or directional contacts several bases downstream of a lesion. Second, unconstrained $4^2$ interaction tables (9 degrees of freedom per base pair) pool fundamentally distinct strand symmetries into a single omnibus statistic.

Two symmetries organise sequence epistasis around a mutated pyrimidine (C or T by canonical Watson–Crick representation). On intact double-stranded B-DNA prior to strand separation, sequence-dependent stacking free energy ($\Delta G^\circ$) and symmetric helical stiffness parameters (Roll and Twist) are invariant under reverse-complement exchange [8, 9]. By contrast, single-stranded deamination, replication-fork synthesis, uracil excision, and translesion DNA synthesis operate on a polar template–primer junction (5′ → 3′), breaking reverse-complement symmetry. Without an exact algebraic operator separating strand-symmetric from strand-polar interactions, a downstream directional repair footprint looks mathematically interchangeable with an upstream duplex-stability motif. Mixing two purely additive mutational signatures with different trinucleotide spectra also generates spurious pairwise correlations upon marginal pooling through Simpson's paradox. Establishing genuine higher-order sequence epistasis therefore demands three capabilities together: fast genome-wide discovery of gapped long-range interactions, formal falsification of additive signature mixing, and exact separation of strand-symmetric and strand-polar context components localised by explicit biological contrasts under strict anti-leakage controls.

Here we unite the fast Rust interaction scanner weft with a parameter-free four-group ($V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$) symmetry decomposition across cancer genomes, germline variation, normal tissues, and causal yeast knockouts. We organise the results into three stages: an exploratory discovery scan with external replication (Stage 0; Fig. 1) separating APOBEC hairpin substrate targeting from downstream (+2,+3) outcome branching; pan-signature generalisation and anti-mixture falsification across unseen tumours (Fig. 2); and separation of upstream strand-symmetric duplex energetics from downstream strand-polar outcome choice across human germline genomes, trio *de novo* mutations, four tumour cohorts, normal human epithelium, and *S. cerevisiae* knockouts (Figs 3–5).

---

## 2. Results

### 2.1 Exhaustive context scanning uncovers long-range epistasis and separates APOBEC hairpin targeting from downstream branching

We first performed an exploratory whole-genome scan across a 50/50 donor split of the open-access PCAWG cancer catalogue covering ±15 bp around each mutated pyrimidine while excluding immediate ±1 bp neighbours (1,831 donors; Fig. 1a) [2]. Using exact multi-marginal iterative proportional fitting [10, 11] calibrated by 2,000 stratified Westfall–Young permutations [12] and generalised Pareto tail approximation [13], control-versus-control null screens remained well calibrated across both 19 PCAWG cohorts (mean $\lambda_2 = 0.9931$) and 17 external whole-genome sequencing cohorts (zero order-1 or order-2 false positives; Fig. 1a,c).

Across held-out PCAWG donors, 244 of 275 frozen discovery order-2 pairs (88.7%) and 12 of 12 pure order-3 triples replicated at genome-wide family-wise error rate below 0.05 (Fig. 1b,c; noting that the replicated order-3 APOBEC triple reflects adjacent hairpin stem base pairs rather than a three-body loop-apex interaction). By construction, position-independent order-1 models cannot represent any of those 244 confirmed pairs [4]. Nearly all confirmed pairs extend beyond narrow ±2 bp motif windows (237/244, or 97.1%) [5], 159/244 (65.2%) reach beyond ±4 bp, and 141 link non-adjacent positions up to 15 bp apart (Fig. 1b,c). Across strictly disjoint external tumour whole genomes (1,529 tumours across 29 studies, excluding 149 overlapping PCAWG donors), 252/275 (91.6%) PCAWG-confirmed pairs replicated independently (median 16-cell log-odds correlation *r* = 0.9201), whereas contrasting clock-like SBS1 against SBS5 produced zero differential hits in both PCAWG and external tumours (Fig. 1c). Extending this scan across 11 mutational processes in external tumours, pairwise interaction maps varied from 4 to 58 pairs while effect sizes replicated quantitatively from held-out PCAWG donors (232 matched pairs, log-log *r* = 0.908, median ratio 0.89×), and POLE exonuclease mutagenesis (SBS10a) confined all five significant pairs exclusively downstream (+2..+6) despite bilateral single-position enrichment (Extended Data Fig. 2).

Confirmed (+2,+3) background departures appear not only in APOBEC signatures (SBS2 and SBS13) but also in clock-like SBS1 ($G^2 = 98$), SBS5 ($G^2 = 53$), and SBS40 ($G^2 = 280$) against matched genomic background (Fig. 1b). The signature-specific APOBEC bifurcation therefore lies in the stratified 2×2 difference-in-differences factorial contrast ($G^2_{\mathrm{dd}}$) directly comparing SBS2 (C>T) with SBS13 (C>G and C>A) alongside upstream hairpin geometry (Fig. 1b,d–e). Counting contiguous Watson–Crick stem pairing outward from the true closing pair (−3,+1) of the 3-nt hairpin loop (−2..0, with the target C at position 0; Fig. 1f), a single closing pair gave no enrichment, whereas stems of five or more base pairs produced strong monotonic enrichment for both SBS2 and SBS13 across held-out PCAWG donors and external tumours while SBS5 controls stayed flat (4.04–4.23× in PCAWG vs 1.17× in SBS5; Fig. 1d; Supplementary Table S1) [14, 15]. Conversely, in 49 high-purity hyper-APOBEC external tumours, downstream (+2,+3) divergence remained the top SBS2-versus-SBS13 signal across a like-for-like restriction ladder from all sites ($G^2_{\mathrm{dd}} = 1010.0$) through hairpin-free single-trinucleotide TCA sites alone ($G^2_{\mathrm{dd}} = 161.9$, adjusted *p* = $1.4 \times 10^{-10}$, *r* = 0.83 against the full pattern; Supplementary Table S1). Across the initial APOBEC dissection, targets lacking a stem pair at (−4,+2) shared virtually the same (+2,+3) differential profile as strong hairpins (*r* = +0.9467 in external tumours, *r* = +0.7656 in held-out PCAWG donors; Fig. 1e). Stage 0 therefore establishes a two-stage model in which hairpin recognition is shared upstream while C>T versus C>G/C>A outcome branching is governed downstream independently of hairpins (Fig. 1f), raising two questions addressed next: whether (+2,+3)/(−3,−2) epistasis generalises across mutational processes, and whether it resists additive signature mixing.

---

### 2.2 Symmetry decomposition generalises across signatures and falsifies calibrated additive mixtures

To dissect (+2,+3) and (−3,−2) epistasis without fitted parameters, we orthogonally decompose the 9-df pairwise log-odds interaction space ($V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$, after removing single-position marginals) into a 6-df strand-symmetric subspace (RC-even) and a 3-df strand-polar subspace (RC-odd) (Fig. 2a). Reading a dinucleotide on the complementary DNA strand maps (G,T) at (+2,+3) onto (A,C) at (−3,−2). On exploratory development-set SBS17b T>G interactions illustrating this split (Fig. 2a), RC-even assigns identical values to strand-partner cells (−0.16 and −0.16), whereas RC-odd assigns opposite signs (−0.29 and +0.29).

We built a bilateral pan-signature test suite comparing log-linear models carrying (+2,+3) and (−3,−2) interactions against single-site additive and genomic pentanucleotide-opportunity baselines across nested likelihood, purity-retention, and unseen-tumour classification tests (Fig. 2a–e; Table 1; Supplementary Table S2). Because this pan-signature analysis (Fig. 2) and the biophysical analysis below (Figs 3–4) use the same cohorts—PCAWG development donors, held-out PCAWG donors, and 1,589 external non-PCAWG tumours with zero donor overlap with PCAWG, together with three chromosomes of 1000 Genomes—and inherit jointly extracted COSMIC v3 signatures [1], they dissect complementary properties of overlapping tumour cohorts rather than serving as separate APOBEC replications.

In an exploratory 31-arm atlas of PCAWG development donors (Fig. 2d), the fraction of interaction variance captured by RC-odd varied broadly around the isotropic one-third baseline, with tested signatures spanning both above (SBS17b, SBS7a, SBS13, SBS2) and below one-third (SBS1 and SBS40). In external tumours (with zero nestedness failures across all 90 training checks), full 9-df (+2,+3)/(−3,−2) class transfer replicated in 6 of 7 arms covering 5 of 6 signatures (SBS17b T>G, SBS7a C>T at both +2/+3 and −3/−2, SBS13 C>G, SBS2 C>T, and SBS1 C>T; Fig. 2e; Table 1). Out-of-sample single-trinucleotide transfer replicated in 5 of 5 arms across three contexts (SBS17b CTT>G at two purity cuts, SBS7a TCC>T at both flanks, and SBS13 TCA>G), and frozen PCAWG SBS5 directional templates transferred positively to chromosome 20 of 1000 Genomes across all 5 tested classes (Supplementary Table S2; note chromosome 20 T>G exceeded only the additive baseline, not the constrained mixture null). Isolating the strand-polar RC-odd subspace directly, unseen-tumour classification scored solely by out-of-sample projection onto frozen RC-odd templates estimated in development donors achieved areas under the curve of 0.83–0.96 across all four tested etiology pairs, while matched additive controls with pairwise/RC-odd parameters zeroed stayed near 0.50 (Fig. 2c; Table 1).

### Table 1 | Pan-signature generalisation, anti-mixture and classification tests in held-out data

| Test class | Signature arm or contrast | Held-out metric (95% CI) | Baseline or ceiling | Outcome |
|---|---|---|---|---|
| Class transfer (full 9-df gain) | SBS17b T>G at (+2,+3) (N = 160,045) | +2,085.41 nats (cosine 0.9996) | Additive baseline (5/5 folds) | Replicated |
| Class transfer (full 9-df gain) | SBS7a C>T at (+2,+3) / (−3,−2) (N = 4.75M) | +2,260.91 / +1,565.90 nats | Additive baseline (5/5 folds) | Replicated (purity caveats) |
| Class transfer (full 9-df gain) | SBS13 C>G / SBS2 C>T / SBS1 C>T (N = 172k / 165k / 189k) | +449.92 / +194.01 / +98.78 nats | Additive baseline (5/5 folds) | Replicated |
| Class transfer (non-replication) | SBS40 C>A at (+2,+3) (N = 45,222; 203 samples) | +8.20 nats (transfer +13.51) | Adequate power (3/5 folds < 4/5) | Not replicated |
| Anti-mixture purity retention | SBS17b T>G at (+2,+3) (32 matched samples) | Retention R = 1.0473 (1.0205–1.0767) | Ceiling 0.6825 (draws ≤ 0.771) | Replicated (primary anchor) |
| Anti-mixture purity retention | SBS13 C>G / SBS2 C>T at (+2,+3) (57 / 25 samples) | R = 1.0399 / 0.9577 (CI lo 1.008 / 0.834) | Ceiling 0.730 / 0.651 (≤ 0.864 / 0.843) | Replicated (1 coupled signal) |
| Unseen-tumour RC-odd classification | SBS17b vs SBS5 / SBS40; SBS13 vs 5; SBS7a vs 2 | AUC = 0.959 / 0.894 / 0.828 / 0.919 | Additive zero-odd ctrl 0.494–0.526 | Replicated (4/4 pairs) |
| Germline transfer above additive M2 | PCAWG SBS5 → 1000 Genomes chr20 (5 classes) | +13.57 to +86.99 nats | > +5.0 nats vs additive M2 | Replicated (vs M2 only) |

To falsify the additive signature-mixture null directly, the purity-retention test checks whether restricting matched tumour samples from moderate attribution purity ($P \ge 0.70$) to high purity ($P \ge 0.95$) preserves projected interaction amplitude ($R_{\mathrm{proj}} = \alpha_{95}/\alpha_{70}$) above calibrated nested synthetic mixtures (Fig. 2b). A signature passes when its matched sample counts clear fixed floors and the lower confidence bound of its retention exceeds the calibrated mixture ceiling (Methods 4.4). SBS7a at (−3,−2) lost purity retention in held-out PCAWG donors (0.709) and is treated as diagnostic only. Of the three remaining signatures, PCAWG passes 2/3 in development donors and 1/3 in held-out donors owing to small sample counts, whereas external tumours clear all floors and pass 3/3 (Fig. 2b; Supplementary Table S2). Because SBS2 samples are a subset of the SBS13 cohort, these passes establish two independent signals rather than three:
1. Primary non-APOBEC anchor (SBS17b T>G): Predominantly observed in gastric and oesophageal adenocarcinomas, SBS17b demonstrates that (+2,+3) epistasis is not a signature-mixing artefact outside APOBEC. Across 32 matched samples, observed purity retention (1.0473, 95% CI 1.0205–1.0767) exceeded both the calibrated mixture ceiling (0.6825) and all 32 synthetic mixture draws (maximum draw 0.7714; Fig. 2b).
2. Secondary coupled breast APOBEC signal (SBS13 C>G and SBS2 C>T): SBS13 (57 samples, mostly breast tumours) exceeded its mixture ceiling (1.0399 vs 0.7300), and its strict sample subset SBS2 (25 samples, all present in SBS13) reached 0.9577 against a 0.6514 ceiling with its lower confidence bound (0.8339) sitting just below the largest mixture draw (0.8430; Fig. 2b). Because SBS2 samples are a complete subset of the SBS13 cohort, SBS13 and SBS2 constitute one coupled observation.

These anti-mixture results hold conditional on two calibrated synthetic mixture families (empirical power 0.355–1.00 and false-pass rates of 2.5–6.5% and 0.5–1.0%), COSMIC contamination adjustment, and emulated per-sample posteriors on external tumours (Supplementary Table S2). Equally informative are the negative results: SBS40 C>A did not generalise across cohorts despite adequate power (3/5 folds), SBS7a purity loss in held-out PCAWG donors qualifies the SBS7a-versus-SBS2 classification, and an exploratory cross-signature polarity rank correlation fell from 0.6214 in development donors to 0.3250 (*p* = 0.1134) in held-out donors and is not claimed (Fig. 2e).

---

### 2.3 Strand-symmetric and strand-polar context separate in germline genomes, trio DNMs, and four cancer cohorts

We next tested whether the RC-even/RC-odd split aligns with physical duplex energetics upstream versus mutation-outcome choice downstream across human germline variation, selection-free trio *de novo* mutations (DNMs), and four independent cancer cohorts (Figs 3–4; Table 2; Supplementary Table S3).

Across 1000 Genomes high-coverage data spanning three disjoint autosomes from the same individuals (chromosomes 22, 18, and 20 [16]), two trio DNM catalogues (deCODE 2025, 206,639 SNVs [17]; CEPH 2019, 9,372 SNVs [18]), and 929 PCR-free HGDP genomes on chromosome 21 (310,079 unpolarised variants including 137,694 singletons [19]; Fig. 3b), upstream and downstream epistasis cleanly partitioned into orthogonal symmetry channels (Fig. 3a,c–d):
1. Upstream RC-even symmetry and duplex energetics: At both (−5,−4) and (−5,−3), conditional chi-square enrichment was dominated by strand-symmetric RC-even rather than RC-odd across all powered germline and DNM cohorts (Fig. 3c; Supplementary Table S3). At (−5,−4), signal localised directly to the 3-df B-DNA energetics statistic $T_3$ (SantaLucia $\Delta G^\circ_{37}$ plus Olson Roll and Twist [8, 9]) on 1000 Genomes chromosome 20 ($T_3 = 22.66$, Holm $p = 4.765 \times 10^{-5}$), deCODE DNMs ($T_3 = 34.64$), and HGDP chromosome 21 ($T_3 = 27.07$). This biophysical signature replicated inside HGDP singletons and deCODE mutations outside oocyte non-crossover tracts (Fig. 3c; Supplementary Table S3).
2. Downstream RC-odd transition-versus-transversion split: Within non-APOBEC, non-CpG VCN trinucleotides (V = A, C, or G), projecting (+2,+3) contrasts onto the frozen template orthogonalised against all six RC-even degrees of freedom separated transversions from transitions across chromosome 20 of 1000 Genomes (C>G vs C>T $Z = +7.05$, C>A vs C>T $Z = +6.95$, Holm $p \le 7.488 \times 10^{-12}$), deCODE DNMs, and HGDP singletons (Fig. 3d; Supplementary Table S3). By contrast, C>G versus C>A remained null on chromosome 20 ($Z = +0.27$), and deCODE mother-versus-father 2×2 contrasts showed zero parental asymmetry despite fourfold paternal mutation excess (p ≥ 0.83; Fig. 3e). Small CEPH pedigrees were underpowered (0/4 primary tests) yet aligned directionally across all four endpoints and reached $Z = +2.88$ (*p* = 0.00396) for pooled VCN transversions (Fig. 3c–d; Supplementary Table S3).

In somatic APOBEC mutagenesis, contrasting distinct substitution outcomes of the same cytosine-deamination lesion directly localises (+2,+3) RC-odd context to outcome choice, resolving a lopsided outcome triangle across four cancer cohorts: PCAWG development donors (91), held-out PCAWG donors (81), external non-PCAWG tumours (307 samples, 367,933 APOBEC SNVs), and the independent donor-resolved metastatic POG570 cohort (199 retained donors, 296,955 APOBEC SNVs [20]; Fig. 4a,c–d; Table 2). Across all four cohorts, projecting onto the frozen (+2,+3) RC-odd template yielded strongly positive values for SBS13 C>G versus C>A ($\hat\gamma = +0.9259 \to +0.8242 \to +0.6375$ in non-PCAWG and $+0.6529$ in POG570; Fig. 4c; leading with ~+0.64 from external cohorts given split-dependent magnitude decay) while strictly bounding SBS13 C>A versus SBS2 C>T below +0.25 ($+0.1052$ in non-PCAWG, $+0.0630$ in POG570; consistent with exploratory observations in *REV1*-proficient vs *REV1*-knockout human cell clones [21]). Omnibus conditional tests independently confirmed massive enrichment in both RC-odd given RC-even (798.25 in non-PCAWG, 815.86 in POG570) and off-diagonal given diagonal couplings (1,399.65 and 1,211.12; Supplementary Table S3). In exploratory cell-line knockout benchmarks, APOBEC3A clones reproduced downstream (+2,+3) through (+6,+7) asymmetry and *UNG2* deletion eliminated transversions [21], while frozen 1-df projections rescued 1.5–2.67× more hits than unconstrained 9-df tests across *OGG1* and mismatch-repair knockouts alongside elevated *ATP2B4* background controls [22] (Extended Data Fig. 3; Supplementary Table S4).

Because APOBEC enzymes preferentially target lagging-strand replication templates [23–25], we tested via two one-sided tests whether replication strand modulates conditional (+2,+3) $\gamma$ within equivalence bounds $|\Delta\gamma| < 0.30$ (Fig. 4b,d). Across all cohorts, $|\Delta\gamma|$ stayed tightly bounded within ±0.30 despite 1.44–1.54× lagging-strand excess (non-PCAWG $\Delta\gamma = -0.0356 \pm 0.0366$, Holm $p = 5.046 \times 10^{-13}$; held-out PCAWG donors CI −0.2808 to −0.0006—bounded within ±0.30 rather than zero; Fig. 4d). In POG570, an earlier strand assignment with a minus-strand indexing error inverted half of the OK-Seq assignments, flattening the lagging excess (0.992×) and failing equivalence (hollow row in Fig. 4d; Extended Data Note 1). With corrected indexing, POG570 showed a 1.952× pooled constitutive lagging excess (1.55–1.62× individually in each of IMR90, GM06990, K562, and HeLa S3 [26, 27]) and passed equivalence both constitutively ($\Delta\gamma = -0.0496 \pm 0.0567$, Holm $p = 9.008 \times 10^{-6}$) and in each of the four individual cell lineages (Fig. 4d; Supplementary Table S3). In POG570, SBS13 C>G versus C>A asymmetry replicated in both YTCN and RTCN motifs (Y = C or T; R = A or G [28]) as well as breast and non-breast tumours, whereas matched tumour RNA expression showed null steady-state correlations (Supplementary Table S3).

---

### 2.4 The (+2,+3) RC-odd switch is detectable in normal epithelium and transfers into yeast

We next traced (+2,+3) RC-odd asymmetry backward into histologically normal human epithelium (Fig. 5a,d) and *S. cerevisiae* genetic knockouts (Fig. 5b–c,e; Table 2; Supplementary Table S4). In normal small-intestine crypts (Wang 2023, 21 donors, 3/4 tests passing [29]) and normal bladder urothelium (Lawson 2020, 10 donors, 3/4 passing [30]), SBS13 C>G versus C>A and direct C>G versus C>T projections were positive ($\hat\gamma = +0.4152$ and $+0.5334$ for C>G vs C>A; Table 2). However, Lawson rests on 10 donors with exact sign-flip *p* = 0.06445, and Wang failed the C>A-versus-C>T bound (+0.3895) owing to non-APOBEC SBS18 C>A dilution (C>G:C>A = 1.34:1; Fig. 5a; Supplementary Table S4). Among non-APOBEC normal somatic datasets (Fig. 5d), Moore pan-body laser-microdissected genomes passed 3/4 tests [31], yet 89.49% of raw calls come from three donors shared with Wang 2023 ($K_{\mathrm{eff}} = 2.77$; Supplementary Table S4), precluding independent replication or exclusion of germline leakage. Error-corrected duplex NanoSeq (10,597 SNVs [32]) yielded 0/4 passes under low mutation counts.

### Table 2 | Upstream RC-even and downstream RC-odd tests across germline, somatic, normal-tissue and yeast cohorts

| Biological regime and cohort | Focal contrast | *N* / effective clusters | Headline estimate (95% CI) | Holm *p* / outcome |
|---|---|---|---|---|
| Germline 1000G chr20 | (−5,−4) B-DNA 3-df & (−5,−3) 9-df | 785,829 SNVs (1,225 blocks) | $T_3$ = 22.66 / $T_9$ = 105.98 | $4.765 \times 10^{-5}$ / $3.857 \times 10^{-18}$ (Pass) |
| Germline 1000G chr20 | (+2,+3) RC-odd VCN C>G / C>A vs C>T | 1,225 50-kb blocks | Z = +7.05 / +6.95 | $5.493 \times 10^{-12}$ / $7.488 \times 10^{-12}$ (Pass) |
| Trio DNMs deCODE 2025 | Upstream RC-even & downstream RC-odd | 206,639 SNVs | $T_3$ = 34.64, $T_9$ = 43.30; Z = +2.73, +4.50 | ≤ 0.00635 (4/4 Pass) |
| PCR-free HGDP chr21 | Upstream RC-even & downstream RC-odd | 310,079 SNVs (137k singletons) | $T_3$ = 27.07, $T_9$ = 59.34; Z = +4.34, +4.75 | ≤ $1.446 \times 10^{-5}$ (4/4 Pass) |
| Somatic non-PCAWG WGS | APOBEC C>G vs C>A / C>A vs C>T / RFD | 307 samples (78 inf.) | γ = +0.6375 / +0.1052 / Δγ −0.0356 | 5/5 Pass (C>G vs C>A p = $5.058 \times 10^{-36}$) |
| Somatic POG570 (corrected strand indexing) | APOBEC C>G vs C>A / RFD (4 lineages) | 199 donors (48 inf.) | γ = +0.6529 / Δγ −0.0496 | 5/5 Pass (4/5 before correction) |
| Normal Wang / Lawson | APOBEC C>G vs C>A & C>G vs C>T | 21 / 10 donors | +0.4152 / +0.5334 (direct +0.86/+0.74) | 3/4 / 3/4 (Lawson sign-flip p = 0.064) |
| Normal Moore / NanoSeq | Germline-spectrum normal somatic | 111,683 (eff. K = 2.77) / 10,597 | $T_9$ = 33.23, Z = +3.10, +3.02 / $T_3$ = 8.76 | 3/4 (3-donor conc.) / 0/4 |
| Yeast Puzon 2026 *mph1Δ* | TCN C>G vs C>T / C>G vs C>A / vs *ung1Δ* | 29 + 17 clones (100,055 SNVs) | +0.2452 / +0.8099 / +0.1577 | 5/5 Pass (post-Ung1) |
| Yeast Taylor / B-cell AID | AID*/A3G* & Memory B WRC (W = A/T, R = A/G) | 7,274 / 8,771 SNVs | −0.14 (−0.87–0.59) / +0.47 (−5.4–6.4) | 0/2 / 0/3 (inconclusive) |

To test genetic necessity across kingdoms, we analysed yeast *mph1Δ* clones expressing human APOBEC alongside *ung1Δ* controls (100,055 SNVs [33]; Fig. 5b,c). Deleting the Mph1 helicase shifts abasic-site bypass away from error-free template switching toward error-prone translesion synthesis, increasing C>G and C>A mutations, whereas deleting uracil glycosylase (*ung1Δ*) prevents abasic-site formation and restricts mutations almost entirely to direct copy-over-uracil C>T events (52,847 *ung1Δ* TCN C>T mutations). Across 29 *mph1Δ* clones, frozen human (+2,+3) RC-odd templates transferred positively for both C>G versus C>T ($\hat\gamma = +0.2452$, Holm *p* = 0.001078) and C>G versus C>A ($+0.8099$, Holm *p* = 0.01155), passing all five tests (Fig. 5c; Table 2). Conditional RC-odd ($T = 28.58$) and off-diagonal ($T = 30.33$) tests also replicated, and contrasting *mph1Δ* C>G against *ung1Δ* C>T confirmed transfer across the excision boundary ($+0.1577$, Holm *p* = 0.01142; Supplementary Table S4). Because both transversion arms require Ung1 excision, the C>G-versus-C>A asymmetry is consistent with (+2,+3) context acting downstream of uracil excision, whereas C>T-versus-*ung1Δ* controls showed no detectable excision depletion (*p* ≥ 0.134).

Finally, Taylor 2013 yeast AID/A3G (0/2 passes [34]) and Machado 2022 human B-cell AID cohorts (0/3 passes [35]) produced wide confidence intervals spanning both yeast (+0.245) and human (+0.64) effect sizes (Fig. 5c,e). Plotting confidence-interval half-width against informative mutation count demonstrates that every non-significant cohort sits strictly above the empirical $\gamma \approx 0.25$ detection boundary (Fig. 5e); thus AID, A3G, and NanoSeq results remain inconclusive at their current sample sizes rather than proving absence of downstream epistasis.

---

## 3. Discussion

Combining a fast $4^k$ log-linear interaction scanner with a parameter-free $V_4$ symmetry decomposition and calibrated mixture falsification resolves two longstanding ambiguities in mutational genomics. Sequence dependencies around point mutations extend far past traditional trinucleotide and 5-mer scales (97.1% of PCAWG-confirmed pairs span beyond ±2 bp), classify unseen tumours accurately (AUC 0.83–0.96), and cannot be reduced to pooling artefacts of calibrated additive mixtures—a null refuted independently in non-APOBEC SBS17b and coupled breast SBS13/SBS2. Orthogonally splitting the 9-df pairwise table into RC-even and RC-odd subspaces reveals an exact symmetry split aligning with B-DNA duplex energetics upstream (SantaLucia ΔG, Olson Roll, and Twist at (−5,−4)) and with mutation-outcome choice downstream ((+2,+3) RC-odd across four cancer cohorts, pre-neoplastic human epithelium, and *S. cerevisiae* *mph1Δ* clones).

For mutational signature interpretation and DNA repair biology, conventional 96-channel deconvolution saturates whenever sequential enzymatic steps share one core trinucleotide (such as TCN), conflating upstream substrate selection (APOBEC3A hairpins) with downstream lesion processing (C>T vs C>G/C>A). By providing a closed-form linear invariant separating strand-symmetric from strand-polar coupling without training data, weft-repair enables mechanistic dissection directly from genomic mutation catalogues. Three conclusions emerge: (1) APOBEC3A hairpin stem extension from closing pair (−3,+1) drives targeting monotonically without dictating substitution outcome, while (+2,+3) RC-odd separates C>G from C>A and C>T even on hairpin-free sites; (2) lagging-strand exposure (1.44–1.54× in PCAWG and non-PCAWG cohorts; 1.55–1.62× per OK-Seq lineage and 1.95× pooled constitutive in POG570 after correcting a strand-indexing error) alters lesion abundance while leaving conditional (+2,+3) $\gamma$ bounded within ±0.30; and (3) positive (+2,+3) RC-odd VCN transversion-versus-transition splitting in selection-free human trio DNMs and normal somatic cells reveals a strand-polar (+2,+3) difference between transversions and transitions consistent with, though not by itself establishing, post-lesion polymerase choice in the human germline.

All claims carry explicit scope boundaries: the pan-signature and biophysical arms evaluate shared PCAWG, non-PCAWG, and 1000 Genomes cohorts with jointly extracted COSMIC v3 signatures; anti-mixture testing rests on two single-study anchors tested against two calibrated synthetic mixture families via emulated external posteriors; APOBEC magnitude decays across tumour splits and *S. cerevisiae*; Moore 2021 normal-tissue calls concentrate heavily in three donors shared with Wang 2023; and low-count NanoSeq, CEPH, Taylor, and Machado cohorts reflect statistical detection boundaries rather than negative biology.

---

## 4. Methods

### 4.1 Procedural method derivation, multi-track convergence, and anti-leakage governance

To guard against adaptive overfitting [36], threshold gaming, and selective reporting in AI-assisted statistical derivation, all exploratory hypothesis generation and mathematical refinement across our three converging tracks were quarantined to isolated development splits and synthetic nulls. Validation holdouts, locked external test sets, and follow-up biological extensions remained sealed behind cryptographic SHA256 pre-registrations until an independent read-only auditor verified code, data locks, and clean-tree parity across four sequential audit gates. Complete procedural details, structural anti-leakage controls, audit counts, negative results, and disclosed software corrections are documented in Extended Data Fig. 1 and Extended Data Note 1. Having bounded discovery provenance above, Methods 4.2–4.6 present the mathematical, statistical, and empirical specifications in standard standalone form.

---

### 4.2 Fast anchored log-linear interaction scanner and hairpin quantification

Mutations centred at canonical pyrimidines (±15 bp flanking window, repeat-masked human genome build 37) are bit-packed and evaluated over single positions, all pairs excluding ±1 bp, and target triples via the compiled Rust scanner (Code and data availability). For any offset tuple comparing foreground mutations against 1:2 locally matched background controls (±500 bp, matched for trinucleotide context and repeat masking), weft fits lower-order marginals by exact iterative proportional fitting (IPF) [10] and quantifies excess higher-order dependence via the Amari Kullback–Leibler divergence $G^2$ [11]. Intuitively, $G^2$ isolates the pure multi-position interaction component that cannot be predicted from single-base or lower-order marginals alone. For contrasting two mutation classes across heterogeneous trinucleotide strata *S*, stratified $S \times 2 \times 2 \times 4^k$ common-interaction IPF (9 df for pairs) eliminates Simpson pooling bias and defines the 2×2 difference-in-differences interaction statistic $G^2_{\mathrm{dd}}$, with multiplicity controlled by 1,000–2,000 within-stratum Westfall–Young max-*T* permutations [12] and generalised Pareto tail fitting [13]. Hairpin stem lengths in the primary titration (matching Fig. 1d; artefact archived in Code and data availability) count contiguous Watson–Crick pairing outward from the true closing base pair (−3,+1) of the 3-nt loop (−2..0), whereas the earlier dissection comparison in Fig. 1e contrasts sites without pairing at (−4,+2) against stems of two or more base pairs alongside the high-purity ($P \ge 0.95$) like-for-like hairpin-removal ladder (Supplementary Table S1).

---

### 4.3 Parameter-free orthogonal symmetry decomposition of $V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$

For any dinucleotide pair relative to the mutated pyrimidine, centred contrasts map {A, C, G, T} onto three orthonormal single-base vectors $\mathbb{R}^3$ (purine–pyrimidine, keto–amino, strong–weak), spanning a 9-df two-body interaction space $V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$ strictly orthogonal to all single-base marginals. Reverse-complement exchange $\mathcal{R}: V_4 \to V_4$ swapping $(b_1, b_2) \leftrightarrow (\overline{b_2}, \overline{b_1})$ satisfies $\mathcal{R}^2 = I$, splitting $V_4$ orthogonally ($b_{\mathrm{odd}}^\top b_{\mathrm{even}} < 6.9 \times 10^{-16}$) into a 6-df strand-symmetric eigenspace (RC-even, eigenvalue +1) and a 3-df strand-polar eigenspace (RC-odd, eigenvalue −1). Intuitively, RC-even captures base-pair couplings unchanged when viewing the opposite strand (such as B-DNA stacking and bending), whereas RC-odd captures directional 5′-to-3′ asymmetries inverted across strands. Within RC-even, three degrees of freedom are spanned by empirically fixed SantaLucia nearest-neighbour duplex free energy $\Delta G^\circ_{37}$ [8] and Olson symmetric helical Roll and Twist [9] (excluding Shift and Tilt, which are strand-polar). An alternative orthogonal split separates same-contrast diagonal pairs (3 df) from off-diagonal cross-base pairs (6 df).

Given two mutation classes stratified across clusters or genomic blocks, IPF-reweighted score vectors $U \in \mathbb{R}^9$ and Fisher information matrices $I \in \mathbb{R}^{9 \times 9}$ [11] (stabilised by a pre-pseudoinverse eigenvalue floor of $10^{-12}$ and relative cutoff $10^{-3}$; Code and data availability) yield subspace statistics $T_{\mathrm{sub}} = (P_{\mathrm{sub}} U)^\top (P_{\mathrm{sub}} I P_{\mathrm{sub}})^+ (P_{\mathrm{sub}} U)$—specifically $T_3$ on the 3-df B-DNA energetics basis and $T_9$ on the full 9-df pairwise table—while conditional tests orthogonal to a nuisance subspace invert the exact Schur complement of $I$.

---

### 4.4 Bilateral pan-signature modelling, directional attribution, and mixture oracles

In the pan-signature framework, counts across 32 pentanucleotide contexts at (+2,+3) and (−3,−2) are normalised against precomputed human genome pentanucleotide-by-flank opportunity tables (Code and data availability). Nested Poisson log-linear models step from uniform offset (M0), global base composition (M1), and context-specific single-site marginals (M2) up to full pairwise interactions (M3), plus a constrained mixture null reference. Out-of-sample replication requires positive held-out log-likelihood gain $\Delta\mathrm{LL}(\mathrm{M3} - \mathrm{M2})$ in at least 4 of 5 cluster folds plus positive frozen-template transfer, and unseen-tumour attribution scores tumours by held-out directional projection $\gamma_{\mathrm{te}}$ against additive controls generated by sampling directly from M2 marginals.

For anti-mixture purity-retention falsification, matched tumour samples meeting locked support floors ($M \ge 7$, $K_{\mathrm{eff}} \ge 3.0$) are evaluated at moderate ($P \ge 0.70$) and high ($P \ge 0.95$) attribution purity to compute $R_{\mathrm{proj}} = \alpha_{95}/\alpha_{70}$ with 2,000-replicate cluster bootstrap confidence intervals. Intuitively, genuine higher-order context dependence of a signature remains invariant as contaminating signatures drop away ($R_{\mathrm{proj}} \approx 1$), whereas spurious pairwise structure generated solely by pooling additive mixtures decays toward zero as purity increases ($R_{\mathrm{proj}} < 1$). Two calibrated synthetic mixture families—combining an additive M2 or opposite-direction contaminant with either RC-even or flat structure matched to observed contamination levels via numerical root-finding—define the null expectation ceiling tested under the locked lower-bound criterion (Code and data availability). Two frozen implementations of the IPF solver produce identical directional symmetry outputs while preserving distinct archived convergence stopping rules to maintain locked binary checksums (Code and data availability).

---

### 4.5 Cluster-robust inference, 50-kb block sandwich, equivalence testing, and multiplicity control

Confirmatory somatic directional statistics project cluster-stratified tables onto the frozen development-set (+2,+3) RC-odd unit vector (Code and data availability) via cluster-robust variance (CR1) [37]:
$$\hat\gamma = \frac{\sum_{k=1}^K s_k}{\sum_{k=1}^K h_k}, \quad \mathrm{SE}_{\mathrm{CR1}}(\hat\gamma) = \frac{\sqrt{\frac{K}{K-1}\sum_{k=1}^K (s_k - \hat\gamma h_k)^2}}{\sum_{k=1}^K h_k},$$
taking $\mathrm{SE} = \max(\mathrm{SE}_{\mathrm{model}}, \mathrm{SE}_{\mathrm{CR1}})$ with Student $t_{K-1}$ degrees of freedom, effective cluster count $K_{\mathrm{eff}} = (\sum h_k)^2 / \sum h_k^2$, and exact $2^K$ ($K \le 20$) or 2,000-draw Monte Carlo sign-flip *p*-values. The reusable inference module (Code and data availability) enforces relative and floating-point information floors ($h_k > 10^{-12}\max h_k$ and $h_k > 10^{-14}$) so near-zero clusters cannot corrupt effective sample size, with post-hoc sensitivity checks archived without modifying pre-committed outputs. Germline and normal-tissue chromosome scans aggregate scores across contiguous 50-kb blocks to obtain sandwich covariance statistics robust to linkage disequilibrium and mutational clustering. Replication-strand equivalence uses Schuirmann's two one-sided tests (TOST) [38] with ±0.30 equivalence bounds and delete-1 cluster jackknife SEs, and every confirmatory family applies Holm–Bonferroni multiplicity control at family-wise $\alpha = 0.05$ [39].

---

### 4.6 Cohorts, quality control, and shared-cohort accounting

Cohort builds, sample counts, quality-control exclusions, external data accessions, shared-cohort disclosures, and the complete plain-language-to-repository artefact mapping are detailed in Supplementary Table S5. Briefly, PCAWG [2] and external non-PCAWG tumour catalogues were reference-base checked against human genome build 37 with cross-cohort donor overlaps, low-accuracy deconvolutions (below 0.70), and artefact signatures (SBS43–60 above 5%) excluded prior to analysis. Germline chromosomes 22, 18, and 20 of 1000 Genomes [16] were paired with 2:1 local GC- and trinucleotide-matched controls, while metastatic POG570 WGS [20] and four OK-Seq replication-fork profiles [26, 27] were reference-verified with zero mismatches. Normal epithelium (Wang 2023, Lawson 2020, Moore 2021 minus small intestine, and NanoSeq) [29–32], selection-free trio DNMs (deCODE 2025, CEPH 2019) [17, 18], HGDP chromosome 21 [19], and yeast knockouts (Puzon 2026 and Taylor 2013 on sacCer3 [33, 34], plus Machado 2022 B-cell AID on build 37 [35]) all passed zero-mismatch sequence verification. Finally, Petljak 2022 and Zou 2021 knockouts remain strictly fenced as exploratory development-set benchmarks [21, 22].

---

## Code and data availability

The unified repository (https://github.com/ojr-projects/weft-repair) distributes both the compiled Rust weft discovery engine (`rust/`, verified via `cargo test --release` with 10 unit and 3 CLI integration tests; Python wrapper `python/weft_cli.py`; 0.21-s demo `examples/run_demo.py`) and the installable weft-repair Python package (`src/weft_repair/`, `scripts/`, `polbar/`, `weft_v1_discovery/`). Core archived artefacts include the Stage-0 external pan-cancer atlas tables (`weft_v1_discovery/results/a1_nonpcawg/{wgs_dd,wes_dd,wgs_scan}/`), the primary hairpin-closure table (`weft_v1_discovery/results/second_pass_closure/second_pass_closure.json`), exploratory human-cell knockout benchmarks (`results/v02_petljak_causal_ko.json`, `results/v02_zou2021_lowdf_rescue.json`), symmetry operator and preserved pan-signature IPF reference implementations (`scripts/weft_phys.py`, `polbar/scripts/weft_phys_ref.py`), human genome bilateral opportunity cache (`polbar/cache/hg19_bilateral_opp_cache.npz`), pre-registered pan-signature locked test protocol (`polbar/splits/VAULT_FINAL_PREREG.md`), frozen (+2,+3) unit vector (`results/v01_frozen_dev_sbs2_sbs13_template.json`), reusable CR1 inference module (`src/weft_repair/inference.py`), and post-hoc variance-floor audit (`results/p3_posthoc_audit4_repro.json`). Four standalone verifiers enforce cryptographic checksums, numerical finiteness, and manuscript-to-JSON parity totaling 426 automated checks (`scripts/verify_vault_final_parity.py` 57/57, `scripts/verify_audit1_pass2_parity.py` 105/105, `scripts/verify_phase3_parity.py` 179/179, `scripts/verify_polbar_archive_parity.py` 85/85) alongside 32 unit and integration suite tests (13 Rust plus 19 Python tests in `tests/`). Deterministic plotting scripts (`scripts/plot_fig1_discovery.py` through `scripts/plot_fig5_normal_yeast.py`, `scripts/plot_edfig1_governance.py`, `scripts/plot_edfig2_pancancer_atlas.py`, and `scripts/plot_edfig3_exploratory_ko.py`) regenerate all main and Extended Data figures (`figures/`), and `scripts/build_manuscript_pdf.py` typesets this manuscript. Provenance records and upstream prioritisation archives are preserved under `docs/audit/` and `docs/provenance/`.

Supplementary Table S5 maps every plain-language cohort, split, and test name used in this manuscript to its repository script, result file, or identifier key. AI-assisted development: statistical implementation was carried out by an AI implementer (Gemini Neon), independent read-only statistical and code auditing by a separate model family (Claude Fable), and figure design and typesetting by Claude Opus, all under the direction of the author, who takes full responsibility for the analyses and their interpretation (Extended Data Fig. 1; Extended Data Note 1).

---

## References

[1] Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* **578**, 94–101. https://doi.org/10.1038/s41586-020-1943-3

[2] ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium (2020). Pan-cancer analysis of whole genomes. *Nature* **578**, 82–93. https://doi.org/10.1038/s41586-020-1969-6

[3] Alexandrov, L. B. et al. (2013). Signatures of mutational processes in human cancer. *Nature* **500**, 415–421. https://doi.org/10.1038/nature12477

[4] Shiraishi, Y. et al. (2015). A simple model-based approach to inferring and visualizing cancer mutation signatures. *PLoS Genet.* **11**, e1005657. https://doi.org/10.1371/journal.pgen.1005657

[5] Zhu, Y., Neeman, T. M., Yap, V. B. & Huttley, G. A. (2017). Statistical methods for identifying sequence motifs affecting point mutations. *Genetics* **205**, 843–856. https://doi.org/10.1534/genetics.116.195677

[6] Aggarwala, V. & Voight, B. F. (2016). An expanded sequence context model broadly explains variability in polymorphism levels across the human genome. *Nat. Genet.* **48**, 349–355. https://doi.org/10.1038/ng.3511

[7] Carlson, J. et al. (2018). Extremely rare variants reveal patterns of germline mutation rate heterogeneity in humans. *Nat. Commun.* **9**, 3753. https://doi.org/10.1038/s41467-018-05936-5

[8] SantaLucia, J. Jr. (1998). A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. *Proc. Natl Acad. Sci. USA* **95**, 1460–1465. https://doi.org/10.1073/pnas.95.4.1460

[9] Olson, W. K., Gorin, A. A., Lu, X.-J., Hock, L. M. & Zhurkin, V. B. (1998). DNA sequence-dependent deformability deduced from protein–DNA crystal complexes. *Proc. Natl Acad. Sci. USA* **95**, 11163–11168. https://doi.org/10.1073/pnas.95.19.11163

[10] Deming, W. E. & Stephan, F. F. (1940). On a least squares adjustment of a sampled frequency table when the expected marginal totals are known. *Ann. Math. Statist.* **11**, 427–444. https://doi.org/10.1214/aoms/1177731829

[11] Amari, S.-I. (2001). Information geometry on hierarchy of probability distributions. *IEEE Trans. Inf. Theory* **47**, 1701–1711. https://doi.org/10.1109/18.930911

[12] Westfall, P. H. & Young, S. S. (1993). *Resampling-based multiple testing: examples and methods for p-value adjustment*. Wiley, New York. ISBN 978-0-471-55761-6

[13] Knijnenburg, T. A. et al. (2009). Fewer permutations, more accurate P-values. *Bioinformatics* **25**, i161–i168. https://doi.org/10.1093/bioinformatics/btp211

[14] Buisson, R. et al. (2019). Passenger hotspot mutations in cancer driven by APOBEC3A and mesoscale genomic features. *Science* **364**, eaaw2872. https://doi.org/10.1126/science.aaw2872

[15] Langenbucher, A. et al. (2021). An extended APOBEC3A mutation signature in cancer. *Nat. Commun.* **12**, 1602. https://doi.org/10.1038/s41467-021-21891-0

[16] Byrska-Bishop, M. et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* **185**, 3426–3440. https://doi.org/10.1016/j.cell.2022.08.004

[17] Palsson, G. et al. (2025). Complete human recombination maps. *Nature* **639**, 700–707. https://doi.org/10.1038/s41586-024-08450-5

[18] Sasani, T. A. et al. (2019). Large, three-generation human families reveal post-zygotic mosaicism and variability in germline mutation accumulation. *eLife* **8**, e46922. https://doi.org/10.7554/eLife.46922

[19] Bergström, A. et al. (2020). Insights into human genetic variation and population history from 929 diverse genomes. *Science* **367**, eaay5012. https://doi.org/10.1126/science.aay5012

[20] Pleasance, E. et al. (2020). Pan-cancer analysis of advanced patient tumors reveals interactions between therapy and genomic landscapes. *Nat. Cancer* **1**, 452–468. https://doi.org/10.1038/s43018-020-0050-6

[21] Petljak, M. et al. (2022). Mechanisms of APOBEC3 mutagenesis in human cancer cells. *Nature* **607**, 799–807. https://doi.org/10.1038/s41586-022-04972-y

[22] Zou, X. et al. (2021). A systematic CRISPR screen defines mutational mechanisms underpinning signatures caused by replication errors and endogenous DNA damage. *Nat. Cancer* **2**, 643–657. https://doi.org/10.1038/s43018-021-00200-0

[23] Haradhvala, N. J. et al. (2016). Mutational strand asymmetries in cancer genomes reveal mechanisms of DNA damage and repair. *Cell* **164**, 538–549. https://doi.org/10.1016/j.cell.2015.12.050

[24] Seplyarskiy, V. B. et al. (2016). APOBEC-induced mutations in human cancers are strongly enriched on the lagging DNA strand during replication. *Genome Res.* **26**, 174–182. https://doi.org/10.1101/gr.197046.115

[25] Hoopes, J. I. et al. (2016). APOBEC3A and APOBEC3B preferentially deaminate the lagging strand template during DNA replication. *Cell Rep.* **14**, 1273–1282. https://doi.org/10.1016/j.celrep.2016.01.021

[26] Petryk, N. et al. (2016). Replication landscape of the human genome. *Nat. Commun.* **7**, 10208. https://doi.org/10.1038/ncomms10208

[27] Liu, Y., Wu, X., d'Aubenton-Carafa, Y., Thermes, C. & Chen, C.-L. (2023). OKseqHMM: a genome-wide replication fork directionality analysis toolkit. *Nucleic Acids Res.* **51**, e22. https://doi.org/10.1093/nar/gkac1239

[28] Chan, K. et al. (2015). An APOBEC3A hypermutation signature is distinguishable from the signature of background mutagenesis by APOBEC3B in human cancers. *Nat. Genet.* **47**, 1067–1072. https://doi.org/10.1038/ng.3378

[29] Wang, Y. et al. (2023). APOBEC mutagenesis is a common process in normal human small intestine. *Nat. Genet.* **55**, 246–254. https://doi.org/10.1038/s41588-022-01296-5

[30] Lawson, A. R. J. et al. (2020). Extensive heterogeneity in somatic mutation and selection in the human bladder. *Science* **370**, 75–82. https://doi.org/10.1126/science.aba8347

[31] Moore, L. et al. (2021). The mutational landscape of human somatic and germline cells. *Nature* **597**, 381–386. https://doi.org/10.1038/s41586-021-03822-7

[32] Abascal, F. et al. (2021). Somatic mutation landscapes at single-molecule resolution. *Nature* **593**, 405–410. https://doi.org/10.1038/s41586-021-03477-4

[33] Puzon, A. et al. (2026). Distinct repair processes produce APOBEC-induced deletions, tandem substitutions, and complex mutations in yeast and human cells. *Proc. Natl Acad. Sci. USA* **123**, e2609794123. https://doi.org/10.1073/pnas.2609794123

[34] Taylor, B. J. M. et al. (2013). DNA deaminases induce break-associated mutation showers with implication of APOBEC3B and 3A in breast cancer kataegis. *eLife* **2**, e00534. https://doi.org/10.7554/eLife.00534

[35] Machado, H. E. et al. (2022). Diverse mutational landscapes in human lymphocytes. *Nature* **608**, 724–732. https://doi.org/10.1038/s41586-022-05072-7

[36] Dwork, C. et al. (2015). The reusable holdout: preserving validity in adaptive data analysis. *Science* **349**, 636–638. https://doi.org/10.1126/science.aaa9375

[37] Cameron, A. C. & Miller, D. L. (2015). A practitioner's guide to cluster-robust inference. *J. Hum. Resour.* **50**, 317–372. https://doi.org/10.3368/jhr.50.2.317

[38] Schuirmann, D. J. (1987). A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. *J. Pharmacokinet. Biopharm.* **15**, 657–680. https://doi.org/10.1007/BF01068419

[39] Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scand. J. Stat.* **6**, 65–70. https://www.jstor.org/stable/4615733

---

## Extended Data

### Extended Data Note 1 | Procedural AI-assisted derivation, adversarial auditing and anti-leakage governance

Because modern quantitative genomics pairs human hypotheses with iterative computational estimator search, we record how our operators were derived rather than presenting them as fully formed (Extended Data Fig. 1). Starting from the human principal investigator's initial biophysical hypotheses and the anchored $4^k$ log-linear scanner prototype, an AI implementer iteratively refined statistical estimators strictly inside isolated development sets and synthetic null calibrations across three initially separate tracks: exploratory motif discovery, duplex-versus-repair symmetry decomposition, and pan-signature anti-mixture testing (prioritisation archives in Code and data availability). Because independent refinement on the repair and pan-signature tracks converged onto the exact same parameter-free $V_4 = \mathbb{R}^3 \otimes \mathbb{R}^3$ symmetry decomposition on overlapping cohorts, the three tracks were consolidated into one release before drafting.

AI-assisted refinement raises legitimate concerns over adaptive data analysis [36], fragile *ad hoc* metrics, threshold gaming on leaked validation data, and selective suppression of negative results or bugs. Five auditable controls address each failure mode (Extended Data Fig. 1):

1. Sealed multi-split vaults and cryptographic pre-registration: Exploratory refinement stayed strictly confined inside isolated development sets and synthetic nulls. Validation holdouts, locked external test sets, and all four follow-up biological extension studies remained uninspected behind pre-committed protocols pinning script SHA256 digests, input checksums, and single-execution run guards (two lower-priority or assay-incompatible candidate extensions—lesion-intermediate sequencing deferred by the investigator for raw-assay realignment friction and scope control, and bacterial/long-horizon mismatch repair—remained unexecuted).

2. Independent read-only adversarial auditing: Across three sequential pre-unseal read-only audit gates (64 directives, 21 blocking) plus a post-promotion biological-extension audit gate (11 directives, 3 blocking), an independent auditor model family inspected frozen archives and unedited logs without edit permissions, halting progression until all 75 formal directives (24 blocking fixes, four investigator-authorised scope waivers) passed bit-for-bit clean-tree SHA256 reproduction alongside 19 earlier exploratory-stage checks.

3. Anti-sandbagging ledger of misses, withdrawals, and bugs: Every negative result, rule tightening, withdrawal, and post-unblinding software bug remains committed verbatim, including the withdrawn cross-signature correlation test, SBS40 non-replication at adequate power, SBS7a purity non-retention and rule tightening between validation and final testing, the initial POG570 replication-strand failure alongside its single-bug corrected rerun, underpowered cohorts (CEPH, NanoSeq, Taylor, Machado), Moore donor concentration, and post-hoc variance-floor sensitivity checks.

4. Parameter-free algebra, realistic calibration, and deterministic parity: Once selected on development data, the symmetry operator contains zero learned parameters, is validated against matched synthetic nulls and oracle-fail controls, and is locked to automated parity suites linking every manuscript table and checksum directly to disk (Code and data availability).

5. Explicit shared-cohort accounting: Overlapping cohorts (PCAWG, non-PCAWG, and 1000 Genomes) and jointly extracted COSMIC v3 signature provenance between the pan-signature and biophysical arms are disclosed in Supplementary Table S5, so convergent results across tracks are not misread as independent APOBEC replications.

---

## Supplementary material

### Supplementary Table S1 | Stage-0 APOBEC closing-pair hairpin stem titration and high-purity linear restriction ladder

| Analysis series | Cohort / rung | L = 0 (baseline) | L = 1 (−3,+1) | L = 2 | L = 3 | L = 4 | L ≥ 5 (or $G^2_{\mathrm{dd}}$) | Notes |
|---|---|---|---|---|---|---|---|---|
| Closing-pair stem titration | Held-out PCAWG SBS2 | 1.00× | 0.98× | 1.49× | 1.86× | 2.56× | 4.23× (3.60–4.98) | 1 pair alone null |
| Closing-pair stem titration | Held-out PCAWG SBS13 | 1.00× | 1.00× | 1.55× | 2.00× | 2.42× | 4.04× (3.40–4.80) | Monotonic stem rise |
| Closing-pair stem titration | External tumours SBS2 | 1.00× | 0.99× | 1.55× | 1.89× | 2.45× | 4.13× (3.69–4.63) | Replicated externally |
| Closing-pair stem titration | External tumours SBS13 | 1.00× | 0.99× | 1.50× | 1.95× | 2.58× | 3.57× (3.17–4.03) | Replicated externally |
| Closing-pair stem titration | External tumours SBS5 control | 1.00× | 1.01× | 1.02× | 1.05× | 1.06× | 1.17× (0.98–1.39) | Flat negative control |
| P ≥ 0.95 restriction ladder | All sites (49 hyper-APOBEC tumours) | — | — | — | — | — | (+2,+3) $G^2_{\mathrm{dd}}$ = 1,010.0 | Adjusted p = $4.55 \times 10^{-163}$ |
| P ≥ 0.95 restriction ladder | No closing pair (−3,+1) hairpins | — | — | — | — | — | (+2,+3) $G^2_{\mathrm{dd}}$ = 458.6 | Adjusted p = $2.97 \times 10^{-74}$ |
| P ≥ 0.95 restriction ladder | Hairpin-free single-TCA sites | — | — | — | — | — | (+2,+3) $G^2_{\mathrm{dd}}$ = 161.9 | Adjusted p = $1.4 \times 10^{-10}$; r = 0.83 |

### Supplementary Table S2 | Pan-signature generalisation, classification and anti-mixture tests across development, held-out and external data

| Test category | Arm / contrast | Development donors | Held-out PCAWG donors | External tumours | Notes / status |
|---|---|---|---|---|---|
| Class transfer | SBS17b T>G at (+2,+3) | +2,826.02 (5/5) | +2,594.55 (5/5) | +2,085.41 (5/5; vs mixture null +329.28) | Pass (M3 > M2) |
| Class transfer | SBS7a C>T at (+2,+3) / (−3,−2) | +629.47 / +417.56 | +302.33 / +478.59 | +2,260.91 / +1,565.90 (5/5) | Pass (purity caveats) |
| Class transfer | SBS13 C>G / SBS2 C>T / SBS1 C>T | +148.8 / +52.8 / +55.9 | +115.2 / +62.7 (4/5) / +81.7 | +449.92 / +194.01 / +98.78 (5/5) | Pass (6/7 arms, 5/6 sigs) |
| Class transfer | SBS40 C>A at (+2,+3) | +54.04 (5/5) | +47.72 (5/5) | +8.20 (3/5 folds; N = 45,222) | Non-replication at power |
| Single-trinuc transfer | SBS17b CTT>G (P ≥ 0.70 / 0.95) | +1,764.9 / +1,472.0 | +1,677.1 / +1,188.4 | +1,363.46 / +963.77 (5/5) | Direction > M2 only |
| Single-trinuc transfer | SBS7a TCC>T (+2,+3 / −3,−2); SBS13 TCA>G | +313.6 / +506.4 / +102.4 | +233.2 / +440.2 / +92.9 | +1,354.5 / +1,828.9 / +289.5 | Pass (5/5 arms, 3 contexts) |
| Anti-mixture purity | SBS17b T>G at (+2,+3) (primary rule) | R = 1.052 (M=28, Pass) | R = 1.049 (M=27, Pass) | R = 1.0473 [1.021, 1.077] (M=32) | 20 stomach, 9 eso., 2 br., 2 panc. |
| Anti-mixture purity | SBS13 C>G at (+2,+3) (primary rule) | R = 0.984 (M=10, Pass) | R = 0.994 (M=7, $K_{\mathrm{eff}}$<3 Fail) | R = 1.0399 [1.008, 1.091] (M=57) | 52/58 breast; coupled w/ SBS2 |
| Anti-mixture purity | SBS2 C>T at (+2,+3) (primary rule) | R = 0.973 (M=6, Floor Fail) | R = 0.962 (M=4, Floor Fail) | R = 0.9577 [0.834, 1.045] (M=25) | Subset of SBS13; draw ≤ 0.843 |
| Anti-mixture purity | SBS7a C>T at (−3,−2) (demoted) | R = 1.168 (base Pass) | R = 0.709 (0.536–0.892 Fail) | Diagnostic only (1.057) | Diagnostic after held-out loss |
| Calibration / False-Pass | Synthetic power & false-pass rates | — | — | Power 0.355–1.00; FPR 2.5–6.5% & 0.5–1.0% | Calibration of the pass rule |
| Unseen classification | 4 pairwise RC-odd AUCs vs M2 control | 0.854–0.974 | 0.836–0.933 | 0.828–0.959 vs 0.494–0.526 control | Pass (4/4) |
| Germline transfer | SBS5 → 1000G (C>G/T/A, T>A/G) | +16.0 to +46.9 nats | +32.1 to +123.6 nats | +13.6 to +87.0 nats (T>G vs mixture null −10.8) | Pass (5/5 above M2) |
| Cross-sig corr. | Polarity vs consistency rank corr. | ρ = 0.6214 | ρ = 0.3250 (p = 0.1134) | Not tested (not claimed) | Did not replicate |

### Supplementary Table S3 | Germline, trio DNM, four-cohort somatic and replication-strand tests across data splits

| Cohort and split | Upstream RC-even | Downstream RC-odd | Somatic (+2,+3 / −3,−2 / *T* statistics) | Replication strand (Δγ ± SE, lag/lead) |
|---|---|---|---|---|
| 1000G chr22 (development set) | $T_3$ = 18.49 (RC-even 30.24 > RC-odd 3.45); $T_9$ = 55.28 (53.90 > 7.59) | Z = +6.20 / +4.87 (CG vs CA +1.39) | — | — |
| 1000G chr18 (held-out) | $T_3$ = 44.26 (RC-even 58.59 > RC-odd 3.95); $T_9$ = 103.27 (100.85 > 11.91) | Z = +6.72 / +8.84 (CG vs CA −1.47) | — | — |
| 1000G chr20 (independent test) | $T_3$ = 22.66 (RC-even 42.18 > RC-odd 7.51); $T_9$ = 105.98 (89.67 > 26.55) | Z = +7.05 / +6.95 (CG vs CA +0.27) | — | — |
| deCODE 2025 DNMs | $T_3$ = 34.64 (RC-even 52.02 > RC-odd 13.00); $T_9$ = 43.30 (42.82 > 3.53) | Z = +2.73 / +4.50 (parental 2×2 contrast p ≥ 0.83) | — | outside oocyte NCO (+2.29/+3.83) |
| CEPH 2019 DNMs | RC-even > RC-odd (7.98 > 3.24; 4.24 > 1.89; p = 1.0 Holm) | Z = +1.52 / +1.82 (pooled TV +2.88) | — | 0/4 primary (N = 9,372) |
| HGDP 929 chr21 | $T_3$ = 27.07 (31.62 > 3.26; singletons 15.1); $T_9$ = 59.34 (42.48 > 18.31) | Z = +4.34 / +4.75 (singletons +2.84 / +2.26) | — | REF→ALT unpolarised |
| PCAWG development (91 donors) | — | — | +0.9259 / −0.1027 / T = 253.9, 414.4 | +0.1006 ± 0.0921 (HeLa S3 RFD) |
| PCAWG held-out (81 donors) | — | — | +0.8242 / −0.0055 / T = 307.5, 408.2 | −0.1407 ± 0.0715 (1.437× lag; CI excl. 0) |
| Non-PCAWG external (307) | — | — | +0.6375 / +0.1052 / T = 798.3, 1399.7 | −0.0356 ± 0.0366 (1.54× lag; p = $5.05 \times 10^{-13}$) |
| POG570 initial run | — | — | Pass all 4 primary somatic arms | +0.2093 ± 0.0787 (0.992×; $p_{\mathrm{TOST}}$ = 0.125) |
| POG570 corrected rerun | — | — | +0.6529 / +0.0630 / T = 815.9, 1211.1 | −0.0496 ± 0.0567 (1.952×; p = $9.01 \times 10^{-6}$) |
| POG570 4 OK-Seq lineages | — | — | YTCN +0.693; RTCN +0.593; RNA null | IMR90 −0.025 (1.56×), GM06990 +0.077 (1.58×), K562 −0.038 (1.62×), HeLa S3 −0.012 (1.55×) |

### Supplementary Table S4 | Normal epithelium, donor concentration, yeast genetics, AID power boundaries and exploratory knockouts

| Dataset / lineage | Sample / donor concentration | Key confirmatory / secondary estimates | Guardrails and interpretation |
|---|---|---|---|
| Wang 2023 small intestine | 57 crypts / 21 donors | C>G vs C>A +0.4152 (p = 0.0012); C>A vs C>T +0.3895 (fail); C>G vs C>T +0.8593 | C>G:C>A = 1.34:1 (SBS18 C>A co-occurrence) |
| Lawson 2020 bladder | 17 WGS / 10 donors | C>G vs C>A +0.5334 ($t_9$ p = 0.013; sign-flip p = 0.06445); C>G vs C>T +0.7446 | C>G:C>A = 6.1:1; fragile sample count (K = 10) |
| Moore 2021 pan-body | Top-3 donors 89.49%; $K_{\mathrm{eff}}$ = 2.77 | 3-df B-DNA 6.05 (fail); 9-df (−5,−3) 33.23 (RC-even 27.64 > RC-odd 9.72); RC-odd C>G +3.10; C>A +3.02 | PD28690 (54.4%), PD42565/PD43851 (20.3%), PD43850 (14.8%) shared w/ Wang |
| Abascal 2021 NanoSeq | 67 samples / 37 donors ($K_{\mathrm{eff}}$ = 17.15) | 3-df RC-even $T_3$ = 8.76 (Holm p = 0.1304); remaining 3 arms null | 0/4 primary PASS; donor-clustered variance non-evaluable (effective clusters ≈ 1) |
| Puzon 2026 yeast | 29 *mph1Δ* / 52 WT / 17 *ung1Δ* clones | C>G/C>T +0.2452; C>G/C>A +0.8099; vs *ung1Δ* +0.1577; C>T controls −0.0530 / −0.0186 | Post-Ung1 directional transfer; (+5,+6) +0.3139 |
| Taylor 2013 / Machado 2022 | 7,274 yeast / 8,771 memory B-cell WRC SNVs | Yeast AID/A3G −0.14 / −0.13; Human B-cell WRC +0.47 [−5.4, +6.4] (secondary −0.14) | Inconclusive power boundary; non-AID VCN replicates |
| Petljak 2022 & Zou 2021 | 194 clones (125k) & 13k matched | REV1-intact +2..+7 Z = +3.2..+14.1; SBS18 Z = +4.00 | Strictly fenced development-set exploration only |

### Supplementary Table S5 | Provenance and traceability: cohort accessions, shared-cohort ledger and repository artefact keys

| Manuscript concept / cohort | Genome and accessions | Repository script, result or identifier key | Notes and shared-cohort linkage |
|---|---|---|---|
| Stage-0 PCAWG 50/50 and hairpin closure | hg19 (1,831 donors: 920/911 split) | `splits/pcawg_v1/`; `weft_v1_discovery/results/second_pass_closure/second_pass_closure.json` | Supersedes `a2_summary.json` stem index via `loop3_from_m3_p1` |
| Pan-signature development / held-out / external | hg19 + 1000G (chr22/chr18/chr20) | `polbar/results/{val_dev_runner_discovery_dryrun,val_dev_audit2_results,vault_final_audit3_results}.json` (`DEV`/`VAL_DEV`/`VAULT_FINAL`) | Shares PCAWG, non-PCAWG, 1000G & COSMIC v3 w/ biophysical arm |
| Pan-signature hypothesis codes | PolBar `H1a`/`H1b`/`H1c`/`H2`/`H3`/`H4` | Class transfer (`__p23`/`__m32`), anti-mixture (`max_expected_R_proj`), `gamma_te` (`m2_zero_odd_ctrl`), withdrawn `H3`, 1000G SBS5 | Rule tightened pre-unseal in `polbar/splits/VAULT_FINAL_PREREG.md` |
| Biophysical core, three splits | PCAWG + nonPCAWG + 1000G | `scripts/{v03_val_dev_confirmatory,v04_vault_final_confirmatory}.py`; `results/v0{3,4}_*.json` | Core 27/27 PASS (`H1a`–`H5b`); shared cancer & 1000G individuals |
| Trio DNMs and PCR-free germline | deCODE (GRCh38), CEPH (hg19), HGDP (GRCh38) | `scripts/p3a_germline_dnm_hgdp_confirmatory.py`; `results/p3a_*.json` (`P3-A`) | Independent cohorts; 0 ref mismatches |
| Metastatic WGS and multi-lineage OK-Seq | POG570 + IMR90/GM06990/K562/HeLa S3 | `scripts/p3b_pog570_somatic_confirmatory.py`; archived `v1` & `*_v2_strandfix.json` (`P3-B`) | Unburned cohort; post-unblinding single-bug rerun disclosed |
| Normal tissues and cross-kingdom yeast | Wang/Lawson/NanoSeq/Moore; Puzon/Taylor/Machado | `scripts/p3{c,e}_*.py`; `results/p3{c,e}_*.json`; `results/p3_posthoc_audit4_repro.json` | Audit logs in `docs/audit/` & `docs/provenance/` |
