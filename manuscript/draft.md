# Reverse-complement parity decomposition identifies downstream (+2,+3) sequence dependence of APOBEC C>G mutagenesis

Oliver J. Rimington

11 December 2026

## Abstract

**Motivation:** APOBEC cytidine deamination generates abasic sites whose bypass yields C>G via C insertion, C>A via T insertion, or C>T via A insertion alongside direct copying over uracil, yet why some sites favour C>G over other outcomes beyond the target trinucleotide has remained unresolved [1]. Standard interaction tables also pool symmetric duplex features with strand-polar motifs.

**Results:** We pair the $4^k$ log-linear scanner weft with a parameter-free reverse-complement parity decomposition of dinucleotide interactions ($\mathbb{R}^3 \otimes \mathbb{R}^3$) into orthogonal strand-symmetric (RC-even, 6 df) and strand-polar (RC-odd, 3 df) subspaces, projecting onto templates learned on PCAWG development donors. Whereas APOBEC3A hairpins drive mutation rate upstream, downstream (+2,+3) context—in the primer–template duplex copied 3′→5′ before the abasic site—distinguishes SBS13 C>G from C>A across four cancer cohorts ($\hat\gamma = +0.6375$ in external tumours, $+0.6529$ in metastatic POG570; Holm *p* $\le 1.79 \times 10^{-21}$). At mirrored (−3,−2) offsets, conditional RC-odd C>G-versus-C>A strength drops fivefold (with C>G-versus-C>T reversing parity in both cohorts), excluding unoriented duplex-step properties. The (+2,+3) C>G-versus-C>A effect persists on linear DNA and without homopolymers, and stays bounded within ±0.30 across replication strand, transcription strand, YTCA versus RTCA motifs, and clustered (≤ 2 kb) versus dispersed (> 20 kb) mutations, with supporting patterns in normal human epithelium and yeast *mph1Δ*/*ung1Δ* clones. Separate germline analyses show strong (−3,−2) RC-odd rate structure and an inverted C>T-outgroup geometry.

**Conclusion:** Reverse-complement parity excludes unoriented duplex mechanics downstream and localises APOBEC C>G preference to the nascent (+2,+3) primer–template duplex synthesised immediately prior to the abasic site.

---

## 1. Introduction

APOBEC3 cytidine deaminases convert cytosines within TC dinucleotides into uracils, initiating a branched mutagenic cascade whose mutation spectra underlie SBS2 (C>T) and SBS13 (C>G and C>A) across human cancers [1–8]. Once uracil-DNA glycosylase excises uracil to leave a non-instructive abasic site, replicative or translesion polymerases insert C (generating C>G, largely via REV1), T (generating C>A), or A (contributing to C>T alongside direct copying over unexcised uracil), whereas error-free template switching avoids point mutation altogether [1–3, 9]. More than a decade ago, Chan, Resnick and Gordenin [1] observed sharp, site-specific reversals between A and C insertion opposite abasic sites at two yeast reporters, yet the flanking sequence determinant remained unknown. Although subsequent work showed that the abundance of C>T relative to C>G shifts with single-stranded DNA substrate origin and replication stress [4–6], whether sequence context distal to the target trinucleotide independently biases translesion outcome choice in human tumours remains unresolved.

Standard mutational signatures summarise context over ±1 bp trinucleotides [7–9], while extended-context frameworks model longer windows through additive single-position weights [10] or regularised 5-mer to 9-mer parameterisations including Baymer and Roulette [11–17]. Zhu *et al.* [18] previously introduced log-linear tests of pairwise dinucleotide interactions, strand-symmetry contrasts, and marginal scans out to ±10 bp, concluding that distant pairwise terms are small in typical mutation sets. Even studies relating intrinsic DNA shape, curvature, and helical mechanics to mutation rate variation [19–22] aggregate sequence properties without decomposing their symmetry under strand inversion.

Reverse-complement parity offers a clean algebraic filter. Any property of an unoriented double-stranded B-DNA step—including stacking free energy, helical deformability, or symmetric dinucleotide frequency such as CpG, GpC, TpA, or ApT—is invariant under reverse-complement exchange (RC-even). Conversely, strand-polar interactions tied to 5′ → 3′ enzymatic orientation invert sign across strands (RC-odd). Because parity is a *necessary* rather than sufficient condition, an RC-odd signal mathematically excludes any purely unoriented duplex-step property, whereas an RC-even signal does not by itself isolate physical mechanics from palindromic base composition, and an RC-odd signal alone establishes strand orientation rather than identifying a specific repair factor. Here we unite the compiled Rust scanner weft with an exact orthogonal parity decomposition of $\mathbb{R}^3 \otimes \mathbb{R}^3$ across four tumour cohorts, human normal tissues, yeast knockouts, and human germline variation.

---

## 2. Results

### 2.1 Reverse-complement parity decomposition decouples APOBEC hairpins from downstream (+2,+3) branching

To systematically evaluate non-additive pairwise context couplings across ±15 bp (excluding immediate ±1 bp neighbours, whose marginal composition is fixed within trinucleotide strata), we first scanned a 50/50 split of open-access PCAWG cancer genomes (1,831 donors; Fig. 1a) [8]. Using exact multi-marginal iterative proportional fitting (IPF) [23, 24] calibrated by 2,000 stratified Westfall–Young permutations [25] and generalised Pareto tail estimation [26], control-versus-control null screens remained well calibrated across 19 PCAWG cohorts (mean $\lambda_2 = 0.9931$) and 17 external whole-genome sequencing cohorts (zero false positives). Across held-out PCAWG donors, 244 of 275 exploratory pairwise couplings (88.7%) and 12 of 12 three-position couplings replicated at family-wise error rate below 0.05 (Fig. 1b; the replicated three-position APOBEC couplings reflect adjacent stem base pairs rather than loop-apex interaction). In 1,529 non-overlapping external whole genomes (excluding 149 shared PCAWG donors), 252 of 275 PCAWG-confirmed pairs replicated independently (log-odds correlation *r* = 0.9201), whereas contrasting clock-like SBS1 against SBS5 produced zero hits.

Relative to additive order-1 models [10] and local 5-mer to 9-mer parameterisations [11–18], most replicated pairwise couplings (237 of 244) span positions beyond ±2 bp, with 141 linking non-adjacent bases up to 15 bp apart (Fig. 1b; Extended Data Fig. 1). Because Zhu *et al.*'s software already supports 9-df log-linear tests across arbitrary offsets and empirically noted weak distant couplings in general spectra [18], the striking divergence in our scan comes specifically from contrasting APOBEC outcomes (SBS2 versus SBS13) and testing structured hairpin geometries [27, 28]. Across 11 mutational processes in external tumours, pairwise interaction effect sizes correlated strongly with PCAWG (*r* = 0.908 across 232 pairs), while POLE exonuclease mutagenesis (SBS10a) confined all five significant pairs exclusively downstream (+2 to +6; Extended Data Fig. 1).

Matching foreground mutations against local ±500 bp controls separates total context preference from outcome choice. Because SBS1, SBS5, and SBS40 also depart from genomic background at (+2,+3), we directly contrasted SBS2 (C>T) against SBS13 (C>G and C>A) using stratified 2×2 difference-in-differences tests ($G^2_{\mathrm{dd}}$; Fig. 1c–d; Supplementary Table S1). Counting Watson–Crick stem pairing outward from closing pair (−3,+1) around the 3-nt loop (−2..0), a single closing pair yielded null enrichment, whereas stems of five or more base pairs rose monotonically for both SBS2 and SBS13 in held-out PCAWG (4.04–4.23×) and external tumours (3.57–4.13×) while SBS5 stayed flat (1.17×; Fig. 1c) [27, 28]. Conversely, progressively restricting 49 hyper-APOBEC external tumours down to linear, hairpin-free single-TCA sites retained strong (+2,+3) divergence between SBS2 and SBS13 ($G^2_{\mathrm{dd}} = 1,010.0 \to 161.9$, adjusted *p* = $1.41 \times 10^{-10}$, *r* = 0.83; Supplementary Table S1), with matching 16-cell log-odds profiles between hairpin and linear substrates (*r* = +0.9467 externally, +0.7656 in held-out PCAWG).

In pyrimidine-centred coordinates, a replicative or translesion polymerase copies the template strand 3′ → 5′, so template positions +3 and +2 are synthesised *before* the enzyme encounters the lesion at position 0 (Fig. 1d). Positions (+2,+3) therefore sit in the nascent primer–template duplex behind the polymerase active site at the moment of nucleotide insertion opposite an abasic site, while position +1 (adjacent to the lesion and likely strongest) is conditioned out alongside −1 by trinucleotide stratification. To test whether (+2,+3) reflects an unoriented duplex motif or a strand-polar contact, we decomposed the 9-df zero-marginal interaction matrix ($\mathbb{R}^3 \otimes \mathbb{R}^3$) orthogonally by reverse-complement swap-plus-complement parity into 6 RC-even and 3 RC-odd degrees of freedom (Fig. 1a; Methods 4.2).

---

### 2.2 Downstream (+2,+3) RC-odd context tracks APOBEC C>G across four tumour cohorts and resists major confounders

To isolate strictly post-excision branching from direct copying over unexcised uracil, we projected cluster-stratified tables onto the unit (+2,+3) RC-odd template learned in PCAWG development donors (*n* = 91) and evaluated three held-out or independent somatic cohorts: held-out PCAWG donors (81), external non-PCAWG tumours (307 samples, 367,933 APOBEC SNVs), and donor-resolved metastatic POG570 whole genomes (199 retained donors, 296,955 APOBEC SNVs [29]; Fig. 2a–d; Table 1). Comparing SBS13 C>G against SBS13 C>A cancels shared uracil-excision requirements and isolates translesion insertion of C versus T opposite the abasic site (whereas C>T mixes direct copying over uracil with post-excision A-rule bypass [1]).

Across all four cohorts, projecting SBS13 C>G versus C>A onto the frozen development template yielded strongly positive values ($\hat\gamma = +0.9259$ in PCAWG development, $+0.8242$ in held-out PCAWG, $+0.6375 \pm 0.0278$ in external tumours, and $+0.6529 \pm 0.0385$ in POG570; both Holm *p* $\le 1.79 \times 10^{-21}$; Fig. 2c; Table 1). Part of the magnitude attenuation from development (+0.93) to external cohorts (+0.64 to +0.65) reflects winner's curse on the template learned in development donors. By contrast, SBS13 C>A versus SBS2 C>T remained tightly bounded below +0.25 ($+0.1052 \pm 0.0259$ externally, $+0.0630 \pm 0.0374$ in POG570), indicating that (+2,+3) variation separates C>G from both C>A and C>T rather than primarily distinguishing A-rule or direct-copying transitions from T-insertion C>A events (Table 1; Supplementary Table S2). Conditional 3-df RC-odd and 6-df off-diagonal tests confirmed strong enrichment across every tumour cohort (all Holm *p* $\le 9.30 \times 10^{-66}$).

A critical test of positional specificity is comparing (+2,+3) against mirrored (−3,−2) using the exact same outcome statistic (stratified Fisher $\chi^2$ per degree of freedom; Fig. 2a; Supplementary Table S2). For SBS13 C>G versus SBS2 C>T, conditional interaction strength per degree of freedom peaked strongly in RC-odd at (+2,+3) (external tumours: $T_9 = 2,428.85$, conditional RC-odd 397.25 per df versus RC-even 202.95 per df, even/odd ratio 0.511; POG570: $T_9 = 2,150.82$, ratio 0.413), whereas at mirrored (−3,−2) overall signal fell fivefold ($T_9 = 460.04$ and $381.38$) and inverted parity to become RC-even dominated (ratio 2.524 and 2.846). On SBS13 C>G versus C>A, conditional RC-odd signal per df similarly dropped fivefold from (+2,+3) to (−3,−2) (68.02 to 13.50 in external tumours, reversing even/odd ratio from 0.756 to 4.181; 37.43 to 7.06 in POG570, shifting even/odd ratio 4.5-fold from 1.313 to 5.904; Fig. 2a; Supplementary Table S2).

### Table 1 | Downstream (+2,+3) RC-odd C>G asymmetry and confounder equivalence bounds across cancer, normal-tissue and yeast cohorts

| Cohort and contrast | Subtype / condition | Informative clusters (*K*) | Estimate $\hat\gamma$ or $\Delta\gamma$ (95% CI) | Equivalence / test outcome |
|---|---|---|---|---|
| PCAWG development (91 donors) | SBS13 C>G vs C>A | 14 donors | +0.9259 (+0.768 to +1.084) | Discovery template reference |
| PCAWG held-out (81 donors) | SBS13 C>G vs C>A | 12 donors | +0.8242 (+0.684 to +0.965) | Exact sign-flip *p* = $4.88 \times 10^{-4}$ |
| External tumours (307 samples) | SBS13 C>G vs C>A | 78 samples | +0.6375 (+0.582 to +0.693) | Holm *p* = $5.06 \times 10^{-36}$ |
| External tumours (307 samples) | SBS13 C>A vs SBS2 C>T | 77 samples | +0.1052 (+0.054 to +0.157) | Strictly below +0.25 (*p* = $1.68 \times 10^{-7}$) |
| POG570 metastatic WGS (199 donors) | SBS13 C>G vs C>A | 48 donors | +0.6529 (+0.575 to +0.730) | Holm *p* = $1.79 \times 10^{-21}$ |
| External tumours — replication strand | OK-Seq HeLa lagging − leading | 307 samples (1.54× lag) | $\Delta\gamma = -0.0356$ (−0.107 to +0.036) | Bounded within ±0.30 (*p* = $5.05 \times 10^{-13}$) |
| POG570 — replication strand (corrected) | Constitutive OK-Seq (4 lines) | 110 donors (1.95× lag) | $\Delta\gamma = -0.0496$ (−0.161 to +0.062) | Bounded within ±0.30 (*p* = $9.01 \times 10^{-6}$) |
| External tumours — transcription strand | TS − NTS (post-hoc) | 238 samples | $\Delta\gamma = -0.1498$ (−0.285 to −0.015) | Bounded within ±0.30 (Holm *p* = 0.0147) |
| POG570 — transcription strand & motif | TS − NTS; YTCA − RTCA (post-hoc) | 105 donors | $\Delta\gamma = -0.0624$; +0.0663 | Bounded within ±0.30 (Holm *p* = 0.0133; *p* = 0.0037) |
| External & POG570 — clustering (≤ 2 kb vs > 20 kb) | Clustered − dispersed (post-hoc) | 238 / 105 clusters | $\Delta\gamma = -0.0149$; +0.0949 | Bounded within ±0.30 (*p* = 0.010; 0.022) |
| Normal epithelium (Wang 2023 / Lawson 2020) | Small intestine / bladder | 21 / 10 donors | +0.4152 / +0.5334 | Lawson sign-flip *p* = 0.0645 |
| Yeast APOBEC (*mph1Δ*, Puzon 2026) | C>G vs C>T; C>G vs C>A | 29 clones | +0.2452; +0.8099 | Holm *p* = 0.0011; 0.0116 |

Because differences in single-stranded DNA origin can alter bulk C>T-to-C>G ratios [4–6, 30–32], we tested six potential biological and technical confounders using two one-sided equivalence tests (TOST) at bounds of ±0.30 (roughly half the external tumour $\hat\gamma$ effect size; Fig. 2d; Table 1; Supplementary Table S2):

1. Replication-fork directionality: Despite 1.44–1.54× lagging-strand enrichment in PCAWG and external tumours, conditional $\Delta\gamma_{\mathrm{lag - lead}}$ on SBS13 C>G versus SBS2 C>T remained bounded within ±0.30 ($\Delta\gamma = -0.0356 \pm 0.0366$, Holm *p* = $5.05 \times 10^{-13}$ externally; held-out PCAWG CI −0.2808 to −0.0006, bounded within ±0.30 rather than zero). In POG570, an initial strand assignment with a minus-strand indexing error inverted half the assignments, flattening lagging bias (0.992×) and failing equivalence (Supplementary Note 1); once corrected, POG570 showed 1.952× lagging excess and passed equivalence constitutively ($\Delta\gamma = -0.0496 \pm 0.0567$) and individually across IMR90, GM06990, K562, and HeLa S3 [33, 34].
2. Transcription strand (post-hoc): After confirming canonical transcriptional strand asymmetry on positive controls in external tumours (UV SBS7a C>T ratio TS/NTS = 0.8035; smoking SBS4 C>A pyrimidine ratio 1.4955), conditional $\Delta\gamma_{\mathrm{TS - NTS}}$ on SBS13 C>G versus C>A remained bounded within ±0.30 in external tumours ($\Delta\gamma = -0.1498$, CI −0.2849 to −0.0147, Holm *p* = 0.0147; interval excluding zero) and POG570 (−0.0624, CI −0.2505 to +0.1256, Holm *p* = 0.0133), as did genic-versus-intergenic comparisons (all *p* $\le 3.72 \times 10^{-6}$).
3. YTCA versus RTCA pentanucleotide motifs (post-hoc): Enforcing adenine at +1 alongside thymine at −1 in POG570 [35] preserved positive C>G-versus-C>A asymmetry in both YTCA ($+0.8639 \pm 0.0555$, 44 donors) and RTCA ($+0.7441 \pm 0.0783$, 44 donors; $\Delta\gamma = +0.0663 \pm 0.0872$, equivalence *p* = 0.00368), as well as C>G versus C>T ($+0.7821$ and $+0.7283$). Following Petljak *et al.* [5, 6], we interpret these as motif classes rather than clean APOBEC3A-versus-APOBEC3B enzyme assignments.
4. Clustered versus dispersed mutations (post-hoc): Stratifying APOBEC SNVs by nearest same-donor distance ($d_{\mathrm{nn}} \le 2\text{ kb}$ or $\le 10\text{ kb}$ clustered versus $> 20\text{ kb}$ or $> 10\text{ kb}$ dispersed; Fig. 2d; Supplementary Table S2) preserved strongly positive (+2,+3) $\hat\gamma$ in both regimes. For SBS13 C>G versus C>A, $\Delta\gamma_{\mathrm{clust - disp}}$ stayed bounded within ±0.30 across both cohorts at ≤ 2 kb versus > 20 kb (−0.0149, CI −0.255 to +0.225 in external tumours; +0.0949, CI −0.104 to +0.294 in POG570; both *p* $\le 0.0216$) and at 10 kb (*p* $\le 0.0175$). On C>G versus C>T, clustered mutations showed slightly larger point estimates (+0.88–0.90 versus +0.72–0.73), still bounded within ±0.30 at 2 kb and 10 kb, while strict multi-hit kataegis ($\ge 3$ APOBEC SNVs within ±10 kb and $d_{\mathrm{nn}} \le 1\text{ kb}$) reached +1.088 in external tumours ($\Delta\gamma = +0.251$, CI +0.075 to +0.426; C>G versus C>A underpowered).
5. Homopolymer exclusion (post-hoc): Removing all mutations flanking a $\ge 4$ bp homopolymer across [−5,+5] (12.9% externally, 12.8% in POG570) left C>G-versus-C>A $\hat\gamma$ essentially unchanged (+0.6131 and +0.6487; both one-sided *p* $\le 2.88 \times 10^{-22}$).
6. Steady-state tumour RNA expression: Transcript levels of *APOBEC3A*, *APOBEC3B*, *UNG*, *REV1*, and *REV3L* in POG570 showed null correlations with donor $\hat\gamma_k$ (Supplementary Table S2).

Two unmeasured genomic covariates—replication timing and proximity to structural-variant breakpoints—remain untested in this study.

---

### 2.3 Supporting evidence in normal human epithelium, *S. cerevisiae* clones, and exploratory knockouts

Tracing downstream (+2,+3) context outside cancer, we evaluated pre-neoplastic human epithelium (Fig. 3a; Supplementary Table S3) and *S. cerevisiae* strains expressing human APOBEC (Fig. 3b–c). In normal small-intestine crypts (Wang 2023, 21 donors [36]) and normal bladder urothelium (Lawson 2020, 10 donors [37]), frozen projection of SBS13 C>G versus C>A yielded positive estimates ($\hat\gamma = +0.4152$ and $+0.5334$; direct C>G versus C>T +0.8593 and +0.7446; Table 1). Both cohorts require caution: Lawson has only 10 donors (exact sign-flip *p* = 0.06445), and Wang fails the C>A-versus-C>T bound (+0.3895) due to background SBS18 C>A dilution (C>G:C>A = 1.34:1; Fig. 3a).

In *S. cerevisiae* clones from Puzon *et al.* [38] (100,055 SNVs; Fig. 3b–c), deleting *MPH1* shifts abasic-site bypass away from error-free template switching toward error-prone translesion synthesis (yielding elevated C>G and C>A mutations), whereas *ung1Δ* prevents abasic-site formation and restricts mutations to copy-over-uracil C>T events. Across 29 *mph1Δ* clones, frozen human (+2,+3) RC-odd templates transferred positively at attenuated magnitude for both C>G versus C>T ($\hat\gamma = +0.2452 \pm 0.0646$, Holm *p* = 0.00108) and C>G versus C>A ($+0.8099 \pm 0.3370$, Holm *p* = 0.01155), as well as *mph1Δ* C>G versus *ung1Δ* C>T ($+0.1577 \pm 0.0598$, Holm *p* = 0.01142; Supplementary Table S3). Because C>T mixes direct uracil copying with A-rule bypass opposite abasic sites (Fig. 3b), the strictly post-excision C>G-versus-C>A contrast provides the cleaner test, and null excision controls comparing *mph1Δ* C>T against *ung1Δ* C>T (*p* $\ge 0.134$) remain consistent with (+2,+3) context acting after uracil excision without ruling out modest A-rule shifts. Taylor 2013 yeast AID/A3G [39] and Machado 2022 human B-cell AID [40] yielded wide confidence intervals spanning $\gamma \approx 0.25$ and remain inconclusive at current sample counts (Fig. 3c).

Finally, in exploratory development-set cell-line knockouts [6, 41] (Extended Data Fig. 2), *APOBEC3B*-knockout clones expressing APOBEC3A reproduced (+2,+3) through (+6,+7) RC-odd asymmetry, and *UNG2* deletion eliminated transversions (96.6% C>T versus 74.5% wild type), whereas frozen 1-df projections recovered 1.5–2.67× more hits than unconstrained 9-df tests across *OGG1* and mismatch-repair knockouts alongside elevated *ATP2B4* background controls. Notably, *REV1* deletion retained positive (+2,+3) signal ($\hat\gamma$ CI +0.400 to +1.140, direct interaction CI −0.513 to +0.588 against wild type), leaving open whether REV1 itself or a partner polymerase reads the (+2,+3) primer–template sequence.

---

### 2.4 Separate germline, *de novo*, and pan-signature observations

Because unoriented duplex-step motifs and mutational spectra differ fundamentally between somatic APOBEC deamination and background polymorphism, we analysed human germline variation, *de novo* mutations (DNMs), and pan-signature controls separately using mirrored controls and random-subspace nulls (Fig. 4; Extended Data Fig. 3; Table 2; Supplementary Table S2). Across three disjoint autosomes of 1000 Genomes (chromosomes 22, 18, and 20; unpolarised REF→ALT without an allele-frequency filter [42]), minimally selection-filtered DNMs from deCODE (206,639 SNVs [43]) and CEPH (9,372 SNVs [44]), and 929 PCR-free HGDP genomes on chromosome 21 (310,079 unpolarised SNVs including 137,694 singletons [45]), mirrored rate contrasts against ±500 bp matched controls refuted any simple upstream-even versus downstream-odd rule (Fig. 4a). Although (−5,−4) and (+4,+5) showed higher conditional $\chi^2$ per degree of freedom in RC-even than RC-odd (2.0–11.4× across chromosome 20 and deCODE), mirrored (−3,−2) background rate variation was strongly RC-odd dominated across all three powered germline datasets (RCO/df = 36.72 versus RCE/df = 10.14 on chromosome 20; 32.46 versus 5.33 in deCODE; 19.85 versus 7.02 in HGDP; even/odd ratios 0.16–0.35; Supplementary Table S2), opposite to downstream (+2,+3) rate ratios (1.94–3.88× RC-even).

Furthermore, testing whether 3-df B-DNA energetics ($\Delta G^\circ_{37}$, Roll, Twist; $T_3$) at (−5,−4) [19, 20] exceeds 10,000 Haar-uniform random 3-df rotations inside 6-df RC-even showed that $T_3$ captures 63.7% of the RC-even $\chi^2$ signal ($T_3/T_{\mathrm{RCE}}$) on chromosome 20 (*p* = 0.311 against random null mean 49.7% ± 24.6%), 74.5% in deCODE (*p* = 0.228), and 95.3% in HGDP (*p* = 0.0236; Fig. 4b). Sixteen-cell residual decomposition reveals strong depletion of palindromic AT steps (*Z* = −4.33 to −6.10) and purine–pyrimidine/Watson–Crick contrasts rather than selective $\Delta G^\circ_{37}$/Roll/Twist localisation; moreover, excluding $\ge 4$ bp homopolymers on chromosome 20 retains overall (−5,−4) signal ($T_9 = 43.78$) while flipping conditional parity from RC-even to RC-odd (even/odd ratio 2.47× to 0.62×; RCE/df 4.11 versus RCO/df 6.66), whereas (+4,+5) collapses ($T_9 = 6.99$). Thus germline (−5,−4) enrichment does not reflect specific physical energetics and its RC-even excess depends partly on homopolymer runs. Among non-APOBEC normal somatic tissues (Supplementary Table S3), Moore *et al.* [46] concentrated 89.49% of calls in three donors shared with Wang 2023 ($K_{\mathrm{eff}} = 2.77$), while duplex NanoSeq [47] and CEPH [44] were underpowered.

### Table 2 | Separate germline, *de novo* mutation, mirrored rate and pan-signature summary

| Dataset and analysis | Offset / condition | Sample / clusters | Key statistic (per df / 95% CI) | Interpretation and scope |
|---|---|---|---|---|
| 1000G chr20 mirrored rate | (−5,−4) / (−3,−2) / (+2,+3) / (+4,+5) | 182,963 matched SNVs | Cond RCE/RCO per df = 2.47× / 0.28× / 1.94× / 11.37× | (−3,−2) rate strongly RC-odd; rules out side-parity split |
| deCODE 2025 DNM rate | (−5,−4) / (−3,−2) / (+2,+3) / (+4,+5) | 162,398 matched SNVs | Cond RCE/RCO per df = 1.95× / 0.16× / 3.88× / 2.84× | Replicates (−3,−2) RC-odd rate bias |
| (−5,−4) B-DNA 3-df vs Haar null | 1000G chr20 / deCODE / HGDP | 10,000 random 3-df | Share = 63.7% (*p* = 0.311) / 74.5% (*p* = 0.228) / 95.3% (*p* = 0.024) | Does not reliably beat random 3-df null |
| 1000G chr20 VCN (+2,+3) vs (−3,−2) | Projected onto PCAWG $b_{\mathrm{odd}}$ | 1,225 50-kb blocks | C>T vs G/A (+2,+3): *Z* = +7.05, +6.95; CG vs CA +0.27 | Inverted triangle vs APOBEC; replicates intergenically |
| Pan-signature mixture check (external) | SBS17b (32) / SBS13 (57) / SBS2 (25) | Matched tumour samples | *R* = 1.047 [1.02–1.08] / 1.040 [1.01–1.09] / 0.958 [0.83–1.05] | Exceeds 2 synthetic ceilings; SBS2 CI < max draw (0.843) |

Projecting non-APOBEC, non-CpG VCN trinucleotides onto the PCAWG development APOBEC RC-odd vector separated transitions (C>T) from both transversions (C>G and C>A) across chromosome 20 (*Z* = +7.05 and +6.95, Holm *p* $\le 7.49 \times 10^{-12}$), intergenic regions (*Z* = +5.65 and +6.30, paired TS−NTS *p* $\ge 0.0545$), deCODE DNMs (with null parental contrast, omnibus *p* $\ge 0.83$, 1-df *p* $\ge 0.55$), and HGDP singletons (Fig. 4c; Supplementary Table S2). Crucially, however, this germline geometry is inverted relative to APOBEC (C>T stands apart while C>G and C>A stay equivalent, *Z* = +0.27), also shows RC-odd asymmetry at mirrored (−3,−2) (C>A versus C>T *Z* = +4.26), and contrasts distinct mutation classes rather than outcomes of one lesion.

Supporting pan-signature tests in external non-PCAWG tumours (Extended Data Fig. 3; Supplementary Table S4) showed out-of-sample (+2,+3)/(−3,−2) log-likelihood gains above additive and opportunity baselines in six of seven arms (SBS17b, SBS7a, SBS13, SBS2, SBS1, failing in SBS40 across 3 of 5 folds despite 45,222 mutations) and purity-retention ratios exceeding two calibrated synthetic mixture families in gastric/oesophageal SBS17b (*R* = 1.0473 versus ceiling 0.6825) and breast-enriched SBS13 (1.0399 versus 0.7300), whereas SBS2 formed a coupled subset whose lower confidence bound (0.8339) fell below the highest synthetic draw (0.8430), SBS7a lost purity retention in held-out PCAWG (0.709), and an exploratory cross-signature correlation failed to replicate (*p* = 0.1134). Out-of-sample projections separated signature pairs as an internal directional transfer check (AUC 0.83–0.96; zero-odd additive baseline 0.49–0.53 by construction; Supplementary Table S4). Note that these pan-signature cohorts overlap our somatic APOBEC catalogues.

---

## 3. Discussion

Returning to Chan, Resnick and Gordenin's open question [1] on how sequence context governs nucleotide insertion opposite an abasic site, reverse-complement parity decomposition resolves a fundamental ambiguity: downstream (+2,+3) divergence between APOBEC C>G and C>A/C>T resides in the strand-polar RC-odd subspace, ruling out any unoriented duplex-step mechanism. Anatomically, a polymerase copying the template strand 3′ → 5′ synthesises positions +3 and +2 immediately prior to encountering the lesion at 0, positioning the (+2,+3) dinucleotide inside the nascent primer–template duplex behind the catalytic site—complementing Mertz *et al.* [2] and Hoopes *et al.* [3] on REV1-mediated C insertion versus error-free template switching, while highlighting that the directly adjacent +1 base remains conditioned out by trinucleotide stratification.

Four lines of evidence anchor this (+2,+3) pattern: quantitative replication across four somatic cohorts (PCAWG discovery, PCAWG held-out, external non-PCAWG tumours, and metastatic POG570), a fivefold attenuation of conditional RC-odd C>G-versus-C>A signal at mirrored (−3,−2) accompanied by parity reversal on C>G versus C>T in both cohorts and C>G versus C>A externally (plus a 4.5-fold shift toward RC-even in POG570), invariance within ±0.30 across hairpins, replication strand, transcription strand, YTCA/RTCA motifs, ≤ 2 kb clustering, and homopolymer removal, and supporting signal in normal human epithelium and yeast *mph1Δ*/*ung1Δ* clones. Importantly, our results also clarify honest boundaries: C>T events mix direct copying over uracil with post-excision A-rule bypass [1], exploratory *REV1*-knockout clones retain positive (+2,+3) asymmetry with wide uncertainty (leaving the exact bypass polymerase or cofactor unresolved), replication timing and structural-variant breakpoint proximity remain unexamined, and the pan-signature and somatic APOBEC tests evaluate shared tumour catalogues rather than independent cohorts.

By contrast, our mirrored controls and Haar random-subspace tests decisively curb over-interpretation of our germline observations. Upstream (−3,−2) background variation in human genomes and DNMs is strongly RC-odd dominated, $T_3$ ($\Delta G^\circ_{37}$, Roll, Twist) at (−5,−4) fails to exceed random 3-df rotations in two of three germline cohorts, and germline VCN exhibits an inverted C>T-versus-transversion geometry that does not share somatic APOBEC's mirror asymmetry. Symmetry decomposition thus serves cleanly as an elimination filter in mutagenesis: powerful for ruling out unoriented duplex causes downstream in APOBEC mutagenesis, rather than a standalone classifier of physical mechanism.

---

## 4. Methods

### 4.1 Fast anchored log-linear interaction scanner and hairpin quantification

Mutations centred at canonical pyrimidines (±15 bp window, repeat-masked human genome build 37) are bit-packed and evaluated over single positions, all pairs excluding ±1 bp, and target triples using the compiled Rust weft scanner (Code and data availability). Comparing foreground mutations against 1:2 locally matched background controls (±500 bp, matched for trinucleotide context and repeat masking), weft fits lower-order marginals via IPF [23] and measures excess coupling via Amari Kullback–Leibler divergence $G^2$ [24]. Contrasting two mutation classes across trinucleotide strata *S*, stratified $S \times 2 \times 2 \times 4^k$ common-interaction IPF (9 df per base pair) removes Simpson pooling bias and defines $G^2_{\mathrm{dd}}$, with family-wise error controlled via 1,000–2,000 stratified Westfall–Young max-*T* permutations [25] and generalised Pareto tail fitting [26]. Hairpin stems in Fig. 1c count contiguous Watson–Crick pairing outward from closing pair (−3,+1) of the 3-nt loop (−2..0), whereas linear controls exclude pairing at (−4,+2) and evaluate a high-purity ($P \ge 0.95$) single-TCA restriction ladder (Supplementary Table S1).

---

### 4.2 Reverse-complement parity decomposition of $\mathbb{R}^3 \otimes \mathbb{R}^3$

For any dinucleotide pair relative to the mutated pyrimidine, centred orthogonal contrasts map {A, C, G, T} onto three orthonormal single-base vectors $\mathbb{R}^3$ ($\chi_R$: A,G vs C,T; $\chi_S$: C,G vs A,T; $\chi_K$: G,T vs A,C), spanning a 9-df interaction space $\mathbb{R}^3 \otimes \mathbb{R}^3$ orthogonal to all single-base marginals. Reverse-complement exchange $\mathcal{R}$ maps a 5′→3′ dinucleotide $(b_1, b_2)$ onto its complementary strand partner $(\overline{b_2}, \overline{b_1})$—for example mapping (G,T) onto (A,C) on the complementary strand of the same (+2,+3) step—combining position reversal with Watson–Crick base complementation. Because complementation preserves $\chi_S$ while reversing $\chi_R$ and $\chi_K$, $\mathcal{R}$ satisfies $\mathcal{R}^2 = I$ and splits the nine basis matrices orthogonally ($b_{\mathrm{odd}}^\top b_{\mathrm{even}} < 6.9 \times 10^{-16}$) into a 6-df symmetric subspace (RC-even, eigenvalue +1: diagonal *RR*, *SS*, *KK* and *RK*+*KR*, *RS*−*SR*, *SK*−*KS*) and a 3-df strand-polar subspace (RC-odd, eigenvalue −1: *RK*−*KR*, *RS*+*SR*, *SK*+*KS*). Symmetric B-DNA tables ($\Delta G^\circ_{37}$, Roll, Twist [19, 20]) reside entirely inside RC-even. Stratified IPF-reweighted score vectors $U \in \mathbb{R}^9$ and Fisher matrices $I \in \mathbb{R}^{9 \times 9}$ [24] (eigenvalue floor $10^{-12}$, relative cutoff $10^{-3}$) define $T_{\mathrm{sub}} = (P_{\mathrm{sub}} U)^\top (P_{\mathrm{sub}} I P_{\mathrm{sub}})^+ (P_{\mathrm{sub}} U)$, while conditional tests orthogonal to nuisance subspace $B_\perp$ invert the Schur complement of $I$ (or sandwich covariance $V_{\mathrm{sand}}$).

---

### 4.3 Cluster-robust inference, equivalence bounds, random-subspace nulls, and clustering controls

Directional estimates project cluster-stratified tables onto the unit (+2,+3) template learned in PCAWG development donors via cluster-robust variance (CR1) [48]:
$$\hat\gamma = \frac{\sum_{k=1}^K s_k}{\sum_{k=1}^K h_k}, \quad \mathrm{SE}_{\mathrm{CR1}}(\hat\gamma) = \frac{\sqrt{\frac{K}{K-1}\sum_{k=1}^K (s_k - \hat\gamma h_k)^2}}{\sum_{k=1}^K h_k},$$
taking $\mathrm{SE} = \max(\mathrm{SE}_{\mathrm{model}}, \mathrm{SE}_{\mathrm{CR1}})$ with Student $t_{K-1}$ degrees of freedom, $K_{\mathrm{eff}} = (\sum h_k)^2 / \sum h_k^2$, and exact $2^K$ ($K \le 20$) or 2,000-draw sign-flip *p*-values (floors $h_k > 10^{-12}\max h_k$ and $h_k > 10^{-14}$). On this frozen-template scale, $\hat\gamma = 0$ indicates zero differential coupling along the PCAWG development vector and $\hat\gamma = 1$ equals the full development-set interaction amplitude; the practical null ceiling +0.25 for SBS13 C>A versus SBS2 C>T corresponds to one-quarter of that reference scale, while TOST [49] bounds of ±0.30 span roughly half of the external tumour $\hat\gamma$ using delete-1 cluster jackknife SEs, with family-wise $\alpha = 0.05$ controlled via Holm–Bonferroni [50].

Germline chromosome scans sum residuals over contiguous 50-kb blocks for sandwich covariance tests. To test 3-df B-DNA specificity inside 6-df RC-even, $M = 10,000$ Haar-uniform random orthonormal 3-df frames $Q \in \mathrm{Gr}(3, 6)$ were generated via QR factorisation of i.i.d. standard normal matrices to compute the null $\chi^2$-share ($T_3/T_{\mathrm{RCE}}$) distribution. For clustering sensitivity analyses, nearest-neighbour distance $d_{\mathrm{nn}}$ was evaluated per donor and chromosome after ≥ 10 bp deduping (≤ 2 kb versus > 20 kb, ≤ 10 kb versus > 10 kb, and strict kataegis with $\ge 3$ APOBEC SNVs within ±10 kb and $d_{\mathrm{nn}} \le 1\text{ kb}$), and homopolymer sensitivity excluded SNVs with any $\ge 4$ bp run across −5 to +5 bp symmetrically in foreground and controls.

---

### 4.4 Bilateral pan-signature models and calibrated mixture checks

At (+2,+3) and (−3,−2), 32 pentanucleotide counts are normalised against human genome opportunity tables (Code and data availability). Nested Poisson log-linear models step through uniform offset (M0), base composition (M1), single-site marginals (M2), and pairwise couplings (M3), plus a constrained mixture baseline requiring held-out log-likelihood gain in $\ge 4$ of 5 cluster folds. Purity retention contrasts matched samples ($M \ge 7$, $K_{\mathrm{eff}} \ge 3.0$) between moderate ($P \ge 0.70$) and high ($P \ge 0.95$) posterior purity ($R_{\mathrm{proj}} = \alpha_{95}/\alpha_{70}$, 2,000 cluster bootstraps) against two calibrated synthetic mixture families matching observed contamination levels (Supplementary Table S4). Two preserved IPF solvers yield identical symmetry estimates with distinct archived convergence rules.

---

### 4.5 Cohorts, held-out design, polarisation, and post-hoc sensitivity controls

Development splits (PCAWG discovery donors, 1000 Genomes chromosome 22) were separated from held-out splits (PCAWG validation donors, non-overlapping external tumours, 1000 Genomes chromosomes 18 and 20) and independent follow-up cohorts (deCODE 2025, CEPH 2019, HGDP chromosome 21, metastatic POG570, normal epithelium, and yeast knockouts), with contrasts, frozen templates, and bounds fixed prior to evaluating held-out cohorts. Cohort details, negative results, and corrections appear in Supplementary Note 1 and Supplementary Table S5.

Tumour catalogues [8, 29] passed reference checks on build 37 after removing overlapping PCAWG donors, deconvolutions below 0.70, and artefact exposures above 5% (SBS43–60). In germline cohorts [42–45], 1000 Genomes (build 38, no allele-frequency filter) and HGDP (chromosome 21, including AC = 1 singletons) use unpolarised REF→ALT pyrimidine orientation, whereas deCODE 2025 DNMs (206,639 SNVs) derive from Palsson *et al.* [43]. All post-hoc sensitivity controls—true +1 = A YTCA/RTCA motifs in POG570, build-matched transcription strand (Ensembl GRCh37.87 and GENCODE v46, excluding dual-strand gene overlaps and checking external SBS7a/SBS4 polarity first), mirrored 2×2 rate/outcome pairs, Haar random-subspace nulls, clustered-versus-dispersed nearest-neighbour distances, and symmetric $\ge 4$ bp homopolymer exclusions—were executed post hoc on previously evaluated cohorts without altering primary pass counts.

---

## Code and data availability

The unified repository (https://github.com/ojr-projects/weft-repair) ships the Rust `weft` interaction scanner (`rust/`, `python/weft_cli.py`, demo `examples/run_demo.py`) and the `weft-repair` Python package (`src/weft_repair/`, `scripts/`, `polbar/`, `weft_v1_discovery/`). Reproducibility utilities include the one-command germline projection script (`examples/run_germline_projection.py`), the `YTCA`/`RTCA` and transcription-strand control runner (`scripts/p3_posthoc_ytca_and_tcr.py`, `results/p3_posthoc_ytca_and_tcr.json`), and the mirrored 2×2, Haar-null, clustering, and homopolymer diagnostic runner (`scripts/p3_posthoc_r2_diagnostics.py`, `results/p3_posthoc_r2_diagnostics.json`), alongside all plotting scripts (`scripts/plot_*.py`), PDF builder (`scripts/build_manuscript_pdf.py`), parity verifiers (`scripts/verify_*.py`), and unit tests (`tests/`).

Supplementary Table S5 maps every plain-language cohort and contrast name to its repository script or result file. AI-assisted development and author responsibility: statistical implementation was carried out by Gemini Neon, independent statistical and code auditing by Claude Fable 5.2, and figure design and typesetting by Claude Opus 5.5, all under the direction of the author, who takes full responsibility for the analyses and their interpretation.

---

## References

[1] Chan, K., Resnick, M. A. & Gordenin, D. A. (2013). The choice of nucleotide inserted opposite abasic sites formed within chromosomal DNA reveals the polymerase activities participating in translesion DNA synthesis. *DNA Repair* **12**, 878–889. https://doi.org/10.1016/j.dnarep.2013.07.008

[2] Mertz, T. M. et al. (2023). Genetic inhibitors of APOBEC3B-induced mutagenesis. *Genome Res.* **33**, 1568–1581. https://doi.org/10.1101/gr.277430.122

[3] Hoopes, J. I., Hughes, A. L., Hobson, L. A., Cortez, L. M., Brown, A. J. & Roberts, S. A. (2017). Avoidance of APOBEC3B-induced mutation by error-free lesion bypass. *Nucleic Acids Res.* **45**, 5243–5254. https://doi.org/10.1093/nar/gkx169

[4] Dennen, M. S., Kockler, Z. W., Roberts, S. A., Burkholder, A. B., Klimczak, L. J. & Gordenin, D. A. (2024). Hypomorphic mutation in the large subunit of replication protein A affects mutagenesis by human APOBEC cytidine deaminases in yeast. *G3* **14**, jkae196. https://doi.org/10.1093/g3journal/jkae196

[5] Petljak, M. & Maciejowski, J. (2020). Molecular origins of APOBEC-associated mutations in cancer. *DNA Repair* **94**, 102905. https://doi.org/10.1016/j.dnarep.2020.102905

[6] Petljak, M. et al. (2022). Mechanisms of APOBEC3 mutagenesis in human cancer cells. *Nature* **607**, 799–807. https://doi.org/10.1038/s41586-022-04972-y

[7] Alexandrov, L. B. et al. (2020). The repertoire of mutational signatures in human cancer. *Nature* **578**, 94–101. https://doi.org/10.1038/s41586-020-1943-3

[8] ICGC/TCGA Pan-Cancer Analysis of Whole Genomes Consortium (2020). Pan-cancer analysis of whole genomes. *Nature* **578**, 82–93. https://doi.org/10.1038/s41586-020-1969-6

[9] Alexandrov, L. B. et al. (2013). Signatures of mutational processes in human cancer. *Nature* **500**, 415–421. https://doi.org/10.1038/nature12477

[10] Shiraishi, Y. et al. (2015). A simple model-based approach to inferring and visualizing cancer mutation signatures. *PLoS Genet.* **11**, e1005657. https://doi.org/10.1371/journal.pgen.1005657

[11] Aggarwala, V. & Voight, B. F. (2016). An expanded sequence context model broadly explains variability in polymorphism levels across the human genome. *Nat. Genet.* **48**, 349–355. https://doi.org/10.1038/ng.3511

[12] Carlson, J. et al. (2018). Extremely rare variants reveal patterns of germline mutation rate heterogeneity in humans. *Nat. Commun.* **9**, 3753. https://doi.org/10.1038/s41467-018-05936-5

[13] Bethune, J., Kleppe, A. & Besenbacher, S. (2022). A method to build extended sequence context models of point mutations and indels. *Nat. Commun.* **13**, 7884. https://doi.org/10.1038/s41467-022-35596-5

[14] Adams, C. J. et al. (2023). Regularized sequence-context mutational trees capture variation in mutation rates across the human genome. *PLoS Genet.* **19**, e1010807. https://doi.org/10.1371/journal.pgen.1010807

[15] Seplyarskiy, V. B. et al. (2023). A mutation rate model at the basepair resolution identifies the mutagenic effect of polymerase III transcription. *Nat. Genet.* **55**, 2235–2242. https://doi.org/10.1038/s41588-023-01562-0

[16] Laursen, R., Maretty, L. & Hobolth, A. (2022). A flexible model-based framework for robust estimation of mutational signatures. *arXiv* arXiv:2207.02677. https://arxiv.org/abs/2207.02677

[17] Laursen, R., Pelizzola, M., Maretty, L. & Hobolth, A. (2026). Integrating opportunities and parametrized signatures for improved mutational processes estimation in extended sequence contexts. *arXiv* arXiv:2604.21662. https://arxiv.org/abs/2604.21662

[18] Zhu, Y., Neeman, T. M., Yap, V. B. & Huttley, G. A. (2017). Statistical methods for identifying sequence motifs affecting point mutations. *Genetics* **205**, 843–856. https://doi.org/10.1534/genetics.116.195677

[19] SantaLucia, J. Jr. (1998). A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. *Proc. Natl Acad. Sci. USA* **95**, 1460–1465. https://doi.org/10.1073/pnas.95.4.1460

[20] Olson, W. K., Gorin, A. A., Lu, X.-J., Hock, L. M. & Zhurkin, V. B. (1998). DNA sequence-dependent deformability deduced from protein–DNA crystal complexes. *Proc. Natl Acad. Sci. USA* **95**, 11163–11168. https://doi.org/10.1073/pnas.95.19.11163

[21] Duan, C., Huan, Q., Chen, X., Wu, S., Carey, L. B. & He, X. (2018). Reduced intrinsic DNA curvature leads to increased mutation rate. *Genome Biol.* **19**, 132. https://doi.org/10.1186/s13059-018-1525-y

[22] Liu, Z. & Samee, M. A. H. (2023). Structural underpinnings of mutation rate variations in the human genome. *Nucleic Acids Res.* **51**, 7184–7197. https://doi.org/10.1093/nar/gkad551

[23] Deming, W. E. & Stephan, F. F. (1940). On a least squares adjustment of a sampled frequency table when the expected marginal totals are known. *Ann. Math. Statist.* **11**, 427–444. https://doi.org/10.1214/aoms/1177731829

[24] Amari, S.-I. (2001). Information geometry on hierarchy of probability distributions. *IEEE Trans. Inf. Theory* **47**, 1701–1711. https://doi.org/10.1109/18.930911

[25] Westfall, P. H. & Young, S. S. (1993). *Resampling-based multiple testing: examples and methods for p-value adjustment*. Wiley, New York. ISBN 978-0-471-55761-6

[26] Knijnenburg, T. A. et al. (2009). Fewer permutations, more accurate P-values. *Bioinformatics* **25**, i161–i168. https://doi.org/10.1093/bioinformatics/btp211

[27] Buisson, R. et al. (2019). Passenger hotspot mutations in cancer driven by APOBEC3A and mesoscale genomic features. *Science* **364**, eaaw2872. https://doi.org/10.1126/science.aaw2872

[28] Langenbucher, A. et al. (2021). An extended APOBEC3A mutation signature in cancer. *Nat. Commun.* **12**, 1602. https://doi.org/10.1038/s41467-021-21891-0

[29] Pleasance, E. et al. (2020). Pan-cancer analysis of advanced patient tumors reveals interactions between therapy and genomic landscapes. *Nat. Cancer* **1**, 452–468. https://doi.org/10.1038/s43018-020-0050-6

[30] Haradhvala, N. J. et al. (2016). Mutational strand asymmetries in cancer genomes reveal mechanisms of DNA damage and repair. *Cell* **164**, 538–549. https://doi.org/10.1016/j.cell.2015.12.050

[31] Seplyarskiy, V. B. et al. (2016). APOBEC-induced mutations in human cancers are strongly enriched on the lagging DNA strand during replication. *Genome Res.* **26**, 174–182. https://doi.org/10.1101/gr.197046.115

[32] Hoopes, J. I. et al. (2016). APOBEC3A and APOBEC3B preferentially deaminate the lagging strand template during DNA replication. *Cell Rep.* **14**, 1273–1282. https://doi.org/10.1016/j.celrep.2016.01.021

[33] Petryk, N. et al. (2016). Replication landscape of the human genome. *Nat. Commun.* **7**, 10208. https://doi.org/10.1038/ncomms10208

[34] Liu, Y., Wu, X., d'Aubenton-Carafa, Y., Thermes, C. & Chen, C.-L. (2023). OKseqHMM: a genome-wide replication fork directionality analysis toolkit. *Nucleic Acids Res.* **51**, e22. https://doi.org/10.1093/nar/gkac1239

[35] Chan, K. et al. (2015). An APOBEC3A hypermutation signature is distinguishable from the signature of background mutagenesis by APOBEC3B in human cancers. *Nat. Genet.* **47**, 1067–1072. https://doi.org/10.1038/ng.3378

[36] Wang, Y. et al. (2023). APOBEC mutagenesis is a common process in normal human small intestine. *Nat. Genet.* **55**, 246–254. https://doi.org/10.1038/s41588-022-01296-5

[37] Lawson, A. R. J. et al. (2020). Extensive heterogeneity in somatic mutation and selection in the human bladder. *Science* **370**, 75–82. https://doi.org/10.1126/science.aba8347

[38] Puzon, A. et al. (2026). Distinct repair processes produce APOBEC-induced deletions, tandem substitutions, and complex mutations in yeast and human cells. *Proc. Natl Acad. Sci. USA* **123**, e2609794123. https://doi.org/10.1073/pnas.2609794123

[39] Taylor, B. J. M. et al. (2013). DNA deaminases induce break-associated mutation showers with implication of APOBEC3B and 3A in breast cancer kataegis. *eLife* **2**, e00534. https://doi.org/10.7554/eLife.00534

[40] Machado, H. E. et al. (2022). Diverse mutational landscapes in human lymphocytes. *Nature* **608**, 724–732. https://doi.org/10.1038/s41586-022-05072-7

[41] Zou, X. et al. (2021). A systematic CRISPR screen defines mutational mechanisms underpinning signatures caused by replication errors and endogenous DNA damage. *Nat. Cancer* **2**, 643–657. https://doi.org/10.1038/s43018-021-00200-0

[42] Byrska-Bishop, M. et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* **185**, 3426–3440. https://doi.org/10.1016/j.cell.2022.08.004

[43] Palsson, G. et al. (2025). Complete human recombination maps. *Nature* **639**, 700–707. https://doi.org/10.1038/s41586-024-08450-5

[44] Sasani, T. A. et al. (2019). Large, three-generation human families reveal post-zygotic mosaicism and variability in germline mutation accumulation. *eLife* **8**, e46922. https://doi.org/10.7554/eLife.46922

[45] Bergström, A. et al. (2020). Insights into human genetic variation and population history from 929 diverse genomes. *Science* **367**, eaay5012. https://doi.org/10.1126/science.aay5012

[46] Moore, L. et al. (2021). The mutational landscape of human somatic and germline cells. *Nature* **597**, 381–386. https://doi.org/10.1038/s41586-021-03822-7

[47] Abascal, F. et al. (2021). Somatic mutation landscapes at single-molecule resolution. *Nature* **593**, 405–410. https://doi.org/10.1038/s41586-021-03477-4

[48] Cameron, A. C. & Miller, D. L. (2015). A practitioner's guide to cluster-robust inference. *J. Hum. Resour.* **50**, 317–372. https://doi.org/10.3368/jhr.50.2.317

[49] Schuirmann, D. J. (1987). A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. *J. Pharmacokinet. Biopharm.* **15**, 657–680. https://doi.org/10.1007/BF01068419

[50] Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scand. J. Stat.* **6**, 65–70. https://www.jstor.org/stable/4615733

---

## Supplementary material

### Supplementary Note 1 | Negative results, analytical deviations, and data-processing corrections

Development and held-out dataset partitions (PCAWG discovery versus held-out validation donors versus external non-overlapping tumours, alongside 1000 Genomes chromosomes 22, 18, and 20), outcome contrasts, frozen projection directions, and equivalence bounds were locked before inspecting held-out data. All negative findings, analytical refinements, cohort overlaps, and bug fixes are recorded openly:

1. Germline mirrored controls and random-subspace null falsification: Mirrored 2×2 rate contrasts across 1000 Genomes chromosome 20, deCODE DNMs, and HGDP chromosome 21 revealed strong RC-odd structure at upstream (−3,−2) (even/odd conditional per-df ratios 0.16–0.35), refuting any general upstream-even versus downstream-odd rule. Inside 6-df RC-even at (−5,−4), the 3-df B-DNA basis ($\Delta G^\circ_{37}$, Roll, Twist) did not beat 10,000 Haar random 3-df rotations in two of three cohorts (*p* = 0.311 on chromosome 20; *p* = 0.228 in deCODE) and was driven largely by palindromic AT depletion rather than specific thermodynamic localisation.
2. Negative pan-signature and correlation outcomes: In external tumours, SBS40 C>A failed fold replication (+8.20 nats, 3 of 5 folds) despite 45,222 mutations. SBS7a C>T at (−3,−2) lost purity retention in held-out PCAWG (*R* = 0.709, below the lower-bound criterion tightened before external testing) and is reported descriptively only, while SBS2 C>T (25 samples, all within the 57-sample SBS13 cohort) had a lower 95% confidence bound (0.8339) below the maximum synthetic mixture draw (0.8430) and is downgraded to a coupled subset rather than an independent second anchor. An exploratory cross-signature rank correlation dropped from 0.6214 in PCAWG development to 0.3250 (*p* = 0.1134) in held-out PCAWG and is not claimed.
3. Underpowered and donor-concentrated normal or AID cohorts: Low-count CEPH trios (9,372 DNMs), duplex NanoSeq (10,597 SNVs), Taylor 2013 yeast AID/A3G (7,274 SNVs), and Machado 2022 B-cell AID (8,771 SNVs) lie above the $\gamma \approx 0.25$ detection limit and are reported as underpowered/inconclusive. Moore 2021 normal calls concentrate 89.49% in three donors shared with Wang 2023 ($K_{\mathrm{eff}} = 2.77$), Lawson 2020 relies on 10 donors (exact sign-flip *p* = 0.06445), and Wang 2023 fails the C>A-versus-C>T bound (+0.3895) due to SBS18 C>A admixture.
4. Minus-strand indexing fix in POG570: The initial POG570 execution carried a minus-strand coordinate bug inverting half of the replication-fork assignments, flattening lagging-strand bias (0.992×) and failing equivalence ($\Delta\gamma = +0.2093 \pm 0.0787$, $p_{\mathrm{TOST}} = 0.125$). Correcting that offset restored 1.952× lagging excess (1.55–1.62× per OK-Seq lineage) and passed equivalence constitutively ($\Delta\gamma = -0.0496 \pm 0.0567$) and in each individual cell line; both runs are archived together in Supplementary Table S2.
5. Post-hoc sensitivity controls: True +1 = A YTCA/RTCA checks, build-matched transcription-strand (TS versus NTS) TOST, mirrored 2×2 comparisons, Haar random-subspace nulls, nearest-neighbour clustering stratification, ≥ 4 bp homopolymer exclusions, and relative information floor checks in the CR1 estimator were carried out post hoc on previously evaluated cohorts and are reported separately without modifying primary pass tallies.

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

### Supplementary Table S2 | Somatic APOBEC, mirrored 2×2, germline, *de novo* mutation and post-hoc confounder controls

| Cohort and contrast | Primary estimates | Mirrored (−3,−2) / Haar null | Post-hoc confounder controls (±0.30 TOST) |
|---|---|---|---|
| PCAWG development (91 donors) | C>G vs C>A +0.9259; C>A vs C>T −0.1027; *T* = 253.9, 414.4 | — | RFD +0.1006 ± 0.0921 |
| PCAWG held-out (81 donors) | C>G vs C>A +0.8242; C>A vs C>T −0.0055; *T* = 307.5, 408.2 | — | RFD −0.1407 ± 0.0715 (1.437× lag; CI excl. 0) |
| External non-PCAWG (307 samples) | C>G vs C>A +0.6375 (*p* = $5.06 \times 10^{-36}$); C>A vs C>T +0.1052; *T* = 798.3, 1,399.7 | (+2,+3) vs (−3,−2) E/O: CG/CT 0.511 → 2.524 ($T_9$ 2,428.9 → 460.0); CG/CA 0.756 → 4.181 | RFD −0.0356 ± 0.0366 (*p* = $5.05 \times 10^{-13}$); TS−NTS −0.1498 [−0.285, −0.015] (Holm *p* = 0.0147); ≤ 2 kb clust −0.0149 [−0.255, +0.225]; no-HP +0.6131 |
| POG570 metastatic WGS (199 donors) | Initial RFD +0.2093 (0.992×); corrected C>G vs C>A +0.6529 (*p* = $1.79 \times 10^{-21}$); C>A vs C>T +0.0630 | (+2,+3) vs (−3,−2) E/O: CG/CT 0.413 → 2.846 ($T_9$ 2,150.8 → 381.4); CG/CA 1.313 → 5.904 | Constitutive RFD −0.0496 ± 0.0567 (1.952×); 4 cell lines PASS; TS−NTS −0.0624 [−0.251, +0.126] (Holm *p* = 0.0133); YTCA +0.864, RTCA +0.744 (diff +0.066); ≤ 2 kb clust +0.0949; no-HP +0.6487 |
| 1000G chr22 / chr18 / chr20 | (−5,−4) $T_3$ = 18.49 / 44.26 / 22.66; (+2,+3) VCN CG vs CT *Z* = +6.20 / +6.72 / +7.05; CA vs CT +4.87 / +8.84 / +6.95 | Chr20 rate E/O (−5,−4) 2.47×, (−3,−2) 0.28×, (+2,+3) 1.94×; Haar null *p* = 0.311 (63.7% vs 49.7%); VCN (−3,−2) CA/CT *Z* = +4.26 | Chr20 intergenic VCN *Z* = +5.65 (CG), +6.30 (CA); paired TS−NTS *p* ≥ 0.0545; no-HP (−5,−4) $T_9$ = 43.78 (E/O 2.47× → 0.62×), (+4,+5) $T_9$ = 6.99 |
| deCODE 2025 & CEPH 2019 DNMs | deCODE: $T_3$ = 34.64, $T_9$ = 43.30, VCN *Z* = +2.73, +4.50; CEPH: 0/4 (*N* = 9,372; pooled TV +2.88) | deCODE rate E/O (−5,−4) 1.95×, (−3,−2) 0.16×, (+2,+3) 3.88×; Haar null *p* = 0.228 (74.5% vs 53.0%) | Parental 2×2 contrast *p* ≥ 0.83; non-oNCO *Z* = +2.29 / +3.83 |
| HGDP 929 chr21 | $T_3$ = 27.07, $T_9$ = 59.34 (singletons $T_3$ = 15.1); VCN *Z* = +4.34 / +4.75 | Rate E/O (−5,−4) 4.58×, (−3,−2) 0.35×, (+2,+3) 2.57×; Haar null *p* = 0.0236 (95.3% vs 55.1%) | Unpolarised REF→ALT variants |

### Supplementary Table S3 | Normal epithelium, donor concentration, yeast genetics, AID power boundaries and exploratory knockouts

| Dataset / lineage | Sample / donor concentration | Key estimates | Guardrails and interpretation |
|---|---|---|---|
| Wang 2023 small intestine | 57 crypts / 21 donors | C>G vs C>A +0.4152 (*p* = 0.0012); C>A vs C>T +0.3895; C>G vs C>T +0.8593 | C>G:C>A = 1.34:1 (SBS18 C>A admixture) |
| Lawson 2020 bladder | 17 WGS / 10 donors | C>G vs C>A +0.5334 ($t_9$ *p* = 0.013; sign-flip *p* = 0.06445); C>G vs C>T +0.7446 | C>G:C>A = 6.1:1; small sample count (*K* = 10) |
| Moore 2021 pan-body | Top-3 donors 89.49%; $K_{\mathrm{eff}}$ = 2.77 | 3-df B-DNA 6.05; 9-df (−5,−3) 33.23 (RC-even 27.64 > RC-odd 9.72); RC-odd *Z* = +3.10, +3.02 | Shared donors with Wang 2023; germline leakage unexcluded |
| Abascal 2021 NanoSeq | 67 samples / 37 donors ($K_{\mathrm{eff}}$ = 17.15) | 3-df RC-even $T_3$ = 8.76 (Holm *p* = 0.1304); remaining endpoints null | Underpowered (0/4 primary pass) |
| Puzon 2026 yeast | 29 *mph1Δ* / 52 WT / 17 *ung1Δ* clones | C>G vs C>T +0.2452; C>G vs C>A +0.8099; vs *ung1Δ* +0.1577; C>T controls −0.0530 / −0.0186 | Consistent with post-Ung1 bypass; (+5,+6) +0.3139 |
| Taylor 2013 / Machado 2022 | 7,274 yeast / 8,771 memory B-cell WRC SNVs | Yeast AID/A3G −0.14 / −0.13; Human B-cell WRC +0.47 [−5.4, +6.4] | Inconclusive power boundary; non-AID VCN replicates |
| Petljak 2022 & Zou 2021 | 194 clones (125k) & 13k matched SNVs | *REV1*-intact +2..+7 *Z* = +3.2..+14.1; *REV1* KO CI [+0.40, +1.14]; *UNG2* KO 96.6% C>T | Exploratory development-set benchmark only |

### Supplementary Table S4 | Pan-signature generalisation, sanity transfer and calibrated mixture tests

| Test category | Contrast | Development donors | Held-out PCAWG donors | External tumours | Notes / status |
|---|---|---|---|---|---|
| Class transfer | SBS17b T>G at (+2,+3) | +2,826.02 (5/5) | +2,594.55 (5/5) | +2,085.41 (5/5; vs mix +329.28) | Pass (M3 > M2) |
| Class transfer | SBS7a C>T at (+2,+3) / (−3,−2) | +629.47 / +417.56 | +302.33 / +478.59 | +2,260.91 / +1,565.90 (5/5) | Pass (purity caveats) |
| Class transfer | SBS13 C>G / SBS2 C>T / SBS1 C>T | +148.8 / +52.8 / +55.9 | +115.2 / +62.7 (4/5) / +81.7 | +449.92 / +194.01 / +98.78 (5/5) | Pass |
| Class transfer | SBS40 C>A at (+2,+3) | +54.04 (5/5) | +47.72 (5/5) | +8.20 (3/5 folds; N = 45,222) | Non-replication at power |
| Single-trinuc transfer | SBS17b CTT>G; SBS7a TCC>T; SBS13 TCA>G | +1,764.9 / +313.6 / +102.4 | +1,677.1 / +233.2 / +92.9 | +1,363.5 / +1,354.5 / +289.5 | Pass (all contexts) |
| Anti-mixture purity | SBS17b T>G at (+2,+3) | *R* = 1.052 (M=28) | *R* = 1.049 (M=27) | *R* = 1.0473 [1.021, 1.077] (M=32) | Primary non-APOBEC signal |
| Anti-mixture purity | SBS13 C>G at (+2,+3) | *R* = 0.984 (M=10) | *R* = 0.994 (M=7, $K_{\mathrm{eff}}$<3) | *R* = 1.0399 [1.008, 1.091] (M=57) | Primary APOBEC signal |
| Anti-mixture purity | SBS2 C>T at (+2,+3) (subset) | *R* = 0.973 (M=6) | *R* = 0.962 (M=4) | *R* = 0.9577 [0.834, 1.045] (M=25) | Subset of SBS13; draw ≤ 0.843 |
| Anti-mixture purity | SBS7a C>T at (−3,−2) | *R* = 1.168 | *R* = 0.709 (0.536–0.892) | Diagnostic only (1.057) | Demoted after held-out loss |
| Transfer sanity check | RC-odd projection AUCs vs M2 control | 0.854–0.974 | 0.836–0.933 | 0.828–0.959 vs 0.494–0.526 ctrl | Internal transfer check |
| Germline transfer | SBS5 → 1000G (C>G/T/A, T>A/G) | +16.0 to +46.9 nats | +32.1 to +123.6 nats | +13.6 to +87.0 nats (T>G vs mix −10.8) | Above additive M2 only |
| Cross-sig corr. | Polarity vs consistency rank corr. | ρ = 0.6214 | ρ = 0.3250 (*p* = 0.1134) | Not tested (withdrawn) | Did not replicate |

### Supplementary Table S5 | Provenance and traceability: cohort accessions, shared-cohort ledger and repository artefact keys

| Manuscript concept / cohort | Genome and accessions | Repository script, result or identifier key | Notes and shared-cohort linkage |
|---|---|---|---|
| Stage-0 PCAWG 50/50 and hairpin closure | hg19 (1,831 donors: 920/911 split) | `splits/pcawg_v1/`; `weft_v1_discovery/results/second_pass_closure/second_pass_closure.json` | Initial scan and closing-pair stem titration |
| Pan-signature model suite | hg19 + 1000G (chr22/chr18/chr20) | `polbar/scripts/` & `polbar/results/` (`R_proj_matched`, `max_expected_R_proj`) | Shares PCAWG, non-PCAWG, and 1000G w/ somatic arm |
| Core tumour and 1000G scripts | PCAWG + nonPCAWG + 1000G | `scripts/v03_*.py`, `scripts/v04_*.py`; `results/v0{1,3,4}_*.json`; `examples/run_germline_projection.py` | Frozen `b_23`/`b_odd` template and held-out evaluations |
| Trio DNMs and PCR-free germline | deCODE (GRCh38), CEPH (hg19), HGDP (GRCh38) | `scripts/p3a_germline_dnm_hgdp_confirmatory.py`; `results/p3a_*.json` | Independent cohorts; zero reference mismatches |
| Metastatic WGS and multi-lineage OK-Seq | POG570 + IMR90/GM06990/K562/HeLa S3 | `scripts/p3b_pog570_somatic_confirmatory.py`; archived initial & strand-corrected JSONs | Independent metastatic cohort; strand fix archived |
| Normal tissues, yeast, and post-hoc controls | Wang/Lawson/NanoSeq/Moore; Puzon/Taylor/Machado | `scripts/p3{c,e}_*.py`; `scripts/p3_posthoc_{ytca_and_tcr,r2_diagnostics}.py`; `results/p3_posthoc_*.json` | Includes `YTCA`/`RTCA`, TCR, mirrored 2×2, Haar & clustering |
