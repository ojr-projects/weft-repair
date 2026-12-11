# Downstream (+2,+3) sequence context biases APOBEC C>G mutagenesis in a strand-specific manner

Oliver J. Rimington

11 December 2026

## Abstract

**Motivation:** APOBEC cytidine deamination generates abasic sites whose bypass yields C>G, C>A, or C>T mutations alongside direct copying over uracil, yet what sequence context beyond the target trinucleotide biases C>G outcome choice has remained unknown.

**Results:** Combining the $4^k$ scanner weft with reverse-complement parity decomposition across cancer cohorts, normal tissues, yeast clones, and germline controls, we show that downstream (+2,+3) template context—synthesised 3′→5′ immediately before the lesion—biases co-primary SBS13 C>G-versus-C>A and C>G-versus-C>T outcomes. Across 417 independent whole-genome APOBEC tumours, single-position additive effects dominate (+2 adenine-versus-thymine odds ratios 3.21 and 2.46, explaining 88–91% of 15-df deviance across a fivefold raw C>G:C>A gradient from 3.77:1 to 20.15:1), persist within both YTCA and RTCA pentanucleotides, and show homogeneous effects across cancer types. After removing additive marginals, a non-additive 3-df strand-polar interaction replicates across four tumour cohorts ($\hat\gamma = +0.64\text{–}+0.82$) while attenuating sharply at mirrored (−3,−2) offsets. This bias persists on linear DNA and after homopolymer removal, stays bounded within ±0.30 across replication strand, transcription strand, YTCA/RTCA motifs, and ≤ 2 kb clustering (stronger externally in kataegis), transfers positively to normal human epithelium and yeast *mph1Δ*/*ung1Δ* clones, and reverses in germline controls.

**Conclusion:** Downstream (+2,+3) sequence generates an additive-dominated yet strand-polar bias favouring APOBEC C>G mutagenesis that cannot arise solely from unoriented duplex energetics, positioning the nascent primer–template duplex to influence translesion insertion.

---

## 1. Introduction

APOBEC3 cytidine deaminases convert cytosines within TC dinucleotides into uracils, initiating a branched mutagenic cascade whose mutation spectra underlie SBS2 (C>T) and SBS13 (C>G and C>A) across human cancers [1–8]. Once uracil-DNA glycosylase excises uracil to leave a non-instructive abasic site, replicative or translesion polymerases insert C (generating C>G, largely via REV1), T (generating C>A), or A (contributing to C>T alongside direct copying over unexcised uracil), whereas error-free template switching avoids point mutation altogether [1–3, 9]. More than a decade ago, Chan, Resnick and Gordenin [1] observed sharp, site-specific reversals between A and C insertion (yielding C>T versus C>G) opposite abasic sites at two positions (nucleotides 530 and 718) within the yeast *CAN1* reporter, yet the flanking sequence determinant remained unknown. Although subsequent work showed that the abundance of C>T relative to C>G shifts with single-stranded DNA substrate origin and replication stress [4–6], whether sequence context distal to the target trinucleotide independently biases translesion outcome choice in human tumours remains unresolved.

Standard mutational signatures summarise context over ±1 bp trinucleotides [7–9], while extended-context frameworks model longer windows through additive single-position weights [10] or regularised 5-mer to 9-mer parameterisations including Baymer and Roulette [11–17]. Zhu *et al.* [18] previously introduced log-linear tests of pairwise dinucleotide interactions, strand-symmetry contrasts, and marginal scans out to ±10 bp, concluding that distant pairwise terms are small in typical mutation sets, while DeWeerd *et al.* [19] noted a downstream preference for guanine at position +2 especially among APOBEC3A-driven C>T mutations in the YTCAG pentanucleotide. Even studies relating intrinsic DNA shape, curvature, and helical mechanics to mutation rate variation [20–23] aggregate sequence properties without decomposing their symmetry under strand inversion, leaving open whether downstream nucleotides selectively alter C>G versus C>A or C>T outcome choice across APOBEC substrates, how much variance comes from additive base preferences versus pairwise coupling, and whether strand-polar asymmetry survives upstream mirror and biological confounder controls.

Reverse-complement parity offers a simple algebraic filter. Any property of an unoriented double-stranded B-DNA step—including stacking free energy, helical deformability, or symmetric dinucleotide frequency such as CpG, GpC, TpA, or ApT—is invariant under reverse-complement exchange (RC-even). Conversely, strand-polar interactions tied to 5′ → 3′ enzymatic orientation invert sign across strands (RC-odd). Because parity is a *necessary* rather than sufficient condition, an RC-odd component excludes purely unoriented duplex-step properties as the sole explanation without ruling out a co-occurring RC-even contribution such as primer-terminal base stacking, and parity alone diagnoses strand polarity rather than identifying a specific repair enzyme. Here we combine the compiled Rust scanner weft with single-position and orthogonal $\mathbb{R}^3 \otimes \mathbb{R}^3$ parity analyses across four tumour cohorts, human normal tissues, yeast knockouts, and human germline controls.

---

## 2. Results

### 2.1 Discovery scans separate upstream APOBEC hairpins from downstream (+2,+3) outcome divergence

To map non-additive pairwise context couplings across ±15 bp (excluding immediate ±1 bp neighbours, whose marginal composition is fixed within trinucleotide strata), we first scanned a 50/50 split of open-access PCAWG cancer genomes (1,831 donors; Fig. 1a) [8]. Using multi-marginal iterative proportional fitting (IPF) [24, 25] calibrated by 2,000 stratified Westfall–Young permutations [26] and generalised Pareto tail estimation [27], control-versus-control null screens remained well calibrated across 19 PCAWG cohorts (mean $\lambda_2 = 0.9931$) and 17 external whole-genome sequencing cohorts (zero false positives). Across held-out PCAWG donors, 244 of 275 exploratory pairwise couplings (88.7%) and 12 of 12 three-position couplings replicated at family-wise error rate below 0.05 (Fig. 1b; the replicated three-position APOBEC couplings reflect adjacent stem base pairs rather than loop-apex interaction). In 1,529 non-overlapping external whole genomes (excluding 149 shared PCAWG donors), 252 of 275 PCAWG-confirmed pairs replicated independently (log-odds correlation *r* = 0.9201), whereas contrasting clock-like SBS1 against SBS5 yielded zero hits.

Relative to additive order-1 models [10] and local 5-mer to 9-mer parameterisations [11–18], most replicated pairwise couplings (237 of 244) span positions beyond ±2 bp, with 141 uncharacterised long-range pairs linking non-adjacent bases up to 15 bp apart (Fig. 1b; Extended Data Fig. 1). Whereas Zhu *et al.*'s software supports 9-df log-linear tests across arbitrary offsets and empirically noted weak distant couplings in general spectra against genomic background [18], contrasting APOBEC outcomes (SBS2 versus SBS13) and testing structured hairpin substrates reveals high-magnitude distant couplings. Across 11 mutational processes in external tumours, pairwise interaction effect sizes correlated strongly with PCAWG (*r* = 0.908 across 232 pairs), while POLE exonuclease mutagenesis (SBS10a) confined all five significant pairs exclusively downstream (+2 to +6; Extended Data Fig. 1). Note that homopolymer masking was applied to the downstream (+2,+3) sensitivity tests below rather than this broad ±15 bp exploratory scan.

Matching foreground mutations against local ±500 bp controls separates total context preference from outcome choice. Because SBS1, SBS5, and SBS40 also depart from genomic background at (+2,+3), we contrasted SBS2 (C>T) against SBS13 (C>G and C>A) using stratified 2×2 difference-in-differences tests ($G^2_{\mathrm{dd}}$; Fig. 1c–d; Supplementary Table S1). Counting Watson–Crick stem pairing outward from closing pair (−3,+1) around the 3-nt loop (−2..0), a single closing pair yielded null enrichment, whereas stems of five or more base pairs rose monotonically for both SBS2 and SBS13 in held-out PCAWG (4.04–4.23×) and external tumours (3.57–4.13×) while SBS5 stayed flat (1.17×; Fig. 1c) [28, 29]. Conversely, progressively restricting 49 hyper-APOBEC external tumours down to linear, hairpin-free single-TCA sites retained strong (+2,+3) divergence between SBS2 and SBS13 ($G^2_{\mathrm{dd}} = 1,010.0 \to 161.9$, adjusted *p* = $1.41 \times 10^{-10}$, *r* = 0.83; Supplementary Table S1), with matching 16-cell log-odds profiles between hairpin and linear substrates (*r* = +0.9467 externally, +0.7656 in held-out PCAWG).

In pyrimidine-centred coordinates, a replicative or translesion polymerase copies the template strand 3′ → 5′, so template positions +3 and +2 are synthesised *before* the enzyme encounters the lesion at position 0 (Fig. 1d). Positions (+2,+3) therefore lie in the nascent primer–template duplex behind the polymerase active site during nucleotide insertion opposite an abasic site, while position +1 (adjacent to the lesion and likely strongest) is conditioned out alongside −1 by trinucleotide stratification. To test whether (+2,+3) reflects purely unoriented duplex properties or carries a strand-polar component, we decomposed the 9-df zero-marginal interaction matrix ($\mathbb{R}^3 \otimes \mathbb{R}^3$) orthogonally by reverse-complement swap-plus-complement parity into 6 RC-even and 3 RC-odd degrees of freedom (Fig. 1a; Methods 4.2).

---

### 2.2 Strand-specific single-position (+2,+3) bias, variance decomposition, and pentanucleotide stratification

Because an unoriented double-stranded B-DNA step (+2,+3) maps a dinucleotide $(b_1, b_2)$ onto $(\overline{b_2}, \overline{b_1})$ on the complementary strand—exchanging +2 = A with +3 = T—and any single unoriented Watson–Crick base pair preserves strand-complement marginal symmetry (+2 = A versus +2 = T), purely unoriented B-DNA properties cannot produce strand-polar positional asymmetry. Across our independent APOBEC whole-genome catalogue of 417 non-overlapping tumours (307 external non-PCAWG samples with 367,933 APOBEC SNVs and 110 APOBEC-positive POG570 metastatic tumours with 296,955 SNVs [30]; totalling 301,150 C>G, 40,465 C>A, and 323,273 C>T mutations; Fig. 2a–b; Table 1), downstream positions +2 and +3 violate both symmetries strongly for both co-primary outcome contrasts—SBS13 C>G versus C>A (which isolates strictly post-excision C-versus-T insertion opposite abasic sites) and SBS13 C>G versus SBS2 C>T (which matches Chan *et al.*'s A-versus-C contrast [1] at higher counts). Comparing reverse-complement-paired step positions shows sharp divergence between +2 = A (Mantel–Haenszel OR = 2.910 vs C>A, 2.764 vs C>T) and +3 = T (OR = 0.609 vs C>A, 0.852 vs C>T), while at single position +2, donor×trinucleotide-stratified adenine-versus-thymine odds ratios reach 3.21 (95% CI 3.03–3.41) for C>G versus C>A and 2.46 (2.40–2.53) for C>G versus C>T, replicating cleanly in held-out PCAWG (3.08 and 2.63), external non-PCAWG (3.04 and 2.50), and POG570 (3.47 and 2.42; all cluster-sandwich *p* $< 10^{-75}$; Supplementary Table S2). Specifically, +2 = A strongly favours C>G (raw C>G:C>A = 12.73:1 versus 5.38:1 at +2 = T), +2 = T and C deplete C>G (OR = 0.513 and 0.595 vs C>A), and +2 = G preferentially enriches SBS2 C>T relative to C>G (OR = 0.630 vs C>T; G-versus-C OR = 1.443 vs C>A, 1.151 vs C>T). At position +3, purines favour C>G over pyrimidines (A/T OR = 2.307 vs C>A, 1.512 vs C>T; G/C OR = 2.071 and 1.881). Across all 16 (+2,+3) dinucleotides, raw C>G:C>A spans 5.35-fold from 3.77:1 at TC (OR = 0.363) to 20.15:1 at AA (OR = 3.799; 10.48-fold OR span), while C>G:C>T spans 4.34-fold from 0.48:1 at CC (OR = 0.411) to 2.06:1 at AG (OR = 2.778; Table 1).

At mirrored upstream offsets (−3,−2), total 15-df deviance drops 2.1- to 2.7-fold in the pooled cohort (1.98- to 2.95-fold across individual cohorts: $G^2_{\mathrm{tot}} = 5,986.7$ vs 12,702.5 for C>G versus C>A; 15,041.2 vs 40,561.2 for C>G versus C>T pooled; Fig. 2c; Supplementary Table S2). Upstream position −2 also breaks base-pair symmetry (A/T OR = 1.536 vs C>A, 1.647 vs C>T), but with smaller overall deviance and a distinct pyrimidine profile: position −3 is near neutral (A/T OR = 1.186 vs C>A, 1.168 vs C>T), while position −2 elevates C>G at −2 = C (OR = 1.973 vs C>A, 1.546 vs C>T) and depletes it at −2 = T (0.512 and 0.574) with −2 = A near unity (0.997 and 1.179), consistent with upstream −2 pyrimidine enzyme preferences rather than downstream +2 = A C>G branching. Decomposing the full 15-df (+2,+3) table into orthogonal additive marginals (6 df) and residual pairwise couplings (9 df) demonstrates that single-position effects supply 91.2% of pooled total deviance (90.2% of weighted least-squares $R^2$) for C>G versus C>A (+2 alone 64.5%, +3 40.2%) and 87.7% of pooled deviance (87.4% $R^2$) for C>G versus C>T (+2 alone 71.2%, +3 24.8%; 85.0–92.1% across individual cohorts; Fig. 2d). The 9-df pairwise residual absorbs the remaining 8.8–12.3% of pooled deviance (9.9–12.6% $R^2$), within which the 3-df conditional RC-odd subspace accounts for 20.0% of pairwise deviance on C>G versus C>A and 31.2% on C>G versus C>T pooled (16.3–42.8% across individual cohorts; 1.9–3.9% of pooled $R^2$), compared with 8.8–13.5% of pooled pairwise deviance (0.7–1.1% of total $R^2$) at (−3,−2). Because pairwise deviations sit atop dominant +2/+3 main effects, marginal-inclusive 16-dinucleotide odds ratios correlate only moderately (*r* = 0.28–0.33) with marginal-free pairwise weights—explaining why TT (0.618) and CT (0.612) carry low overall odds ratios despite positive residual pairwise departures.

Empirical 1,536-context pentanucleotide stratification (checking −2 through +2 across YTCA, RTCA, YTCT, and RTCT) resolves the relation to DeWeerd *et al.* [19] and upstream APOBEC3 motif specificity (Fig. 2e; Supplementary Table S2). Within both YTCA (canonical APOBEC3A-preferred pentanucleotide) and RTCA, +2 = A strongly enriches C>G over both C>A (A/T OR = 5.43 and 4.89; 49.8% and 51.9% of C>G mutations at +2 = A versus 21.0% and 23.1% of C>T) and C>T (A/T OR = 4.39 and 4.25), whereas +2 = G accounts for the largest single-base share of C>T in both YTCA and RTCA (35.0% in YTCA, OR = 0.671; 30.6% in RTCA, OR = 0.691)—reproducing DeWeerd *et al.*'s +2 = G enrichment for YTCAG C>T mutagenesis [19] while showing that C>G translesion outcome choice carries a distinct, stronger +2 = A polarity across both YTCA and RTCA. Stratifying across all four TCN trinucleotides reveals genuine +1 heterogeneity (Fig. 2e): single-base +2 A/T odds ratios peak in TCA (5.26 vs C>A, 4.35 vs C>T) and TCG (3.57 and 3.02), attenuate in TCC (1.82 and 1.83), and drop to 1.83 vs C>A and 1.26 vs C>T in TCT (where +2 = T tilts mildly toward C>G against C>T inside YTCT, OR = 1.31, even as the residual 3-df strand-polar projection ($\hat\gamma$, detailed in Section 2.3) remains high for C>G versus C>T at +0.77 to +0.78 and moderate for C>G versus C>A at +0.41 to +0.48; Cochran's *Q* = 19.0–49.4, *p* $\le 2.69 \times 10^{-4}$ externally and in POG570). This TCT divergence reflects either direct primer-terminal (+1) interaction modulating downstream polymerase selectivity or greater non-APOBEC C>T dilution at TCT (since strictly post-excision C>G versus C>A retains a +2 A/T ratio of 1.83).

Across cancer types, the residual (+2,+3) strand-polar projection ($\hat\gamma$) on SBS13 C>G versus SBS2 C>T proved consistent with non-significant Cochran's *Q* heterogeneity across all four cohorts (Fig. 2f; Supplementary Table S2): held-out PCAWG spanned breast (+0.747, 21 informative), oesophagus (+0.626, 9), pancreas (+0.720, 6), ovary (+0.643, 4), biliary (+1.000, 3), and head and neck (+0.649, 3; *Q* = 7.21, df = 5, *p* = 0.206, $I^2 = 30.6\%$); external tumours spanned breast (+0.743, 168), lung (+0.589, 6), biliary (+0.995, 5), and pancreas (+0.864, 5; *Q* = 5.43, *p* = 0.143); and POG570 spanned breast (+0.777, 36), lung (+0.645, 19), colorectal (+0.734, 7), cervix (+0.736, 4), ovary (+0.718, 3), pancreas (+0.639, 3), and other tumours (+0.803, 3; *Q* = 8.09, *p* = 0.232). On C>G versus C>A, informative counts are breast-weighted in the earlier cohorts, whereas POG570 spans multiple powered organ groups—breast (+0.624, 22), lung (+0.539, 11), colorectal (+0.704, 5), and cervix (+0.827, 3)—with uniform effects (*Q* = 4.42, df = 3, *p* = 0.219, $I^2 = 32.2\%$).

### Table 1 | Downstream (+2,+3) dinucleotide ratios, single-base odds ratios, and mirrored (−3,−2) deviance split (*N* = 664,888 independent APOBEC SNVs)

| (+2,+3) / position or mirror comparison | *n*(C>G) | *n*(C>A) | *n*(C>T) | Raw C>G:C>A | C>G vs C>A OR (95% CI) | Raw C>G:C>T | C>G vs C>T OR (95% CI) |
|---|---|---|---|---|---|---|---|
| AA | 44,949 | 2,231 | 22,116 | 20.15 | 3.799 (3.510–4.112) | 2.03 | 2.941 (2.848–3.036) |
| AG | 28,436 | 1,897 | 13,784 | 14.99 | 2.941 (2.773–3.119) | 2.06 | 2.778 (2.666–2.896) |
| GA | 22,294 | 2,069 | 24,922 | 10.78 | 1.446 (1.365–1.533) | 0.89 | 0.991 (0.966–1.018) |
| AC | 16,942 | 1,850 | 13,382 | 9.16 | 1.368 (1.300–1.441) | 1.27 | 1.447 (1.408–1.487) |
| GG | 18,293 | 1,957 | 21,474 | 9.35 | 1.236 (1.162–1.315) | 0.85 | 0.915 (0.892–0.939) |
| AT | 22,810 | 2,910 | 18,363 | 7.84 | 1.137 (1.090–1.186) | 1.24 | 1.437 (1.401–1.474) |
| TA | 16,791 | 2,232 | 18,492 | 7.52 | 0.926 (0.879–0.976) | 0.91 | 0.937 (0.912–0.962) |
| CA | 13,386 | 2,107 | 18,702 | 6.35 | 0.812 (0.772–0.854) | 0.72 | 0.738 (0.718–0.759) |
| CG | 1,722 | 422 | 2,956 | 4.08 | 0.723 (0.638–0.818) | 0.58 | 0.594 (0.554–0.636) |
| GC | 15,773 | 2,569 | 27,108 | 6.14 | 0.701 (0.654–0.751) | 0.58 | 0.565 (0.548–0.583) |
| TG | 15,326 | 3,098 | 20,375 | 4.95 | 0.659 (0.622–0.699) | 0.75 | 0.770 (0.751–0.791) |
| TT | 33,647 | 5,699 | 29,570 | 5.90 | 0.618 (0.579–0.659) | 1.14 | 1.185 (1.150–1.222) |
| CT | 14,042 | 2,400 | 19,721 | 5.85 | 0.612 (0.573–0.653) | 0.71 | 0.652 (0.625–0.680) |
| GT | 14,164 | 3,171 | 28,957 | 4.47 | 0.464 (0.441–0.488) | 0.49 | 0.453 (0.435–0.473) |
| CC | 7,730 | 1,912 | 16,272 | 4.04 | 0.418 (0.379–0.461) | 0.48 | 0.411 (0.397–0.426) |
| TC | 14,845 | 3,941 | 27,079 | 3.77 | 0.363 (0.341–0.386) | 0.55 | 0.470 (0.456–0.485) |
| Single +2 = A / G / C / T (A vs T OR) | 113k / 71k / 37k / 81k | — | — | 12.7 / 7.2 / 5.4 / 5.4 | 3.214 (3.027–3.412) | 1.67 / 0.69 / 0.64 / 0.84 | 2.464 (2.402–2.527) |
| Single +3 = A / G / C / T (A vs T OR) | 97k / 64k / 55k / 85k | — | — | 11.3 / 8.6 / 5.4 / 6.0 | 2.307 (2.189–2.431) | 1.16 / 1.09 / 0.66 / 0.88 | 1.512 (1.471–1.554) |
| Mirror −2 = A / C (A vs T; C vs non-C OR) | — | — | — | — | A/T 1.536; −2=C 1.973 | — | A/T 1.647; −2=C 1.546 |
| (+2,+3) vs (−3,−2) 15-df deviance split | — | — | — | — | 12,703 (91.2% add; 20.0% pw-odd) vs 5,987 (88.2%; 8.8%) | — | 40,561 (87.7% add; 31.2% pw-odd) vs 15,041 (94.9%; 13.5%) |

---

### 2.3 Residual strand-polar coupling replicates across four cohorts, collapses at (−3,−2), and resists confounders

Having separated single-base preferences from pairwise coupling, we evaluated the second layer—non-additive residual (+2,+3) interactions orthogonal to all single-base marginals—by projecting cluster-stratified tables onto the unit 3-df RC-odd template learned in PCAWG development donors (91 donors; 14 informative for C>G versus C>A and 48 for C>G versus C>T) across held-out PCAWG (81 donors; 12 and 48 informative), external non-PCAWG tumours (307 samples; 78 and 192 informative), and POG570 metastatic tumours (110 APOBEC donors; 48 and 76 informative; Fig. 3a–d; Table 2). Across cohorts at $P \ge 0.70$, raw C>G:C>A ratios are 8.43:1 (PCAWG development), 10.22:1 (PCAWG held-out), 7.51:1 (external), and 7.36:1 (POG570), rising to 12.80:1 externally and 19.18:1 in POG570 at strict posterior purity ($P \ge 0.95$).

All four tumour cohorts yielded strongly positive $\hat\gamma$ estimates for both co-primary contrasts (Fig. 3b–c; Table 2). For SBS13 C>G versus C>A, $\hat\gamma$ reached +0.9259 in PCAWG development, +0.8242 in held-out PCAWG, $+0.6375 \pm 0.0278$ in external tumours (Holm *p* = $5.06 \times 10^{-36}$), and $+0.6529 \pm 0.0385$ in POG570 (Holm *p* = $1.79 \times 10^{-21}$). For SBS13 C>G versus SBS2 C>T, $\hat\gamma$ reached $+0.7701 \pm 0.0298$ (development), $+0.7206 \pm 0.0313$ (held-out PCAWG), $+0.7362 \pm 0.0226$ externally (*p* = $3.90 \times 10^{-80}$), and $+0.7412 \pm 0.0192$ in POG570 (*p* = $1.42 \times 10^{-51}$). Attenuation from development C>G versus C>A (+0.93) to external cohorts (+0.64 to +0.65) reflects winner's curse on the development template alongside mild C>A admixture: raising the assignment threshold to $P \ge 0.95$ increased C>G-versus-C>A $\hat\gamma$ to $+0.7696 \pm 0.0510$ externally (*K* = 16, *p* = $8.87 \times 10^{-11}$) and $+0.7600 \pm 0.0818$ in POG570 (*K* = 12, *p* = $7.67 \times 10^{-7}$), converging closely on $P \ge 0.95$ C>G-versus-C>T values ($+0.7932$ and $+0.7821$; Supplementary Table S2). By contrast, SBS13 C>A versus SBS2 C>T stayed bounded below +0.25 ($+0.1052 \pm 0.0259$ externally, $+0.0630 \pm 0.0374$ in POG570), confirming that residual (+2,+3) coupling separates C>G from both C>A and C>T. Conditional 3-df RC-odd and 6-df off-diagonal tests confirmed enrichment in all four cohorts (all Holm *p* $\le 3.67 \times 10^{-54}$; $\le 9.30 \times 10^{-66}$ across the three held-out and external cohorts).

Across all four (+2,+3) pairwise comparisons, the RC-even share of conditional $\chi^2/\mathrm{df}$ is 29–57% (43.1% in external and 56.8% in POG570 C>G versus C>A, ratios 0.756 and 1.313; 33.8% and 29.2% in C>G versus C>T, ratios 0.511 and 0.413; Fig. 3a), showing that primer–template base stacking can contribute alongside the strand-polar RC-odd term. At mirrored (−3,−2) offsets using identical stratified Fisher statistics, total residual $T_9$ drops fivefold on SBS13 C>G versus SBS2 C>T (5.3–5.6×: $2,428.85 \to 460.04$ externally; $2,150.82 \to 381.38$ in POG570) and parity reverses toward RC-even (even/odd ratio 2.524 and 2.846; conditional RC-odd $\chi^2/\mathrm{df}$ falling 18–25-fold from 397.25 to 21.80 externally and 387.99 to 15.62 in POG570). On SBS13 C>G versus C>A, total $T_9$ falls 1.5–1.6× ($587.5 \to 391.3$ externally; $452.7 \to 276.7$ in POG570), while conditional RC-odd $\chi^2/\mathrm{df}$ drops fivefold from (+2,+3) to (−3,−2) (68.02 to 13.50 externally, parity reversal 0.756 to 4.181; 37.43 to 7.06 in POG570, shifting 4.5-fold toward RC-even from 1.313 to 5.904).

### Table 2 | Downstream (+2,+3) co-primary residual $\hat\gamma$ replication and dual-contrast confounder bounds (±0.30 equivalence)

| Cohort / confounder (informative *K*) | Contrast | Primary / sensitivity $\hat\gamma$ or $\Delta\gamma$ (95% CI) | Equivalence / test outcome |
|---|---|---|---|
| PCAWG development (91 donors; 14 / 48 inf.) | C>G vs C>A; C>G vs C>T | +0.9259 (+0.768 to +1.084); +0.7701 (+0.710 to +0.830) | Discovery reference; *p* = $9.61 \times 10^{-30}$ |
| PCAWG held-out (81 donors; 12 / 48 inf.) | C>G vs C>A; C>G vs C>T | +0.8242 (+0.684 to +0.965); +0.7206 (+0.658 to +0.784) | Sign-flip *p* = $4.88 \times 10^{-4}$; *p* = $1.48 \times 10^{-27}$ |
| External tumours (307 samples; 78 / 192 inf.) | C>G vs C>A; C>G vs C>T | +0.6375 (+0.582 to +0.693); +0.7362 (+0.692 to +0.781) | Holm *p* = $5.06 \times 10^{-36}$; *p* = $3.90 \times 10^{-80}$ |
| External tumours high purity ($P \ge 0.95$; 16 / 25 inf.) | C>G vs C>A; C>G vs C>T | +0.7696 (+0.661 to +0.878); +0.7932 (+0.715 to +0.871) | *p* = $8.87 \times 10^{-11}$; $3.19 \times 10^{-17}$ |
| POG570 metastatic WGS (110 APOBEC donors; 48 / 76 inf.) | C>G vs C>A; C>G vs C>T | +0.6529 (+0.575 to +0.730); +0.7412 (+0.703 to +0.780) | Holm *p* = $1.79 \times 10^{-21}$; *p* = $1.42 \times 10^{-51}$ |
| POG570 high purity ($P \ge 0.95$; 12 / 26 inf.) | C>G vs C>A; C>G vs C>T | +0.7600 (+0.580 to +0.940); +0.7821 (+0.720 to +0.844) | *p* = $7.67 \times 10^{-7}$; $6.13 \times 10^{-20}$ |
| Replication strand (external 238 / 307; HeLa OK-Seq) | C>G vs C>A; C>G vs C>T | $\Delta\gamma = +0.0470$ (−0.083 to +0.177); −0.0356 (−0.107 to +0.036) | Bounded ±0.30 (*p* = $6.91 \times 10^{-5}$; Holm $5.05 \times 10^{-13}$) |
| Replication strand (POG570 105 / 110; constitutive) | C>G vs C>A; C>G vs C>T | $\Delta\gamma = -0.1520$ (−0.392 to +0.088); −0.0496 (−0.161 to +0.062) | C>A inconclusive (*p* = 0.113); C>T bounded (Holm *p* = $9.01 \times 10^{-6}$) |
| Transcription strand (external 238 / 307; TS − NTS) | C>G vs C>A; C>G vs C>T | $\Delta\gamma = -0.1498$ (−0.285 to −0.015); +0.0421 (−0.035 to +0.120) | Bounded ±0.30 (Holm *p* = 0.0147; *p* = $3.18 \times 10^{-11}$) |
| Transcription strand (POG570 105 / 110; TS − NTS) | C>G vs C>A; C>G vs C>T | $\Delta\gamma = -0.0624$ (−0.251 to +0.126); +0.0074 (−0.078 to +0.093) | Bounded ±0.30 (Holm *p* = 0.0133; *p* = $1.01 \times 10^{-11}$) |
| YTCA − RTCA motifs (POG570 105 / 110; +1 = A) | C>G vs C>A; C>G vs C>T | $\Delta\gamma = +0.0663$ (−0.105 to +0.237); +0.0331 (−0.070 to +0.136) | Bounded ±0.30 (*p* = 0.0037; $1.92 \times 10^{-7}$) |
| Clustering ≤ 2 kb vs > 20 kb (ext 238 / 307; POG 105 / 110) | C>G vs C>A; C>G vs C>T | Ext −0.0149 / +0.1706; POG +0.0949 / +0.1167 | Bounded ±0.30 (all *p* ≤ 0.022; strict kataegis ext C>T +0.251) |
| ≥ 4 bp homopolymer exclusion (ext 78 / 192; POG 48 / 76) | C>G vs C>A; C>G vs C>T | Ext +0.6131 / +0.6701; POG +0.6487 / +0.6861 | All one-sided *p* $\le 2.88 \times 10^{-22}$ |

Testing both co-primary contrasts across six potential biological and technical confounders using two one-sided equivalence tests (TOST) at bounds of ±0.30 (roughly half the external tumour $\hat\gamma$; Fig. 3d; Table 2; Supplementary Table S2) defines clear stability boundaries:

1. Replication-fork directionality: Despite 1.44–1.54× lagging-strand enrichment in PCAWG and external tumours, conditional $\Delta\gamma_{\mathrm{lag - lead}}$ on C>G versus C>T stayed bounded within ±0.30 externally ($\Delta\gamma = -0.0356 \pm 0.0366$, Holm *p* = $5.05 \times 10^{-13}$) and in held-out PCAWG (CI −0.2808 to −0.0006, bounded within ±0.30 rather than zero). On C>G versus C>A, external tumours likewise passed equivalence ($\Delta\gamma = +0.0470 \pm 0.0664$, CI −0.0831 to +0.1771, *p* = $6.91 \times 10^{-5}$), whereas four smaller C>A comparisons overlapped ±0.30 and remained inconclusive (PCAWG development *p* = 0.199, held-out PCAWG *p* = 0.375 at *K* = 63, POG570 constitutive *p* = 0.113 at *K* = 105, and POG570 K562 *p* = 0.058). In POG570, an initial strand assignment with a minus-strand indexing error flattened lagging excess (0.992×; Supplementary Note 1); once corrected, POG570 showed 1.952× lagging excess and passed C>G-versus-C>T equivalence constitutively ($\Delta\gamma = -0.0496 \pm 0.0567$) and across IMR90, GM06990, K562, and HeLa S3 [31–35].
2. Transcription strand: After confirming canonical transcriptional strand asymmetry on positive controls in external tumours (UV SBS7a C>T ratio TS/NTS = 0.8035; smoking SBS4 C>A pyrimidine ratio 1.4955), conditional $\Delta\gamma_{\mathrm{TS - NTS}}$ stayed bounded within ±0.30 for both C>G versus C>A and C>G versus C>T in external tumours ($\Delta\gamma = -0.1498$, CI −0.2849 to −0.0147, Holm *p* = 0.0147, bounded rather than zero; and $+0.0421$, *p* = $3.18 \times 10^{-11}$) and POG570 (−0.0624, Holm *p* = 0.0133; and $+0.0074$, *p* = $1.01 \times 10^{-11}$), as did genic-versus-intergenic comparisons (all *p* $\le 3.72 \times 10^{-6}$).
3. YTCA versus RTCA pentanucleotide motifs: Enforcing adenine at +1 alongside thymine at −1 in POG570 [36] preserved positive $\hat\gamma$ in both YTCA and RTCA for C>G versus C>A ($+0.8639$ and $+0.7441$, $\Delta\gamma = +0.0663 \pm 0.0872$, *p* = 0.00368) and C>G versus C>T ($+0.7821$ and $+0.7283$, $\Delta\gamma = +0.0331 \pm 0.0526$, *p* = $1.92 \times 10^{-7}$). Following Petljak *et al.* [5, 6], we interpret these as motif classes rather than clean APOBEC3A-versus-APOBEC3B enzyme assignments.
4. Clustered versus dispersed mutations: Stratifying APOBEC SNVs by nearest same-donor distance ($d_{\mathrm{nn}} \le 2\text{ kb}$ or $\le 10\text{ kb}$ clustered versus $> 20\text{ kb}$ or $> 10\text{ kb}$ dispersed; Fig. 3d; Supplementary Table S2) stayed bounded within ±0.30 across both cohorts and both co-primary contrasts at ≤ 2 kb versus > 20 kb (external C>G vs C>A −0.0149, C>G vs C>T +0.1706; POG570 +0.0949 and +0.1167; all *p* ≤ 0.022) and at 10 kb (*p* ≤ 0.018). Strict multi-hit kataegis ($\ge 3$ APOBEC SNVs within ±10 kb and $d_{\mathrm{nn}} \le 1\text{ kb}$) was slightly stronger externally on C>G versus C>T (+1.088 versus +0.723, $\Delta\gamma = +0.2506$, CI +0.0751 to +0.4261, exceeding +0.30; POG570 +0.0984 bounded at *p* = 0.020; C>G vs C>A underpowered).
5. Homopolymer exclusion: Excluding mutations within ±5 bp of any $\ge 4$ bp homopolymer (12.9% externally, 12.8% in POG570) preserved both contrasts externally (+0.6131 and +0.6701) and in POG570 (+0.6487 and +0.6861; all one-sided *p* $\le 2.88 \times 10^{-22}$).
6. Steady-state tumour RNA expression: Transcript levels of *APOBEC3A*, *APOBEC3B*, *UNG*, *REV1*, and *REV3L* in POG570 showed null correlations with donor $\hat\gamma_k$ (Supplementary Table S2). Two unmeasured genomic covariates—replication timing and proximity to structural-variant breakpoints—remain untested.

---

### 2.4 Supporting evidence in normal human epithelium, *S. cerevisiae* clones, and exploratory knockouts

Tracing downstream (+2,+3) context outside cancer, we evaluated pre-neoplastic human epithelium (Fig. 4a; Supplementary Table S3) and *S. cerevisiae* strains expressing human APOBEC (Fig. 4b–c). In normal small-intestine crypts (Wang 2023, 21 donors [37]) and normal bladder urothelium (Lawson 2020, 10 donors [38]), frozen projection yielded positive estimates for both C>G versus C>A ($\hat\gamma = +0.4152$ and $+0.5334$) and C>G versus C>T ($+0.8593$ and $+0.7446$; Supplementary Table S3). Both cohorts require caution: Lawson has only 10 donors (exact sign-flip *p* = 0.06445), and Wang fails the +0.25 upper bound on C>A versus C>T (+0.3895) due to background SBS18 C>A admixture (C>G:C>A = 1.34:1 against 6.1:1 in Lawson; Fig. 4a).

In *S. cerevisiae* clones from Puzon *et al.* [39] (100,055 SNVs; Fig. 4b–c), deleting *MPH1* shifts abasic-site bypass away from error-free template switching toward error-prone translesion synthesis (elevating C>G and C>A), whereas *ung1Δ* prevents abasic-site formation and restricts mutations to direct copying over uracil (C>T). Across 29 *mph1Δ* clones, frozen human (+2,+3) RC-odd templates transferred positively at attenuated magnitude for both C>G versus C>T ($\hat\gamma = +0.2452 \pm 0.0646$, Holm *p* = 0.00108) and C>G versus C>A ($+0.8099 \pm 0.3370$, Holm *p* = 0.01155), as well as *mph1Δ* C>G versus *ung1Δ* C>T ($+0.1577 \pm 0.0598$, Holm *p* = 0.01142; Supplementary Table S3). Null excision controls comparing *mph1Δ* C>T against *ung1Δ* C>T (*p* $\ge 0.134$) remain consistent with (+2,+3) context acting after uracil excision without ruling out modest A-rule shifts. Taylor 2013 yeast AID/A3G [40] and Machado 2022 human B-cell AID [41] yielded wide confidence intervals spanning $\gamma \approx 0.25$ and remain inconclusive at current sample counts (Fig. 4c).

Finally, in exploratory development-set cell-line knockouts [6, 42] (Extended Data Fig. 2), *APOBEC3B*-knockout clones expressing APOBEC3A reproduced (+2,+3) through (+6,+7) RC-odd asymmetry following their frozen templates, and *UNG2* deletion eliminated transversions (96.6% C>T versus 74.5% wild type), whereas frozen 1-df projections recovered 1.5–2.67× more hits than unconstrained 9-df tests across *OGG1* and mismatch-repair knockouts alongside elevated *ATP2B4* background controls. Notably, *REV1* deletion retained positive (+2,+3) signal ($\hat\gamma$ CI +0.400 to +1.140, direct interaction CI −0.513 to +0.588 against wild type), leaving open whether REV1 itself or a partner polymerase reads the (+2,+3) primer–template sequence.

---

### 2.5 Negative boundary checks in human germline and normal controls

Testing whether reverse-complement parity separates APOBEC mutagenesis from non-APOBEC background rates across human germline and normal tissues falsified any universal upstream-even versus downstream-odd rule (Extended Data Fig. 3; Supplementary Table S4). Across three disjoint 1000 Genomes autosomes [43], deCODE 2025 *de novo* mutations (206,639 SNVs [44]), and 929 PCR-free HGDP genomes on chromosome 21 [45], upstream (−3,−2) background rates were strongly RC-odd dominated (even/odd conditional $\chi^2/\mathrm{df}$ ratios 0.16–0.35), while 3-df B-DNA energetics ($\Delta G^\circ_{37}$, Roll, Twist [20, 21]) at (−5,−4) failed to beat 10,000 Haar-uniform random 3-df rotations in chromosome 20 (*p* = 0.311) and deCODE (*p* = 0.228), reflected palindromic AT depletion (*Z* = −4.33 to −6.10), and flipped parity upon $\ge 4$ bp homopolymer exclusion (2.47× to 0.62×). Non-APOBEC, non-CpG VCN trinucleotides projected onto the PCAWG APOBEC RC-odd vector separated transitions (C>T) from both transversions rather than separating C>G from C>A (*Z* = +0.27), while CEPH trios [46], Moore *et al.* [47], and duplex NanoSeq [48] were underpowered or donor-concentrated (Supplementary Note 1; Supplementary Tables S3–S4).

---

## 3. Discussion

Returning to Chan, Resnick and Gordenin's question [1] on how flanking sequence governs nucleotide insertion opposite an abasic site, our decomposition across four cancer cohorts shows that downstream (+2,+3) sequence strongly biases APOBEC C>G mutagenesis in a strand-specific manner, spanning a fivefold raw C>G:C>A gradient from TC (3.77:1) to AA (20.15:1) with uniform effects across cancer types. Additive single-base weights at +2 (+2 = A vs T OR = 3.21 and 2.46) and +3 (purines versus pyrimidines) explain 88–91% of pooled 15-df deviance (85–92% across individual cohorts), while a residual 3-df strand-polar pairwise interaction accounts for 16–43% of the remaining 9-df pairwise deviance across cohorts (20–31% pooled) and persists across cohorts—whereas mirrored (−3,−2) offsets show lower deviance, a distinct −2 pyrimidine profile matching upstream enzyme specificity, and a fivefold collapse in strand-polar C>G-versus-C>A signal. These findings complement DeWeerd *et al.*'s observation of +2 = G enrichment among APOBEC3A YTCAG C>T mutations [19]: both YTCA and RTCA channels carry that +2 = G C>T signal alongside a stronger, orthogonal +2 = A shift favouring C>G. Together with the 29–57% RC-even share of residual conditional signal, these symmetries exclude unoriented duplex-step energetics as the sole explanation while leaving room for primer-terminal base stacking. Geometrically, a polymerase copying the template strand 3′ → 5′ synthesises template positions +3 and +2 immediately before encountering the lesion at 0, placing the nascent (+2,+3) primer–template duplex behind the active site where polymerase or cofactor interactions—alongside REV1-mediated C insertion and error-free template switching [2, 3]—can bias translesion outcome choice. Because +1 is conditioned out by trinucleotide stratification (with quantitative differences across TCA, TCC, TCG, and TCT) and pairs out to (+6,+7) retain signal in knockouts, (+2,+3) represents part of a replicated 3′-side window rather than a uniquely isolated dinucleotide.

Two boundaries frame these conclusions. Both co-primary contrasts exhibit complementary strengths and limitations: C>G versus C>T matches A-versus-C insertion directly and stays bounded within ±0.30 across replication strand, transcription strand, YTCA/RTCA motifs, and ≤ 2 kb clustering (while persisting after homopolymer removal and showing stronger signal in external strict kataegis, $\Delta\gamma = +0.251$); C>G versus C>A isolates strictly post-excision TLS and strengthens upon high-purity filtering ($P \ge 0.95$, rising to $+0.76$–$0.77$), yet smaller C>A counts leave four replication-strand and both kataegis TOST intervals inconclusive and TCG (*K* = 2–15) underpowered. Exploratory *REV1*-knockout clones retain positive (+2,+3) signal with wide uncertainty (leaving the exact TLS polymerase or cofactor unresolved), and replication timing and structural-variant breakpoint proximity remain untested. Finally, our germline mirrored controls and Haar random-subspace nulls demonstrate that reverse-complement parity serves best as a targeted elimination filter rather than a standalone classifier of mutational bias.

---

## 4. Methods

### 4.1 Position-indexed log-linear interaction scanner and hairpin quantification

Mutations centred at canonical pyrimidines (±15 bp window, repeat-masked human genome build 37) are bit-packed and evaluated over single positions, all pairs excluding ±1 bp, and target triples using the compiled Rust weft scanner (Code and data availability). Comparing foreground mutations against 1:2 locally matched background controls (±500 bp, matched for trinucleotide context and repeat masking), weft fits lower-order marginals via IPF [24] and measures excess coupling via Amari Kullback–Leibler divergence $G^2$ [25]. Contrasting two mutation classes across trinucleotide strata *S*, stratified $S \times 2 \times 2 \times 4^k$ common-interaction IPF (9 df per base pair) removes Simpson pooling bias and defines $G^2_{\mathrm{dd}}$, with family-wise error controlled via 1,000–2,000 stratified Westfall–Young max-*T* permutations [26] and generalised Pareto tail fitting [27]. Hairpin stems in Fig. 1c count contiguous Watson–Crick pairing outward from closing pair (−3,+1) of the 3-nt loop (−2..0), whereas linear controls exclude pairing at (−4,+2) and evaluate a high-purity ($P \ge 0.95$) single-TCA restriction ladder (Supplementary Table S1).

---

### 4.2 Reverse-complement parity decomposition of $\mathbb{R}^3 \otimes \mathbb{R}^3$

For any dinucleotide pair relative to the mutated pyrimidine, centred orthogonal contrasts map {A, C, G, T} onto three orthonormal single-base vectors $\mathbb{R}^3$ ($\chi_R$: A,G vs C,T; $\chi_S$: C,G vs A,T; $\chi_K$: G,T vs A,C), spanning a 9-df interaction space $\mathbb{R}^3 \otimes \mathbb{R}^3$ orthogonal to all single-base marginals. Reverse-complement exchange $\mathcal{R}$ maps a 5′→3′ dinucleotide $(b_1, b_2)$ onto its complementary strand partner $(\overline{b_2}, \overline{b_1})$—for example mapping (G,T) onto (A,C) on the complementary strand of the same (+2,+3) step—combining position reversal with Watson–Crick base complementation. Because complementation preserves $\chi_S$ while reversing $\chi_R$ and $\chi_K$, $\mathcal{R}$ satisfies $\mathcal{R}^2 = I$ and splits the nine basis matrices orthogonally ($b_{\mathrm{odd}}^\top b_{\mathrm{even}} < 6.9 \times 10^{-16}$) into a 6-df symmetric subspace (RC-even, eigenvalue +1: diagonal *RR*, *SS*, *KK* and *RK*+*KR*, *RS*−*SR*, *SK*−*KS*) and a 3-df strand-polar subspace (RC-odd, eigenvalue −1: *RK*−*KR*, *RS*+*SR*, *SK*+*KS*). Symmetric B-DNA tables ($\Delta G^\circ_{37}$, Roll, Twist [20, 21]) reside entirely inside RC-even. Stratified IPF-reweighted score vectors $U \in \mathbb{R}^9$ and Fisher matrices $I \in \mathbb{R}^{9 \times 9}$ [25] (eigenvalue floor $10^{-12}$, relative cutoff $10^{-3}$) define $T_{\mathrm{sub}} = (P_{\mathrm{sub}} U)^\top (P_{\mathrm{sub}} I P_{\mathrm{sub}})^+ (P_{\mathrm{sub}} U)$, while conditional tests orthogonal to nuisance subspace $B_\perp$ invert the Schur complement of $I$ (or sandwich covariance $V_{\mathrm{sand}}$).

---

### 4.3 Cluster-robust inference, single-base variance split, equivalence bounds, and controls

Directional estimates project cluster-stratified tables onto the unit (+2,+3) template learned in PCAWG development donors via cluster-robust variance (CR1) [49]:
$$\hat\gamma = \frac{\sum_{k=1}^K s_k}{\sum_{k=1}^K h_k}, \quad \mathrm{SE}_{\mathrm{CR1}}(\hat\gamma) = \frac{\sqrt{\frac{K}{K-1}\sum_{k=1}^K (s_k - \hat\gamma h_k)^2}}{\sum_{k=1}^K h_k},$$
taking $\mathrm{SE} = \max(\mathrm{SE}_{\mathrm{model}}, \mathrm{SE}_{\mathrm{CR1}})$ with Student $t_{K-1}$ degrees of freedom, $K_{\mathrm{eff}} = (\sum h_k)^2 / \sum h_k^2$, and exact $2^K$ ($K \le 20$) or 2,000-draw sign-flip *p*-values (floors $h_k > 10^{-12}\max h_k$ and $h_k > 10^{-14}$). On this frozen-template scale, $\hat\gamma = 0$ indicates zero differential coupling along the PCAWG development vector and $\hat\gamma = 1$ equals the development-set interaction amplitude; TOST [50] bounds of ±0.30 span roughly half of the external tumour $\hat\gamma$ using delete-1 cluster jackknife SEs, with family-wise $\alpha = 0.05$ controlled via Holm–Bonferroni [51].

Marginal-inclusive 16-dinucleotide and single-base (−3, −2, +2, +3) odds ratios were estimated via donor×trinucleotide-stratified Mantel–Haenszel pooling comparing each dinucleotide, base, or opposite-strand Watson–Crick pair (A versus T, G versus C) against alternatives, pairing Robins–Breslow–Greenland SEs with delete-1 donor jackknife SEs ($\max$), complemented by 3-df cluster-sandwich tests ($T_3$) across active strata. Full 15-df (+2,+3) and (−3,−2) stratified tables were decomposed via hierarchical log-linear IPF deviance ($G^2$) and precision-weighted least squares ($R^2$) into additive main effects (6 df: 3 df per position) and residual pairwise couplings (9 df), partitioning pairwise deviance into conditional 3-df RC-odd and 6-df RC-even shares, and evaluated empirically across 1,536-context pentanucleotide classes (YTCA, RTCA, YTCT, RTCT). Homogeneity across TCN trinucleotides and cancer organ groups ($K_{\mathrm{inf}} \ge 3$) was evaluated by inverse-variance Cochran's *Q* and $I^2$. For germline scans, residuals summed over 50-kb blocks fed sandwich covariance tests and $M = 10,000$ Haar-uniform random orthonormal frames $Q \in \mathrm{Gr}(3, 6)$ (via QR factorisation of i.i.d. normal matrices) gave the null $\chi^2$-share ($T_3/T_{\mathrm{RCE}}$) distribution. Nearest-neighbour clustering ($d_{\mathrm{nn}}$ per donor and chromosome after ≥ 10 bp deduping: ≤ 2 kb vs > 20 kb, ≤ 10 kb vs > 10 kb, and strict kataegis with $\ge 3$ APOBEC SNVs within ±10 kb and $d_{\mathrm{nn}} \le 1\text{ kb}$) and symmetric $\ge 4$ bp homopolymer exclusion across −5 to +5 bp tested local sequence confounding.

---

### 4.4 Cohorts, held-out design, polarisation, and post-hoc sensitivity controls

Development splits (PCAWG discovery donors, 1000 Genomes chromosome 22) were separated from held-out splits (PCAWG validation donors, non-overlapping external tumours, 1000 Genomes chromosomes 18 and 20) and independent follow-up cohorts (deCODE 2025, CEPH 2019, HGDP chromosome 21, metastatic POG570, normal epithelium, and yeast knockouts), with contrasts, frozen templates, and bounds pre-specified prior to inspecting held-out cohorts (with dated version history archived in the public repository). Cohort details, negative results, and corrections appear in Supplementary Note 1 and Supplementary Table S5.

Tumour catalogues [8, 30] passed reference checks on build 37 after removing overlapping PCAWG donors, deconvolutions below 0.70, and artefact exposures above 5% (SBS43–60). In germline cohorts [43–46], 1000 Genomes (build 38, no allele-frequency filter) and HGDP (chromosome 21, including AC = 1 singletons) use unpolarised REF→ALT pyrimidine orientation, whereas deCODE 2025 DNMs (206,639 SNVs) derive from Palsson *et al.* [44]. All post-hoc sensitivity controls—single-position (−3, −2, +2, +3) tests, 15-df additive-versus-pairwise deviance decompositions, empirical 1,536-context pentanucleotide checks, dual-contrast replication strand and $P \ge 0.95$ purity re-evaluations, TCN and organ-type stratifications, 16-dinucleotide Mantel–Haenszel odds ratios, true +1 = A YTCA/RTCA motifs in POG570, build-matched transcription strand (Ensembl GRCh37.87 and GENCODE v46, excluding dual-strand gene overlaps and checking external SBS7a/SBS4 polarity first), mirrored 2×2 comparisons, Haar random-subspace nulls, clustering distances, and symmetric $\ge 4$ bp homopolymer exclusions—were executed post hoc on previously evaluated cohorts without altering pre-specified hypothesis tests.

---

## Code and data availability

The unified repository (https://github.com/ojr-projects/weft-repair) ships the Rust `weft` interaction scanner (`rust/`, `python/weft_cli.py`, demo `examples/run_demo.py`), the `weft-repair` Python package (`src/weft_repair/`, `scripts/`, `weft_v1_discovery/`), and archived pan-signature generalisation routines (`polbar/`). Reproducibility utilities include the one-command germline projection script (`examples/run_germline_projection.py`), the `YTCA`/`RTCA` and transcription-strand control runner (`scripts/p3_posthoc_ytca_and_tcr.py`, `results/p3_posthoc_ytca_and_tcr.json`), the mirrored, Haar, clustering, and homopolymer runner (`scripts/p3_posthoc_r2_diagnostics.py`, `results/p3_posthoc_r2_diagnostics.json`), the co-primary, `TCN`, tissue, and 16-dinucleotide stratification runner (`scripts/p3_posthoc_r3_stratification.py`, `results/p3_posthoc_r3_stratification.json`), and the single-position, variance-decomposition, and 1,536-pentanucleotide runner (`scripts/p3_posthoc_r4_marginal_and_mirror.py`, `results/p3_posthoc_r4_marginal_and_mirror.json`), alongside all plotting scripts (`scripts/plot_*.py`), PDF builder (`scripts/build_manuscript_pdf.py`), parity verifiers (`scripts/verify_*.py`), and unit tests (`tests/`).

Supplementary Table S5 maps every biological cohort and contrast name to its repository script or result file. AI-assisted development and author responsibility: statistical implementation was carried out by Gemini Neon, independent statistical and code auditing by Claude Fable 5.2, and figure design and typesetting by Claude Opus 5.5, all under the direction of the author, who takes full responsibility for the analyses and their interpretation.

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

[19] DeWeerd, R. A., Németh, E., Póti, Á., Petryk, N., Chen, C.-L., Hyrien, O., Szüts, D. & Green, A. M. (2022). Prospectively defined patterns of APOBEC3A mutagenesis are prevalent in human cancers. *Cell Rep.* **38**, 110555. https://doi.org/10.1016/j.celrep.2022.110555

[20] SantaLucia, J. Jr. (1998). A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. *Proc. Natl Acad. Sci. USA* **95**, 1460–1465. https://doi.org/10.1073/pnas.95.4.1460

[21] Olson, W. K., Gorin, A. A., Lu, X.-J., Hock, L. M. & Zhurkin, V. B. (1998). DNA sequence-dependent deformability deduced from protein–DNA crystal complexes. *Proc. Natl Acad. Sci. USA* **95**, 11163–11168. https://doi.org/10.1073/pnas.95.19.11163

[22] Duan, C., Huan, Q., Chen, X., Wu, S., Carey, L. B. & He, X. (2018). Reduced intrinsic DNA curvature leads to increased mutation rate. *Genome Biol.* **19**, 132. https://doi.org/10.1186/s13059-018-1525-y

[23] Liu, Z. & Samee, M. A. H. (2023). Structural underpinnings of mutation rate variations in the human genome. *Nucleic Acids Res.* **51**, 7184–7197. https://doi.org/10.1093/nar/gkad551

[24] Deming, W. E. & Stephan, F. F. (1940). On a least squares adjustment of a sampled frequency table when the expected marginal totals are known. *Ann. Math. Statist.* **11**, 427–444. https://doi.org/10.1214/aoms/1177731829

[25] Amari, S.-I. (2001). Information geometry on hierarchy of probability distributions. *IEEE Trans. Inf. Theory* **47**, 1701–1711. https://doi.org/10.1109/18.930911

[26] Westfall, P. H. & Young, S. S. (1993). *Resampling-based multiple testing: examples and methods for p-value adjustment*. Wiley, New York. ISBN 978-0-471-55761-6

[27] Knijnenburg, T. A. et al. (2009). Fewer permutations, more accurate P-values. *Bioinformatics* **25**, i161–i168. https://doi.org/10.1093/bioinformatics/btp211

[28] Buisson, R. et al. (2019). Passenger hotspot mutations in cancer driven by APOBEC3A and mesoscale genomic features. *Science* **364**, eaaw2872. https://doi.org/10.1126/science.aaw2872

[29] Langenbucher, A. et al. (2021). An extended APOBEC3A mutation signature in cancer. *Nat. Commun.* **12**, 1602. https://doi.org/10.1038/s41467-021-21891-0

[30] Pleasance, E. et al. (2020). Pan-cancer analysis of advanced patient tumors reveals interactions between therapy and genomic landscapes. *Nat. Cancer* **1**, 452–468. https://doi.org/10.1038/s43018-020-0050-6

[31] Haradhvala, N. J. et al. (2016). Mutational strand asymmetries in cancer genomes reveal mechanisms of DNA damage and repair. *Cell* **164**, 538–549. https://doi.org/10.1016/j.cell.2015.12.050

[32] Seplyarskiy, V. B. et al. (2016). APOBEC-induced mutations in human cancers are strongly enriched on the lagging DNA strand during replication. *Genome Res.* **26**, 174–182. https://doi.org/10.1101/gr.197046.115

[33] Hoopes, J. I. et al. (2016). APOBEC3A and APOBEC3B preferentially deaminate the lagging strand template during DNA replication. *Cell Rep.* **14**, 1273–1282. https://doi.org/10.1016/j.celrep.2016.01.021

[34] Petryk, N. et al. (2016). Replication landscape of the human genome. *Nat. Commun.* **7**, 10208. https://doi.org/10.1038/ncomms10208

[35] Liu, Y., Wu, X., d'Aubenton-Carafa, Y., Thermes, C. & Chen, C.-L. (2023). OKseqHMM: a genome-wide replication fork directionality analysis toolkit. *Nucleic Acids Res.* **51**, e22. https://doi.org/10.1093/nar/gkac1239

[36] Chan, K. et al. (2015). An APOBEC3A hypermutation signature is distinguishable from the signature of background mutagenesis by APOBEC3B in human cancers. *Nat. Genet.* **47**, 1067–1072. https://doi.org/10.1038/ng.3378

[37] Wang, Y. et al. (2023). APOBEC mutagenesis is a common process in normal human small intestine. *Nat. Genet.* **55**, 246–254. https://doi.org/10.1038/s41588-022-01296-5

[38] Lawson, A. R. J. et al. (2020). Extensive heterogeneity in somatic mutation and selection in the human bladder. *Science* **370**, 75–82. https://doi.org/10.1126/science.aba8347

[39] Puzon, A. et al. (2026). Distinct repair processes produce APOBEC-induced deletions, tandem substitutions, and complex mutations in yeast and human cells. *Proc. Natl Acad. Sci. USA* **123**, e2609794123. https://doi.org/10.1073/pnas.2609794123

[40] Taylor, B. J. M. et al. (2013). DNA deaminases induce break-associated mutation showers with implication of APOBEC3B and 3A in breast cancer kataegis. *eLife* **2**, e00534. https://doi.org/10.7554/eLife.00534

[41] Machado, H. E. et al. (2022). Diverse mutational landscapes in human lymphocytes. *Nature* **608**, 724–732. https://doi.org/10.1038/s41586-022-05072-7

[42] Zou, X. et al. (2021). A systematic CRISPR screen defines mutational mechanisms underpinning signatures caused by replication errors and endogenous DNA damage. *Nat. Cancer* **2**, 643–657. https://doi.org/10.1038/s43018-021-00200-0

[43] Byrska-Bishop, M. et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* **185**, 3426–3440. https://doi.org/10.1016/j.cell.2022.08.004

[44] Palsson, G. et al. (2025). Complete human recombination maps. *Nature* **639**, 700–707. https://doi.org/10.1038/s41586-024-08450-5

[45] Bergström, A. et al. (2020). Insights into human genetic variation and population history from 929 diverse genomes. *Science* **367**, eaay5012. https://doi.org/10.1126/science.aay5012

[46] Sasani, T. A. et al. (2019). Large, three-generation human families reveal post-zygotic mosaicism and variability in germline mutation accumulation. *eLife* **8**, e46922. https://doi.org/10.7554/eLife.46922

[47] Moore, L. et al. (2021). The mutational landscape of human somatic and germline cells. *Nature* **597**, 381–386. https://doi.org/10.1038/s41586-021-03822-7

[48] Abascal, F. et al. (2021). Somatic mutation landscapes at single-molecule resolution. *Nature* **593**, 405–410. https://doi.org/10.1038/s41586-021-03477-4

[49] Cameron, A. C. & Miller, D. L. (2015). A practitioner's guide to cluster-robust inference. *J. Hum. Resour.* **50**, 317–372. https://doi.org/10.3368/jhr.50.2.317

[50] Schuirmann, D. J. (1987). A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. *J. Pharmacokinet. Biopharm.* **15**, 657–680. https://doi.org/10.1007/BF01068419

[51] Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scand. J. Stat.* **6**, 65–70. https://www.jstor.org/stable/4615733

---

## Supplementary material

### Supplementary Note 1 | Negative results, analytical deviations, and data-processing corrections

Development and held-out dataset partitions (PCAWG discovery versus held-out validation donors versus external non-overlapping tumours, alongside 1000 Genomes chromosomes 22, 18, and 20), outcome contrasts, frozen projection directions, and equivalence bounds were locked before inspecting held-out data (with dated version history archived in the public repository). All negative findings, analytical refinements, cohort overlaps, and bug fixes are recorded openly:

1. Germline mirrored controls and random-subspace null falsification: Mirrored 2×2 rate contrasts across 1000 Genomes chromosome 20, deCODE DNMs, and HGDP chromosome 21 revealed strong RC-odd structure at upstream (−3,−2) (even/odd conditional per-df ratios 0.16–0.35), refuting any general upstream-even versus downstream-odd rule. Inside 6-df RC-even at (−5,−4), the 3-df B-DNA basis ($\Delta G^\circ_{37}$, Roll, Twist) did not beat 10,000 Haar random 3-df rotations in two of three cohorts (*p* = 0.311 on chromosome 20; *p* = 0.228 in deCODE) and was driven largely by palindromic AT depletion rather than specific thermodynamic localisation.
2. Negative cross-signature correlation and archived pan-signature checks: An exploratory cross-signature rank correlation between polarity and consistency dropped from 0.6214 in PCAWG development to 0.3250 (*p* = 0.1134) in held-out PCAWG and is not claimed. Additional pan-signature generalisation and synthetic-mixture checks—including replicated gastric SBS17b (*R* = 1.047) alongside SBS40 non-replication (3 of 5 folds), held-out SBS7a purity attenuation (*R* = 0.709), and coupled SBS2 subset behaviour (*R* = 0.958, lower CI 0.8339 below synthetic mixture ceiling 0.8430)—are archived separately in the pan-signature repository suite outside the APOBEC-focused manuscript figures.
3. Underpowered and donor-concentrated normal or AID cohorts: Low-count CEPH trios (9,372 DNMs), duplex NanoSeq (10,597 SNVs), Taylor 2013 yeast AID/A3G (7,274 SNVs), and Machado 2022 B-cell AID (8,771 SNVs) lie above the $\gamma \approx 0.25$ detection limit and are reported as inconclusive. Moore 2021 normal calls concentrate 89.49% in three donors shared with Wang 2023 ($K_{\mathrm{eff}} = 2.77$), Lawson 2020 relies on 10 donors (exact sign-flip *p* = 0.06445), and Wang 2023 fails the C>A-versus-C>T bound (+0.3895) due to SBS18 C>A admixture.
4. Minus-strand indexing fix in POG570: The initial POG570 execution carried a minus-strand coordinate bug inverting half of the replication-fork assignments, flattening lagging-strand bias (0.992×) and failing equivalence ($\Delta\gamma = +0.2093 \pm 0.0787$, $p_{\mathrm{TOST}} = 0.125$). Correcting that offset restored 1.952× lagging excess (1.55–1.62× per OK-Seq lineage) and passed equivalence constitutively on C>G versus C>T ($\Delta\gamma = -0.0496 \pm 0.0567$) and in each individual cell line; both runs are archived together in Supplementary Table S2.
5. Post-hoc sensitivity controls: Single-position (−3, −2, +2, +3) cluster-sandwich tests, 15-df additive-versus-pairwise deviance decompositions, empirical 1,536-context YTCA/RTCA/YTCT/RTCT checks, dual-contrast replication strand and $P \ge 0.95$ purity sensitivity checks, TCN and organ-group stratifications, 16-dinucleotide Mantel–Haenszel odds ratios, true +1 = A YTCA/RTCA checks, build-matched transcription-strand (TS versus NTS) TOST, mirrored 2×2 comparisons, Haar random-subspace nulls, nearest-neighbour clustering stratification, ≥ 4 bp homopolymer exclusions, and relative information floor checks in the CR1 estimator were carried out post hoc on previously evaluated cohorts and are reported separately without modifying pre-specified primary hypothesis tests.

---

### Supplementary Table S1 | Exploratory APOBEC closing-pair hairpin stem titration and high-purity linear restriction ladder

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

### Supplementary Table S2 | Single-position, deviance-split, 1,536-context, and co-primary somatic APOBEC summaries

| Cohort / stratum | Single-base (+2,+3) vs (−3,−2) & 15-df deviance split | Co-primary $\hat\gamma$, mirrored (−3,−2) $T_9$ & $P \ge 0.95$ | Confounders, TCN/1,536 strata & organ Cochran's *Q* |
|---|---|---|---|
| PCAWG development (91 donors; 14 / 48 inf.) | Ratio C>G:C>A 8.43:1; $P \ge 0.95$: CG/CA +1.070 (*K*=3), CG/CT +0.792 (*K*=6) | CG/CA +0.9259 (*K*=14); CG/CT +0.7701 (*K*=48); CA/CT −0.1027 | RFD CT +0.101 ± 0.092; TCN *Q* CA 11.81 (*p* = 0.008), CT 7.69 (*p* = 0.053); organ CT *Q* = 1.96 (*p* = 0.376, *I²* = 0%) |
| PCAWG held-out (81 donors; 12 / 48 inf.) | +2 A/T OR 3.08 / 2.63; 15-df add 85.0% / 88.4% (pw-odd 38.4% / 42.8%); ratio 10.22:1 | CG/CA +0.8242 (*K*=12); CG/CT +0.7206 (*K*=48); CA/CT −0.0055; $P \ge 0.95$ CT +0.728 | RFD CT −0.141 ± 0.072 (bounded); RFD CA −0.242 ± 0.181 (inc.); TCN *Q* CA 6.88 (*p* = 0.076), CT 0.05 (*p* = 0.974); organ CT *Q* = 7.21 (*p* = 0.206) |
| External non-PCAWG (307 samples; 78 / 192 inf.) | +2 A/T OR 3.04 / 2.50; 15-df add 90.4% / 88.1% (pw-odd 23.1% / 29.4%); ratio 7.51:1 | CG/CA +0.6375 (*p* = $5.06 \times 10^{-36}$); CG/CT +0.7362 ($3.90 \times 10^{-80}$); (−3,−2) E/O CG/CT 0.511→2.524 ($T_9$ 2,428.9→460.0), CG/CA 0.756→4.181; $P \ge 0.95$ +0.770 / +0.793 | RFD CA +0.047 / CT −0.036; TS−NTS CA −0.150 / CT +0.042; ≤ 2 kb clust −0.015 / +0.171; kataegis CT +0.251; no-HP +0.613 / +0.670; TCN *Q* CA 39.8 / CT 19.0; organ CT *Q* = 5.43 (*p* = 0.143) |
| POG570 metastatic WGS (110 APOBEC / 199 retained; 48 / 76 inf.) | +2 A/T OR 3.47 / 2.42; 15-df add 92.1% / 87.2% (pw-odd 16.3% / 33.3%); initial RFD +0.209 (0.992×); ratio 7.36:1 | Corrected CG/CA +0.6529 (*p* = $1.79 \times 10^{-21}$); CG/CT +0.7412 ($1.42 \times 10^{-51}$); (−3,−2) E/O CG/CT 0.413→2.846 ($T_9$ 2,150.8→381.4), CG/CA 1.313→5.904; $P \ge 0.95$ +0.760 / +0.782 | Constitutive RFD CT −0.050 (1.952×) / CA −0.152 (inc.); TS−NTS CA −0.062 / CT +0.007; YTCA−RTCA +0.066 / +0.033; ≤ 2 kb clust +0.095 / +0.117; no-HP +0.649 / +0.686; organ CA *Q* = 4.42 / CT 8.09 |
| Combined external + POG570 (417 samples; 664,888 SNVs) | +2 A/T OR 3.21 / 2.46; +3 A/T 2.31 / 1.51; (−2) C OR 1.97 / 1.55; 15-df add 91.2% / 87.7% | 16-dinucleotide AA OR 3.80 (20.2:1) / 2.94 (2.03:1) vs TC 0.36 (3.77:1) / 0.47 (0.55:1); raw spread 5.35× / 4.34× | 1,536 YTCA +2 A/T OR 5.43 / 4.39 (+2=G C>T 35.0%, OR 0.671); RTCA 4.89 / 4.25 (+2=G 30.6%, OR 0.691); YTCT 1.92 / 1.28; TCN +2 A/T TCA 5.26/4.35, TCG 3.57/3.02, TCC 1.82/1.83, TCT 1.83/1.26 |

### Supplementary Table S3 | Normal epithelium, donor concentration, yeast genetics, AID power boundaries and exploratory knockouts

| Dataset / lineage | Sample / donor concentration | Key estimates | Scope and interpretation |
|---|---|---|---|
| Wang 2023 small intestine | 57 crypts / 21 donors | C>G vs C>A +0.4152 (*p* = 0.0012); C>A vs C>T +0.3895; C>G vs C>T +0.8593 | C>G:C>A = 1.34:1 (SBS18 C>A admixture) |
| Lawson 2020 bladder | 17 WGS / 10 donors | C>G vs C>A +0.5334 ($t_9$ *p* = 0.013; sign-flip *p* = 0.06445); C>G vs C>T +0.7446 | C>G:C>A = 6.1:1; small sample count (*K* = 10) |
| Moore 2021 pan-body | Top-3 donors 89.49%; $K_{\mathrm{eff}}$ = 2.77 | 3-df B-DNA 6.05; 9-df (−5,−3) 33.23 (RC-even 27.64 > RC-odd 9.72); RC-odd *Z* = +3.10, +3.02 | Shared donors with Wang 2023; germline leakage unexcluded |
| Abascal 2021 NanoSeq | 67 samples / 37 donors ($K_{\mathrm{eff}}$ = 17.15) | 3-df RC-even $T_3$ = 8.76 (Holm *p* = 0.1304); remaining endpoints null | Underpowered (0 of 4 endpoints positive) |
| Puzon 2026 yeast | 29 *mph1Δ* / 52 WT / 17 *ung1Δ* clones | C>G vs C>T +0.2452; C>G vs C>A +0.8099; vs *ung1Δ* +0.1577; C>T controls −0.0530 / −0.0186 | Consistent with post-Ung1 bypass; (+5,+6) +0.3139 |
| Taylor 2013 / Machado 2022 | 7,274 yeast / 8,771 memory B-cell WRC SNVs | Yeast AID/A3G −0.14 / −0.13; Human B-cell WRC +0.47 [−5.4, +6.4] | Inconclusive power boundary; non-AID VCN replicates |
| Petljak 2022 & Zou 2021 | 194 clones (125k) & 13k matched SNVs | *REV1*-intact +2..+7 *Z* = +3.2..+14.1; *REV1* KO CI [+0.40, +1.14]; *UNG2* KO 96.6% C>T | Exploratory development-set cell lines only |

### Supplementary Table S4 | Human germline and *de novo* boundary controls

| Dataset / test category | Condition / cohort | Estimates (per df / 95% CI) | Interpretation and scope |
|---|---|---|---|
| 1000G chr22 / chr18 / chr20 | (−5,−4) $T_3$ = 18.5 / 44.3 / 22.7; (+2,+3) VCN CG/CT *Z* = +6.20 / +6.72 / +7.05; CA/CT +4.87 / +8.84 / +6.95 | Chr20 rate E/O (−5,−4) 2.47×, (−3,−2) 0.28×, (+2,+3) 1.94×; Haar null *p* = 0.311 (63.7% vs 49.7%); VCN (−3,−2) CA/CT *Z* = +4.26; no-HP (−5,−4) $T_9$ = 43.78 (E/O 2.47×→0.62×) | Inverted C>T-outgroup pattern; chr20 TS *Z* = +4.28 / +3.35, NTS *Z* = +1.50 / +1.83 (paired diff *p* = 0.0545 / 0.410); intergenic +5.65 / +6.30 |
| deCODE 2025 & CEPH 2019 DNMs | deCODE: $T_3$ = 34.64, $T_9$ = 43.30, VCN *Z* = +2.73, +4.50; CEPH: 0/4 (*N* = 9,372; pooled TV +2.88) | deCODE rate E/O (−5,−4) 1.95×, (−3,−2) 0.16×, (+2,+3) 3.88×; Haar null *p* = 0.228 (74.5% vs 53.0%); parental *p* ≥ 0.83 | Replicates (−3,−2) RC-odd rate bias |
| HGDP 929 chr21 | $T_3$ = 27.07, $T_9$ = 59.34 (singletons $T_3$ = 15.1); VCN *Z* = +4.34 / +4.75 | Rate E/O (−5,−4) 4.58×, (−3,−2) 0.35×, (+2,+3) 2.57×; Haar null *p* = 0.0236 (95.3% vs 55.1%) | Unpolarised REF→ALT variants |

### Supplementary Table S5 | Provenance and traceability: cohort accessions, shared-cohort summary and repository artefact keys

| Manuscript concept / cohort | Genome and accessions | Repository script, result or identifier key | Notes and shared-cohort linkage |
|---|---|---|---|
| Initial PCAWG 50/50 and hairpin closure | hg19 (1,831 donors: 920/911 split) | `splits/pcawg_v1/`; `weft_v1_discovery/results/second_pass_closure/second_pass_closure.json` | Initial scan and closing-pair stem titration |
| Archived pan-signature model suite | hg19 + 1000G (chr22/chr18/chr20) | `polbar/scripts/` & `polbar/results/` (`R_proj_matched`, `max_expected_R_proj`) | Archived separately in repo; shares PCAWG, non-PCAWG & 1000G |
| Core tumour and 1000G scripts | PCAWG + nonPCAWG + 1000G | `scripts/v03_*.py`, `scripts/v04_*.py`; `results/v0{1,3,4}_*.json`; `examples/run_germline_projection.py` | Frozen `b_23`/`b_odd` template and held-out evaluations |
| Trio DNMs and PCR-free germline | deCODE (GRCh38), CEPH (hg19), HGDP (GRCh38) | `scripts/p3a_germline_dnm_hgdp_confirmatory.py`; `results/p3a_*.json` | Independent cohorts; zero reference mismatches |
| Metastatic WGS and multi-lineage OK-Seq | POG570 + IMR90/GM06990/K562/HeLa S3 | `scripts/p3b_pog570_somatic_confirmatory.py`; archived initial & strand-corrected JSONs | Independent metastatic cohort; strand fix archived |
| Normal tissues, yeast, and post-hoc controls | Wang/Lawson/NanoSeq/Moore; Puzon/Taylor/Machado | `scripts/p3{c,e}_*.py`; `scripts/p3_posthoc_{ytca_and_tcr,r2_diagnostics,r3_stratification,r4_marginal_and_mirror}.py`; `results/p3_posthoc_*.json` | Includes `YTCA`/`RTCA`, TCR, mirrored 2×2, Haar, clustering, `TCN`, tumour-type, 16-dinucleotide ORs, deviance split & 1,536 pentanucleotides |
