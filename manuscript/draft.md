# An adenine two bases 3′ of the deaminated cytosine favours C>G outcomes in APOBEC mutagenesis

Oliver J. Rimington

11 December 2026

## Abstract

**Motivation:** APOBEC3 cytidine deaminases generate abasic sites whose bypass yields C>G, C>A, or C>T mutations alongside direct copying over uracil, yet what sequence context beyond the target trinucleotide biases C>G outcome choice has remained unknown.

**Results:** Across 417 independent whole-genome APOBEC cancers (664,888 mutations), an adenine two bases downstream (+2) strongly favours C>G over both C>A (stratified Mantel–Haenszel odds ratio 3.21) and C>T (2.46), spanning a 10.5-fold odds-ratio gradient across (+2,+3) dinucleotides, persisting within YTCA and RTCA pentanucleotides, and strengthening under strict attribution purity (odds ratios 3.92 and 2.82). Single-position additive weights at +2 and +3 account for 85–92% of 15-df deviance across cohorts. Decomposing the (+1,+2) interaction shows predominantly reverse-complement symmetry (75–87% of pairwise deviance), leaving primer-terminal base stacking an active candidate explanation, whereas the non-additive (+2,+3) residual retains a strand-polar component (2–4% of total variance) not explained solely by unoriented duplex energetics and drops sharply at mirrored (−3,−2) offsets. The +2 adenine bias replicates in yeast *mph1Δ*/*ung1Δ* APOBEC clones (odds ratios 2.46–2.65), APOBEC3A-only and APOBEC3B-only human cell lines, across eight cancer types, and across replication strand, transcription strand, and clustered versus dispersed mutations, while positive estimates in normal human epithelium remain qualified by small donor counts and SBS18 admixture.

**Conclusion:** Downstream +2 adenine strongly biases APOBEC abasic-site mutagenesis toward C>G across cancers and yeast, suggesting the hypothesis that nascent primer–template duplex geometry behind the active site shapes translesion synthesis.

---

## 1. Introduction

APOBEC3 cytidine deaminases convert cytosines within TC dinucleotides into uracils, initiating a branched mutagenic cascade underlying mutational signatures SBS2 (C>T) and SBS13 (C>G and C>A) across human cancers [1–8]. Following uracil excision by uracil-DNA glycosylase (UNG), replicative or translesion synthesis (TLS) polymerases bypass the resulting non-instructive abasic site: REV1 employs a protein template to insert cytosine (yielding C>G) [9], whereas replicative and TLS polymerases also insert adenine (the A-rule, contributing to C>T alongside direct copying over unexcised uracil) [10] or thymine (yielding C>A), competing against error-free template switching [1–3, 11–13]. Because UNG excision itself varies more than tenfold with flanking sequence [14], comparing C>G against C>A—two strictly post-excision outcomes—isolates translesion insertion choice from differential uracil removal, complementing the higher-count C>G-versus-C>T comparison. More than a decade ago, Chan, Resnick and Gordenin [1] reported sharp reversals between A and C insertion at two sites (nucleotides 530 and 718) within the yeast *CAN1* reporter, yet what flanking sequence beyond the target trinucleotide biases C>G outcome choice in human tumours remained unknown.

Standard mutational signatures summarise sequence over ±1 bp trinucleotides [7, 8, 13], whereas extended-context models parameterise longer windows via additive single-site weights [15] or regularised 5-mer to 9-mer profiles [16–20]. Although Alexandrov *et al.* [7] introduced 1,536-channel pentanucleotide (±2 bp) schemas, public COSMIC signature releases still distribute 96-trinucleotide profiles, leaving downstream APOBEC outcome differences unquantified there. Zhu *et al.* [21] introduced log-linear pairwise tests out to ±10 bp against genomic background, and DeWeerd *et al.* [22] reported a preference for guanine at +2 among APOBEC3A-driven C>T mutations in the YTCAG pentanucleotide. Neither study tested whether downstream sequence drives C>G versus C>A or C>T outcome choice across APOBEC substrates, quantified additive base effects against non-additive interactions, or tested replication across human tumours, yeast, and single-enzyme cell lines.

Reverse-complement parity provides an algebraic filter for the non-additive pairwise residual once single-site marginals are removed. Any property of an unoriented double-stranded B-DNA step—such as base-pair stacking free energy, roll, or twist [23, 24]—is invariant under reverse-complement exchange (RC-even, 6 df), whereas strand-polar enzymatic interactions invert sign across strands (RC-odd, 3 df). Parity diagnoses strand polarity of the pairwise residual rather than identifying a specific repair enzyme, and an RC-odd residual excludes unoriented duplex energetics as the sole explanation without excluding a co-occurring RC-even contribution. Here we combine context scanning, single-position stratification, and orthogonal parity decomposition across four cancer cohorts, yeast genetics, human knockouts, and normal human tissues.

---

## 2. Results

### 2.1 Discovery scans separate upstream hairpins from downstream (+2,+3) outcome divergence

Across a balanced split of 1,831 open-access PCAWG cancer genomes [8], stratified iterative proportional fitting (IPF) [25, 26] calibrated by Westfall–Young permutations and generalised Pareto tails [27, 28] confirmed 244 of 275 exploratory pairwise context couplings in held-out PCAWG donors (88.7%) and 252 of 275 in 1,529 non-overlapping external whole genomes (Fig. 1a–b; calibration and pan-cancer discovery atlas in Supplementary Note 1 and Extended Data Fig. 1). Conversely, contrasting clock-like SBS1 against SBS5 yielded zero significant pairs.

Contrasting SBS2 (C>T) against SBS13 (C>G and C>A) relative to local ±500 bp background separates mutation-rate preferences from outcome choice (Fig. 1c–d; Supplementary Table S1). Hairpin stems around a 3-nt loop (−2..0, closing pair −3,+1) elevated both SBS2 and SBS13 monotonically (3.6–4.2× at five or more base pairs vs 1.17× for SBS5) [29, 30], whereas (+2,+3) outcome divergence between SBS2 and SBS13 matches between stemless and hairpin sites (*r* = +0.95 externally) and persists in 49 hyper-APOBEC external tumours restricted to closing-pair-free single-TCA sites ($G^2_{\mathrm{dd}}$ = 161.9, *p* = $1.4 \times 10^{-10}$; Supplementary Table S1). Because a polymerase copies the template strand 3′ → 5′, positions +3 and +2 are synthesised immediately before encountering the abasic site at 0 and therefore sit inside the nascent primer–template duplex behind the active site during insertion (Fig. 1d). Decomposing the raw (+2,+3) divergence in PCAWG discovery donors assigns 55% of the squared Frobenius norm (54% of donor-stratified deviance) to the 3-df strand-polar RC-odd subspace (Fig. 1a; Methods 4.2).

---

### 2.2 Downstream +2 adenine enriches APOBEC C>G across cancers

Across 417 independent whole-genome APOBEC tumours (307 external non-PCAWG samples from 29 studies [7] and 110 metastatic POG570 donors [31], totalling 664,888 mutations; Fig. 2a–b; Table 1), an adenine two bases downstream (+2) strongly increases C>G odds relative to both C>A (stratified Mantel–Haenszel odds ratio [OR] = 3.21 comparing +2 = A against T) and C>T (OR = 2.46). This +2 adenine bias replicates cleanly in held-out PCAWG, external non-PCAWG, and metastatic POG570 tumours (ORs 2.42–3.47; all cluster-sandwich *p* $< 10^{-75}$; Supplementary Table S2), while purines at +3 also favour C>G over pyrimidines (Table 1). Across all 16 (+2,+3) dinucleotides, odds ratios span 10.5-fold against C>A (TC to AA) and 7.2-fold against C>T (CC to AA; Table 1), whereas guanine at +2 favours SBS2 C>T relative to C>G (OR = 0.63).

Sequential binomial deviance decomposition shows that additive +2 and +3 weights account for 85–92% of total 15-df deviance across cohorts: in the pooled independent cohort, +2 captures 65% (C>G vs C>A) and 71% (C>G vs C>T), with +3 adding 27% and 17% sequentially and 9–12% remaining in the 9-df pairwise residual (Fig. 2b; Supplementary Table S2). Because +1 is fixed within TCN strata, an A-versus-T difference at +2 alters the (+1,+2) dinucleotide step (AA/TT versus AT/AT in TCA) and cannot by itself rule out unoriented duplex properties. Directly decomposing the (+1,+2) interaction across TCN sites reveals overwhelmingly RC-even symmetry in all cohorts (75% vs 6.5% of pairwise deviance for C>G vs C>A; 87% vs 0.45% for C>G vs C>T; Fig. 2b), leaving primer-terminal base stacking an active candidate explanation for the +2 preference and its +1 dependence.

Empirical 1,536-context pentanucleotide stratification (Fig. 2c) shows that +2 adenine enriches C>G similarly within both YTCA (A/T OR = 5.4 vs C>A, 4.4 vs C>T) and RTCA (4.9 and 4.3), whereas +2 guanine reaches its highest share in C>T (35% in YTCA, 31% in RTCA), reconciling these results with DeWeerd *et al.*'s +2 guanine enrichment in YTCAG C>T mutagenesis [22]. Stratifying across all four TCN substrates reveals genuine +1 heterogeneity (*p* $\le 2.7 \times 10^{-4}$; Fig. 2c): the +2 adenine enrichment peaks in TCA and TCG (ORs 3.0–5.3), attenuates in TCC (1.8), and splits in TCT between C>G versus C>A (1.83) and C>G versus C>T (1.26), consistent with (+1,+2) stacking modulation or stronger non-APOBEC C>T dilution at TCT.

Strict attribution purity ($P \ge 0.95$) strengthens the +2 A/T odds ratio to 3.92 (C>G vs C>A) and 2.82 (C>G vs C>T; Table 2). Across tumour types on the +2 OR scale (Fig. 2d; Supplementary Table S2), C>G versus C>T shows zero heterogeneity in every cohort (eight-organ pooled Cochran's *Q* = 4.72, *p* = 0.69, $I^2 = 0\%$), while C>G versus C>A is uniform in POG570 (*Q* = 5.85, *p* = 0.12) with modest combined quantitative variation (ORs 2.91–4.15). The +2 bias persists unchanged after excluding homopolymer flanks, varies by $\le 5\%$ across replication strand (*p* $\ge 0.066$), and stays invariant between diffuse mismatch-repair clustering [32] and strict kataegis (*p* $\ge 0.20$), while transcription strand shows parity on C>G versus C>A (ratio 1.03, *p* = 0.52) and a minor 9% shift on C>G versus C>T (*p* = $1.4 \times 10^{-5}$; Fig. 2e; Table 2).

### Table 1 | Downstream (+2,+3) odds ratios, sequential deviance split, and (+1,+2) parity across 417 independent APOBEC cancers (*N* = 664,888 SNVs)

| (+2,+3) dinucleotide or summary | *n*(C>G) | *n*(C>A) | *n*(C>T) | Raw C>G:C>A | C>G vs C>A OR (95% CI) | Raw C>G:C>T | C>G vs C>T OR (95% CI) |
|---|---|---|---|---|---|---|---|
| AA | 44,949 | 2,231 | 22,116 | 20.15 | 3.80 (3.51–4.11) | 2.03 | 2.94 (2.85–3.04) |
| AG | 28,436 | 1,897 | 13,784 | 14.99 | 2.94 (2.77–3.12) | 2.06 | 2.78 (2.67–2.90) |
| GA | 22,294 | 2,069 | 24,922 | 10.78 | 1.45 (1.37–1.53) | 0.89 | 0.99 (0.97–1.02) |
| AC | 16,942 | 1,850 | 13,382 | 9.16 | 1.37 (1.30–1.44) | 1.27 | 1.45 (1.41–1.49) |
| GG | 18,293 | 1,957 | 21,474 | 9.35 | 1.24 (1.16–1.32) | 0.85 | 0.92 (0.89–0.94) |
| AT | 22,810 | 2,910 | 18,363 | 7.84 | 1.14 (1.09–1.19) | 1.24 | 1.44 (1.40–1.47) |
| TA | 16,791 | 2,232 | 18,492 | 7.52 | 0.93 (0.88–0.98) | 0.91 | 0.94 (0.91–0.96) |
| CA | 13,386 | 2,107 | 18,702 | 6.35 | 0.81 (0.77–0.85) | 0.72 | 0.74 (0.72–0.76) |
| CG | 1,722 | 422 | 2,956 | 4.08 | 0.72 (0.64–0.82) | 0.58 | 0.59 (0.55–0.64) |
| GC | 15,773 | 2,569 | 27,108 | 6.14 | 0.70 (0.65–0.75) | 0.58 | 0.57 (0.55–0.58) |
| TG | 15,326 | 3,098 | 20,375 | 4.95 | 0.66 (0.62–0.70) | 0.75 | 0.77 (0.75–0.79) |
| TT | 33,647 | 5,699 | 29,570 | 5.90 | 0.62 (0.58–0.66) | 1.14 | 1.19 (1.15–1.22) |
| CT | 14,042 | 2,400 | 19,721 | 5.85 | 0.61 (0.57–0.65) | 0.71 | 0.65 (0.63–0.68) |
| GT | 14,164 | 3,171 | 28,957 | 4.47 | 0.46 (0.44–0.49) | 0.49 | 0.45 (0.44–0.47) |
| CC | 7,730 | 1,912 | 16,272 | 4.04 | 0.42 (0.38–0.46) | 0.48 | 0.41 (0.40–0.43) |
| TC | 14,845 | 3,941 | 27,079 | 3.77 | 0.36 (0.34–0.39) | 0.55 | 0.47 (0.46–0.49) |
| +2 = A / G / C / T (A vs T OR) | 113k / 71k / 37k / 81k | — | — | 12.7 / 7.2 / 5.4 / 5.4 | 3.21 (3.03–3.41) | 1.67 / 0.69 / 0.64 / 0.84 | 2.46 (2.40–2.53) |
| +3 = A / G / C / T (A vs T OR) | 97k / 64k / 55k / 85k | — | — | 11.3 / 8.6 / 5.4 / 6.0 | 2.31 (2.19–2.43) | 1.16 / 1.09 / 0.66 / 0.88 | 1.51 (1.47–1.55) |
| Sequential 15-df deviance (+2, +3\|+2, pairwise) | — | — | — | — | 64.5% / 26.8% / 8.8% | — | 71.2% / 16.5% / 12.3% |
| (+1,+2) pairwise symmetry (RC-even vs RC-odd) | — | — | — | — | 74.8% vs 6.5% (ratio 4.6×) | — | 87.0% vs 0.45% (ratio 460×) |

---

### 2.3 Yeast genetics, single-enzyme clones, normal epithelium, and *CAN1* validate the +2 adenine effect

Testing single-position +2 odds ratios outside human tumour cohorts directly addresses enzyme identity, excision confounding, and pathway genetics (Fig. 3; Table 2; Supplementary Table S3). Across 98,079 filtered mutations from *S. cerevisiae* strains expressing human APOBEC [33], deleting *MPH1* shifts abasic-site bypass from template switching into TLS (29 clones, 21,337 TCN SNVs) and reproduces the +2 adenine bias cleanly for both C>G versus C>A (OR = 2.46, *p* = $5.0 \times 10^{-15}$) and C>G versus C>T (OR = 2.65, *p* = $1.0 \times 10^{-131}$), while C>A versus C>T stays flat (OR = 0.95, *p* = 0.66) and wild-type clones agree (OR = 2.42; Fig. 3a–b). The +3 purine enrichment also replicates in *mph1Δ* yeast (A/T OR = 1.95 and 2.34, *p* $\le 1.2 \times 10^{-8}$), as does cross-arm *mph1Δ* C>G versus *ung1Δ* C>T (OR = 2.01). Notably, *mph1Δ* C>T is depleted at +2 = A relative to *ung1Δ* C>T (OR = 0.79, *p* = $1.2 \times 10^{-17}$), consistent with +2 = A shunting excised uracils from C>T into C>G or reflecting +2-dependent Ung1 excision [14]—demonstrating why within-*mph1Δ* C>G versus C>A cleanly isolates post-excision TLS.

Across 194 isogenic human cell-line clones from Petljak *et al.* [6] (Fig. 3c), endogenous APOBEC3A-only clones (*A3B*-knockout, 37 clones) and APOBEC3B-only clones (*A3A*-knockout, 47 clones) both show strong +2 A/T bias (C>G vs C>T OR = 2.43 and 1.86; C>G vs C>A OR = 3.15 and 2.16), whereas double knockouts (*A3A*/*A3B*, 18 clones) are null (OR = 0.97, *p* = 0.93). Deleting *UNG2* leaves 96.6% C>T calls (3.4% transversions versus 46.2% in matched isogenic wild-type lines) while leaving C>T +2 usage unchanged relative to wild-type C>T (OR = 1.03, *p* = 0.60). Crucially, deleting *REV1* reduces the C>G share across isogenic BT-474 and MDA-MB-453 lines by 40% (39.3% to 23.7%), yet the 488 remaining C>G mutations still retain +2 adenine enrichment (OR = 1.75 vs C>T, *p* = $1.7 \times 10^{-4}$; Table 2), indicating that REV1 drives a substantial share of C>G calls while another bypass polymerase mediates the remainder and retains the same +2 preference. Exploratory cell-line DNA-repair knockouts [34] (Extended Data Fig. 2) show consistent downstream persistence out to (+6,+7).

In normal small-intestine crypts (Wang *et al.*, 21 donors [35]) and normal bladder urothelium (Lawson *et al.*, 10 donors [36]; Fig. 3d), +2 A/T odds ratios remain positive for both C>G versus C>A (2.43 and 2.01, *p* $\le 1.3 \times 10^{-8}$) and C>G versus C>T (2.72 and 2.37, *p* $\le 8.9 \times 10^{-35}$) with null C>A versus C>T (1.10 and 1.09), though Wang carries background SBS18 C>A admixture and Lawson includes only 10 donors. Returning to Chan *et al.*'s two *CAN1* reporter sites [1], the C-insertion (C>G) hotspot C530 sits in 5′-AGTGATTGCC[C]AAGAAAACCA-3′ (+2,+3 = AG, the strongest human C>G:C>T dinucleotide in Table 1), whereas the A-insertion (C>T) hotspot C718 sits in 5′-ATTAGAAACC[C]GATAATGGCT-3′ (+1 = G, +2,+3 = AT), illustrating modulation by +1 and +3 alongside +2 = A. AID cohorts [37, 38] are underpowered (Supplementary Table S3).

### Table 2 | Biological validation and confounder robustness on the +2 A/T Mantel–Haenszel odds-ratio scale

| Validation cohort, genotype or stratum | Contrast / scope | C>G vs C>A OR (95% CI) | C>G vs C>T OR (95% CI) |
|---|---|---|---|
| Yeast *mph1Δ* APOBEC (29 clones, 21,337 TCN SNVs) | +2 A/T (C>A vs C>T null OR = 0.95) | 2.46 (1.96–3.09) | 2.65 (2.45–2.87) |
| Yeast *mph1Δ* C>G vs *ung1Δ* C>T (46 clones) | Cross-genotype post-excision test | — | 2.01 (1.88–2.15) |
| Yeast *WT* APOBEC (52 clones) | +2 A/T | — | 2.42 (1.88–3.11) |
| Human *A3B* knockout (A3A-only, 37 clones) | Endogenous APOBEC3A only | 3.15 (2.60–3.82) | 2.43 (2.23–2.66) |
| Human *A3A* knockout (A3B-only, 47 clones) | Endogenous APOBEC3B only | 2.16 (1.65–2.82) | 1.86 (1.43–2.44) |
| Human *A3A*/*A3B* double knockout (18 clones) | Negative control (548 SNVs) | 1.63 (0.61–4.37) | 0.97 (0.51–1.86) |
| Human *REV1* knockout (13 clones, 488 C>G) | 40% drop in C>G share vs wild type | 2.84 (0.99–8.14) | 1.75 (1.31–2.35) |
| Normal small intestine (Wang, 21 donors) | Normal human crypts (SBS18 C>A mix) | 2.43 (2.07–2.85) | 2.72 (2.33–3.16) |
| Normal bladder urothelium (Lawson, 10 donors) | Normal human bladder | 2.01 (1.58–2.56) | 2.37 (2.06–2.71) |
| High-purity tumours ($P \ge 0.95$, combined 417) | Strict attribution threshold | 3.92 (3.38–4.55) | 2.82 (2.57–3.10) |
| ≥ 4 bp homopolymer exclusion (combined 417) | Excludes 12.9% near homopolymers | 3.17 | 2.58 |
| Replication strand (external lag vs lead ratio) | +2 OR ratio (POG570 0.99 / 0.95) | 1.03 (0.93–1.15) | 1.00 (0.94–1.07) |
| Transcription strand (combined TS vs NTS ratio) | +2 OR ratio | 1.03 (0.94–1.13) | 1.095 (1.05–1.14) |
| Clustering ≤ 2 kb vs > 20 kb (combined 417) | +2 OR ratio (kataegis 0.99 / 1.01) | 1.09 (0.95–1.26) | 1.01 (0.95–1.08) |

---

### 2.4 Non-additive (+2,+3) strand-polar coupling and boundary checks

Having accounted for single-base effects, we examined the 8–15% non-additive (+2,+3) pairwise residual by projecting donor-stratified tables onto the unit 3-df RC-odd template derived from PCAWG discovery donors ($\hat\gamma$, where 0 means no differential coupling along that pattern and 1 equals the discovery amplitude; Fig. 4a–c; Table 3). Across held-out PCAWG, external tumours, and POG570, $\hat\gamma$ reached +0.82, +0.64, and +0.65 for C>G versus C>A and +0.72, +0.74, and +0.74 for C>G versus C>T, converging to +0.76–+0.79 at $P \ge 0.95$ while C>A versus C>T stayed bounded below +0.25 (all Holm *p* $\le 9.3 \times 10^{-66}$ on conditional 3-df and 6-df tests; Supplementary Table S2). Within this residual, the 3-df RC-odd subspace captures 16–43% of pairwise deviance across cohorts (20% and 31% pooled, representing 1.9–3.9% of total variance pooled and 1.4–5.9% across individual cohorts, compared with 54–55% in PCAWG discovery [Fig. 1a]), with 29–57% of conditional $\chi^2/\mathrm{df}$ in RC-even. Thus, unoriented duplex energetics cannot be the sole cause of the non-additive (+2,+3) coupling.

At mirrored upstream (−3,−2) offsets, total 15-df deviance drops 2.0- to 3.0-fold across individual cohorts (2.1–2.7× pooled), conditional RC-odd $\chi^2/\mathrm{df}$ falls fivefold on C>G versus C>A and 18–25-fold on C>G versus C>T, and single-base asymmetry switches from +2 = A enrichment to a weaker −2 = C-versus-T pyrimidine motif pattern (OR = 1.97 vs 0.51 against C>A; A/T OR = 1.54 and 1.65; Fig. 4a). Because (−3,−2) sits on unreplicated single-stranded template ahead of the polymerase at insertion whereas (+2,+3) already forms primer–template duplex, this drop supports the duplex geometry rather than acting as a symmetrical control. Across six confounders on $\hat\gamma$ (Fig. 4d; Table 3), conditional differences stay bounded within ±0.30 across transcription strand, YTCA versus RTCA motifs [39], homopolymer removal, and ≤ 2 kb clustering, while external strict kataegis shows slightly stronger C>G-versus-C>T residual coupling (+0.25) and four smaller C>A replication-strand intervals remain inconclusive after correcting a minus-strand indexing error in POG570 [40–44] (Supplementary Note 1). Finally, separate human germline and *de novo* mutation boundary controls (1000 Genomes [45], deCODE [46], and HGDP [47]) fail Haar-uniform B-DNA localisation nulls, show an inverted C>T-versus-transversion pattern, and retain strong RC-odd rate bias at (−3,−2), bounding the scope of strand-parity inference (Supplementary Note 1; Supplementary Table S4).

### Table 3 | Second-layer residual (+2,+3) strand-polar coupling ($\hat\gamma$) and ±0.30 equivalence bounds

| Cohort or confounder | C>G vs C>A $\hat\gamma$ or $\Delta\gamma$ (95% CI) | C>G vs C>T $\hat\gamma$ or $\Delta\gamma$ (95% CI) | Outcome |
|---|---|---|---|
| PCAWG discovery (91 donors) | +0.93 (+0.77 to +1.08) | +0.77 (+0.71 to +0.83) | Discovery reference |
| PCAWG held-out (81 donors) | +0.82 (+0.68 to +0.97) | +0.72 (+0.66 to +0.78) | Replicated (sign-flip *p* = $4.9 \times 10^{-4}$) |
| External non-PCAWG (307 samples) | +0.64 (+0.58 to +0.69) | +0.74 (+0.69 to +0.78) | Replicated (Holm *p* $\le 5.1 \times 10^{-36}$) |
| POG570 metastatic WGS (110 donors) | +0.65 (+0.58 to +0.73) | +0.74 (+0.70 to +0.78) | Replicated (Holm *p* $\le 1.8 \times 10^{-21}$) |
| High purity ($P \ge 0.95$, external / POG570) | +0.77 / +0.76 | +0.79 / +0.78 | Converges across contrasts |
| Replication strand (external; POG570) | +0.05 (−0.08 to +0.18); −0.15 (−0.39 to +0.09) | −0.04 (−0.11 to +0.04); −0.05 (−0.16 to +0.06) | C>T bounded; POG570 C>A inconclusive |
| Transcription strand (external; POG570 TS − NTS) | −0.15 (−0.28 to −0.01); −0.06 (−0.25 to +0.13) | +0.04 (−0.04 to +0.12); +0.01 (−0.08 to +0.09) | All bounded within ±0.30 |
| YTCA − RTCA motifs (POG570, +1 = A) | +0.07 (−0.10 to +0.24) | +0.03 (−0.07 to +0.14) | Both bounded within ±0.30 |
| Clustering ≤ 2 kb vs > 20 kb (external; POG570) | −0.01; +0.09 | +0.17; +0.12 | Bounded; strict kataegis external C>T +0.25 |
| ≥ 4 bp homopolymer exclusion (external; POG570) | +0.61; +0.65 | +0.67; +0.69 | All *p* $\le 2.9 \times 10^{-22}$ |

---

## 3. Discussion

Downstream sequence context—specifically an adenine at +2—biases APOBEC C>G mutagenesis across four human cancer cohorts, eight organ types, *S. cerevisiae* translesion-synthesis mutants, and APOBEC3A-only and APOBEC3B-only human cell lines, spanning a 10.5-fold odds-ratio gradient across (+2,+3) dinucleotides. Whereas DeWeerd *et al.* [22] identified +2 = G enrichment among APOBEC3A C>T mutations in YTCAG, our outcome-choice framing demonstrates that +2 = A acts orthogonally inside both YTCA and RTCA to favour C>G over both C>T and C>A. Mechanistically, two complementary constraints emerge. First, within-*mph1Δ* yeast C>G-versus-C>A replication (OR = 2.46) directly cancels UNG1 uracil-excision context preferences [14], while in the nascent duplex copied 3′ → 5′, the (+1,+2) interaction is overwhelmingly symmetric (75–87% RC-even), keeping primer-terminal base stacking as a live physical contributor alongside the smaller strand-polar (+2,+3) residual (1.9–3.9% of variance). Second, although REV1 protein-template catalysis [9, 12] explains roughly 40% of C>G mutations in isogenic breast cancer knockouts, the persistence of +2 adenine bias among the remaining C>G mutations after *REV1* deletion indicates that an alternative REV1-independent bypass route senses the same downstream sequence.

Three boundaries limit these conclusions. First, C>T outcome contrasts include both UNG-dependent A-rule bypass [10] and direct replication over unexcised uracil, whereas C>A purity requires strict filtering ($P \ge 0.95$) to remove non-APOBEC admixture (as seen in normal intestinal crypts [35]). Second, Chan *et al.*'s *CAN1* sites [1] match at C530 (CCCAAG) but illustrate +1/+3 complexity at C718 (CCCGAT), consistent with quantitative differences across human TCN substrates and downstream (+6,+7) knockout persistence. Third, replication timing and structural-variant breakpoint proximity remain untested covariates. Together, these results move downstream +2/+3 sequence context from an uncharacterised confounder to a major determinant of APOBEC translesion outcome bias.

---

## 4. Methods

### 4.1 Cohorts, signature attribution, and inclusion criteria

Four primary human whole-genome somatic catalogues were analysed on GRCh37 (hg19): PCAWG discovery donors (920 donors, yielding 91 APOBEC-positive donors) and held-out PCAWG validation donors (911 donors, yielding 81 APOBEC-positive donors, 96,336 canonical SNVs) partitioned symmetrically by donor [8]; independent external non-PCAWG tumours from the PCAWG7 compilation across 29 non-PCAWG WGS studies [7], after excluding 149 samples overlapping PCAWG identifiers or donor prefixes, 13 samples with signature reconstruction cosine accuracy below 0.70, and 114 samples with more than 5% sequencing-artefact exposures (SBS43–60), retaining 307 APOBEC-positive samples (367,933 SNVs); and 569 metastatic POG570 donors [31], excluding 1 with cosine accuracy below 0.70 and 369 with more than 5% artefact exposures (SBS43, 45–60, preserving mismatch-repair SBS44), leaving 199 clean donors (110 APOBEC-positive, 296,955 SNVs). Exploratory null screens additionally evaluated 17 external non-PCAWG control-versus-control cohorts (median $\lambda_2 = 1.005$, zero false positives; Supplementary Note 1).

Mutation attribution used published per-SNV SigProfiler posteriors in PCAWG [8] and Bayesian channel posteriors elsewhere: for sample *d*, 96-trinucleotide channel *c*, exposure vector *E* over COSMIC v3 signatures *W*, $P(s \mid d, c) = E_{d,s} W_{c,s} / \sum_j E_{d,j} W_{c,j}$. Unless specified as $P \ge 0.95$ purity sensitivity, canonical APOBEC SNVs required posterior $\ge 0.70$ for SBS2 (limited to C>T) or SBS13 (C>G or C>A), hg19 reference match, 21-bp uppercase repeat-masker clearance, and same-sample inter-mutation spacing $\ge 10\text{ bp}$. A donor or clone is defined as APOBEC-positive if it carries at least one attributed APOBEC SNV (TCN for Petljak clones and Puzon yeast; TCW for normal tissues), and informative for a contrast or Mantel–Haenszel test if it contributes at least one mutation to both compared mutation classes within at least one active stratum. Yeast (98,079 filtered SNVs on sacCer3) [33], human cell-line knockouts (194 non-red daughter clones, 125,930 hg19-matched SNVs) [6], iPSC repair knockouts (13,318 matched SNVs) [34], normal tissues [35, 36], AID cohorts [37, 38], and germline/normal boundary datasets [45–50] followed identical reference-match and $\ge 10\text{ bp}$ spacing checks.

---

### 4.2 Discovery scanner, hairpins, and reverse-complement parity decomposition

The Rust scanner weft evaluates bit-packed ±15 bp windows around pyrimidine-centred mutations against 1:2 locally matched ±500 bp repeat-masked controls using iterative proportional fitting (IPF) [25], Amari Kullback–Leibler divergence $G^2$ [26], and 1,000–2,000 stratified Westfall–Young max-*T* permutations with generalised Pareto tails [27, 28]. Contrasting SBS2 against SBS13 across trinucleotide strata *S* uses stratified $S \times 2 \times 2 \times 4^k$ common-interaction IPF ($G^2_{\mathrm{dd}}$) to remove trinucleotide pooling bias. Hairpin stems in Fig. 1c count contiguous Watson–Crick pairs outward from closing pair (−3,+1) around the 3-nt loop (−2..0), whereas linear controls exclude closing-pair complementarity and evaluate high-purity single-TCA sites.

For any dinucleotide pair relative to the mutated pyrimidine, orthonormal contrasts map {A, C, G, T} onto $\mathbb{R}^3$ ($\chi_R$: purine vs pyrimidine; $\chi_S$: strong vs weak; $\chi_K$: keto vs amino), generating a 9-df zero-marginal interaction space $\mathbb{R}^3 \otimes \mathbb{R}^3$. Reverse-complement exchange $\mathcal{R}$ maps $(b_1, b_2)$ onto $(\overline{b_2}, \overline{b_1})$, preserving $\chi_S$ while inverting $\chi_R$ and $\chi_K$, splitting the nine bases orthogonally ($b_{\mathrm{odd}}^\top b_{\mathrm{even}} < 6.9 \times 10^{-16}$) into a 6-df symmetric subspace (RC-even, eigenvalue +1: containing all unoriented B-DNA tables [23, 24]) and a 3-df strand-polar subspace (RC-odd, eigenvalue −1). For (+1,+2) parity, TCN mutations are stratified by donor alone so +1 and +2 vary jointly over 16 cells, and conditional IPF Fisher-score tests ($T_{\mathrm{sub}}$, eigenvalue floor $10^{-12}$, relative cutoff $10^{-3}$) evaluate RC-even given RC-odd versus RC-odd given RC-even.

---

### 4.3 Stratified odds ratios, sequential deviance, and cluster-robust inference

Donor×trinucleotide-stratified Mantel–Haenszel odds ratios (16 dinucleotides, single positions +2 and +3, and A-versus-T / G-versus-C contrasts) pair Robins–Breslow–Greenland standard errors with delete-1 donor or clone jackknife standard errors ($\max$). Paired condition differences in log-odds ratio (replication strand, transcription strand, and clustering) use delete-1 donor jackknife over the donor union, and cross-genotype yeast comparisons (*mph1Δ* C>G vs *ung1Δ* C>T) use two-sample clone jackknife stratified by trinucleotide. Exact conditional binomial deviance ($G^2_{15}$) and precision-weighted least squares with an intercept ($R^2$) decompose (+2,+3) and (+1,+2) tables hierarchically in Type-I order (first base marginal, second base conditional on first, then 9-df pairwise into 6 RC-even plus 3 RC-odd). Heterogeneity across TCN trinucleotides and cancer organ groups (at least three informative donors) uses inverse-variance Cochran's *Q* and $I^2$.

Second-layer residual projections project cluster-stratified tables onto the unit (+2,+3) RC-odd template (normalised from unclustered PCAWG discovery SBS2 vs SBS13 score vectors) via cluster-robust variance (CR1) [51]:
$$\hat\gamma = \frac{\sum_{k=1}^K s_k}{\sum_{k=1}^K h_k}, \quad \mathrm{SE}_{\mathrm{CR1}}(\hat\gamma) = \frac{\sqrt{\frac{K}{K-1}\sum_{k=1}^K (s_k - \hat\gamma h_k)^2}}{\sum_{k=1}^K h_k},$$
taking $\mathrm{SE} = \max(\mathrm{SE}_{\mathrm{model}}, \mathrm{SE}_{\mathrm{CR1}})$ with Student $t_{K-1}$ degrees of freedom, exact $2^K$ ($K \le 20$) or 2,000-draw sign-flip *p*-values, two one-sided equivalence tests (TOST) [52] at bounds ±0.30 (or upper bound +0.25 for C>A vs C>T) using delete-1 cluster jackknife SEs, and Holm–Bonferroni correction [53].

---

### 4.4 Genomic annotations and cohort provenance

Replication-fork directionality used ENCODE/OK-Seq Repli-seq BigWigs (IMR90, GM06990, K562, HeLa S3) [40–44], defining constitutive lagging/leading strand by $\ge 3/4$ concordance in POG570 after correcting a minus-strand coordinate offset (Supplementary Note 1). Transcription strand was annotated from Ensembl GRCh37.87 (hg19) and GENCODE v46 (hg38) excluding dual-strand gene overlaps and checking external SBS7a (TS/NTS = 0.80) and SBS4 (1.50) polarity controls first. Nearest same-donor same-chromosome distances ($d_{\mathrm{nn}}$ after $\ge 10\text{ bp}$ filtering) defined ≤ 2 kb / ≤ 10 kb clustered versus > 20 kb / > 10 kb dispersed mutations plus strict kataegis ($\ge 3$ APOBEC SNVs within ±10 kb and $d_{\mathrm{nn}} \le 1\text{ kb}$), and homopolymer exclusion removed mutations within ±5 bp of any $\ge 4\text{ bp}$ run. Discovery splits, held-out cohorts, and germline/normal boundary cohorts [45–50] are indexed in Supplementary Note 1 and Supplementary Table S5.

---

## Code and data availability

The unified repository (https://github.com/ojr-projects/weft-repair) ships the Rust `weft` interaction scanner (`rust/`, `python/weft_cli.py`, demo `examples/run_demo.py`), the `weft-repair` Python package (`src/weft_repair/`, `scripts/`, `weft_v1_discovery/`), and archived pan-signature routines (`polbar/`). Analysis scripts include the germline projection example (`examples/run_germline_projection.py`), post-hoc validation runners (`scripts/p3_posthoc_ytca_and_tcr.py`, `scripts/p3_posthoc_r2_diagnostics.py`, `scripts/p3_posthoc_r3_stratification.py`, `scripts/p3_posthoc_r4_marginal_and_mirror.py`, `scripts/p3_posthoc_r5_headline_validation.py`), plotting scripts (`scripts/plot_*.py`), PDF builder (`scripts/build_manuscript_pdf.py`), parity verifiers (`scripts/verify_*.py`), and unit tests (`tests/`). Supplementary Table S5 maps every cohort and contrast to its repository script or result file.

AI-assisted development and author responsibility: statistical implementation was carried out by Gemini Neon, independent statistical and code auditing by Claude Fable 5.2, and figure design and typesetting by Claude Opus 5.5, all under the direction of the author, who takes full responsibility for the analyses and their interpretation.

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

[9] Nair, D. T., Johnson, R. E., Prakash, L., Prakash, S. & Aggarwal, A. K. (2005). Rev1 employs a novel mechanism of DNA synthesis using a protein template. *Science* **309**, 2219–2222. https://doi.org/10.1126/science.1116336

[10] Shibutani, S., Takeshita, M. & Grollman, A. P. (1997). Translesional synthesis on DNA templates containing a single abasic site. *J. Biol. Chem.* **272**, 13916–13922. https://doi.org/10.1074/jbc.272.21.13916

[11] Pagès, V., Johnson, R. E., Prakash, L. & Prakash, S. (2008). Mutational specificity and genetic control of replicative bypass of an abasic site in yeast. *Proc. Natl Acad. Sci. USA* **105**, 1170–1175. https://doi.org/10.1073/pnas.0711227105

[12] Kim, N., Mudrak, S. V. & Jinks-Robertson, S. (2011). The dCMP transferase activity of yeast Rev1 is biologically relevant during the bypass of endogenously generated AP sites. *DNA Repair* **10**, 1262–1271. https://doi.org/10.1016/j.dnarep.2011.09.017

[13] Alexandrov, L. B. et al. (2013). Signatures of mutational processes in human cancer. *Nature* **500**, 415–421. https://doi.org/10.1038/nature12477

[14] Eftedal, I., Guddal, P. H., Slupphaug, G., Volden, G. & Krokan, H. E. (1993). Consensus sequences for good and poor removal of uracil from double stranded DNA by uracil-DNA glycosylase. *Nucleic Acids Res.* **21**, 2095–2101. https://doi.org/10.1093/nar/21.9.2095

[15] Shiraishi, Y. et al. (2015). A simple model-based approach to inferring and visualizing cancer mutation signatures. *PLoS Genet.* **11**, e1005657. https://doi.org/10.1371/journal.pgen.1005657

[16] Aggarwala, V. & Voight, B. F. (2016). An expanded sequence context model broadly explains variability in polymorphism levels across the human genome. *Nat. Genet.* **48**, 349–355. https://doi.org/10.1038/ng.3511

[17] Carlson, J. et al. (2018). Extremely rare variants reveal patterns of germline mutation rate heterogeneity in humans. *Nat. Commun.* **9**, 3753. https://doi.org/10.1038/s41467-018-05936-5

[18] Seplyarskiy, V. B. et al. (2023). A mutation rate model at the basepair resolution identifies the mutagenic effect of polymerase III transcription. *Nat. Genet.* **55**, 2235–2242. https://doi.org/10.1038/s41588-023-01562-0

[19] Laursen, R., Maretty, L. & Hobolth, A. (2022). A flexible model-based framework for robust estimation of mutational signatures. *arXiv* arXiv:2207.02677. https://arxiv.org/abs/2207.02677

[20] Laursen, R., Pelizzola, M., Maretty, L. & Hobolth, A. (2026). Integrating opportunities and parametrized signatures for improved mutational processes estimation in extended sequence contexts. *arXiv* arXiv:2604.21662. https://arxiv.org/abs/2604.21662

[21] Zhu, Y., Neeman, T. M., Yap, V. B. & Huttley, G. A. (2017). Statistical methods for identifying sequence motifs affecting point mutations. *Genetics* **205**, 843–856. https://doi.org/10.1534/genetics.116.195677

[22] DeWeerd, R. A., Németh, E., Póti, Á., Petryk, N., Chen, C.-L., Hyrien, O., Szüts, D. & Green, A. M. (2022). Prospectively defined patterns of APOBEC3A mutagenesis are prevalent in human cancers. *Cell Rep.* **38**, 110555. https://doi.org/10.1016/j.celrep.2022.110555

[23] SantaLucia, J. Jr. (1998). A unified view of polymer, dumbbell, and oligonucleotide DNA nearest-neighbor thermodynamics. *Proc. Natl Acad. Sci. USA* **95**, 1460–1465. https://doi.org/10.1073/pnas.95.4.1460

[24] Olson, W. K., Gorin, A. A., Lu, X.-J., Hock, L. M. & Zhurkin, V. B. (1998). DNA sequence-dependent deformability deduced from protein–DNA crystal complexes. *Proc. Natl Acad. Sci. USA* **95**, 11163–11168. https://doi.org/10.1073/pnas.95.19.11163

[25] Deming, W. E. & Stephan, F. F. (1940). On a least squares adjustment of a sampled frequency table when the expected marginal totals are known. *Ann. Math. Statist.* **11**, 427–444. https://doi.org/10.1214/aoms/1177731829

[26] Amari, S.-I. (2001). Information geometry on hierarchy of probability distributions. *IEEE Trans. Inf. Theory* **47**, 1701–1711. https://doi.org/10.1109/18.930911

[27] Westfall, P. H. & Young, S. S. (1993). *Resampling-based multiple testing: examples and methods for p-value adjustment*. Wiley, New York. ISBN 978-0-471-55761-6

[28] Knijnenburg, T. A. et al. (2009). Fewer permutations, more accurate P-values. *Bioinformatics* **25**, i161–i168. https://doi.org/10.1093/bioinformatics/btp211

[29] Buisson, R. et al. (2019). Passenger hotspot mutations in cancer driven by APOBEC3A and mesoscale genomic features. *Science* **364**, eaaw2872. https://doi.org/10.1126/science.aaw2872

[30] Langenbucher, A. et al. (2021). An extended APOBEC3A mutation signature in cancer. *Nat. Commun.* **12**, 1602. https://doi.org/10.1038/s41467-021-21891-0

[31] Pleasance, E. et al. (2020). Pan-cancer analysis of advanced patient tumors reveals interactions between therapy and genomic landscapes. *Nat. Cancer* **1**, 452–468. https://doi.org/10.1038/s43018-020-0050-6

[32] Mas-Ponte, D. & Supek, F. (2020). DNA mismatch repair promotes APOBEC3-mediated diffuse hypermutation in human cancers. *Nat. Genet.* **52**, 958–968. https://doi.org/10.1038/s41588-020-0674-6

[33] Puzon, A. et al. (2026). Distinct repair processes produce APOBEC-induced deletions, tandem substitutions, and complex mutations in yeast and human cells. *Proc. Natl Acad. Sci. USA* **123**, e2609794123. https://doi.org/10.1073/pnas.2609794123

[34] Zou, X. et al. (2021). A systematic CRISPR screen defines mutational mechanisms underpinning signatures caused by replication errors and endogenous DNA damage. *Nat. Cancer* **2**, 643–657. https://doi.org/10.1038/s43018-021-00200-0

[35] Wang, Y. et al. (2023). APOBEC mutagenesis is a common process in normal human small intestine. *Nat. Genet.* **55**, 246–254. https://doi.org/10.1038/s41588-022-01296-5

[36] Lawson, A. R. J. et al. (2020). Extensive heterogeneity in somatic mutation and selection in the human bladder. *Science* **370**, 75–82. https://doi.org/10.1126/science.aba8347

[37] Taylor, B. J. M. et al. (2013). DNA deaminases induce break-associated mutation showers with implication of APOBEC3B and 3A in breast cancer kataegis. *eLife* **2**, e00534. https://doi.org/10.7554/eLife.00534

[38] Machado, H. E. et al. (2022). Diverse mutational landscapes in human lymphocytes. *Nature* **608**, 724–732. https://doi.org/10.1038/s41586-022-05072-7

[39] Chan, K. et al. (2015). An APOBEC3A hypermutation signature is distinguishable from the signature of background mutagenesis by APOBEC3B in human cancers. *Nat. Genet.* **47**, 1067–1072. https://doi.org/10.1038/ng.3378

[40] Haradhvala, N. J. et al. (2016). Mutational strand asymmetries in cancer genomes reveal mechanisms of DNA damage and repair. *Cell* **164**, 538–549. https://doi.org/10.1016/j.cell.2015.12.050

[41] Seplyarskiy, V. B. et al. (2016). APOBEC-induced mutations in human cancers are strongly enriched on the lagging DNA strand during replication. *Genome Res.* **26**, 174–182. https://doi.org/10.1101/gr.197046.115

[42] Hoopes, J. I. et al. (2016). APOBEC3A and APOBEC3B preferentially deaminate the lagging strand template during DNA replication. *Cell Rep.* **14**, 1273–1282. https://doi.org/10.1016/j.celrep.2016.01.021

[43] Petryk, N. et al. (2016). Replication landscape of the human genome. *Nat. Commun.* **7**, 10208. https://doi.org/10.1038/ncomms10208

[44] Liu, Y., Wu, X., d'Aubenton-Carafa, Y., Thermes, C. & Chen, C.-L. (2023). OKseqHMM: a genome-wide replication fork directionality analysis toolkit. *Nucleic Acids Res.* **51**, e22. https://doi.org/10.1093/nar/gkac1239

[45] Byrska-Bishop, M. et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* **185**, 3426–3440. https://doi.org/10.1016/j.cell.2022.08.004

[46] Palsson, G. et al. (2025). Complete human recombination maps. *Nature* **639**, 700–707. https://doi.org/10.1038/s41586-024-08450-5

[47] Bergström, A. et al. (2020). Insights into human genetic variation and population history from 929 diverse genomes. *Science* **367**, eaay5012. https://doi.org/10.1126/science.aay5012

[48] Sasani, T. A. et al. (2019). Large, three-generation human families reveal post-zygotic mosaicism and variability in germline mutation accumulation. *eLife* **8**, e46922. https://doi.org/10.7554/eLife.46922

[49] Moore, L. et al. (2021). The mutational landscape of human somatic and germline cells. *Nature* **597**, 381–386. https://doi.org/10.1038/s41586-021-03822-7

[50] Abascal, F. et al. (2021). Somatic mutation landscapes at single-molecule resolution. *Nature* **593**, 405–410. https://doi.org/10.1038/s41586-021-03477-4

[51] Cameron, A. C. & Miller, D. L. (2015). A practitioner's guide to cluster-robust inference. *J. Hum. Resour.* **50**, 317–372. https://doi.org/10.3368/jhr.50.2.317

[52] Schuirmann, D. J. (1987). A comparison of the two one-sided tests procedure and the power approach for assessing the equivalence of average bioavailability. *J. Pharmacokinet. Biopharm.* **15**, 657–680. https://doi.org/10.1007/BF01068419

[53] Holm, S. (1979). A simple sequentially rejective multiple test procedure. *Scand. J. Stat.* **6**, 65–70. https://www.jstor.org/stable/4615733

---

## Supplementary material

### Supplementary Note 1 | Negative results, analytical deviations, and data-processing corrections

Development and held-out partitions (PCAWG discovery versus held-out validation donors versus external non-overlapping tumours, alongside 1000 Genomes chromosomes 22, 18, and 20), outcome contrasts, projection directions, and equivalence bounds were locked before inspecting held-out data (with dated version history archived in the public repository). All negative findings, exclusions, cohort overlaps, and bug fixes are documented here:

1. Exploratory pan-cancer discovery scans (Extended Data Fig. 1): Across 19 PCAWG cohorts ($\lambda_2$ mean 0.9931) and 17 external control-versus-control cohorts ($\lambda_2$ median 1.005, zero false positives), 237 of 244 confirmed PCAWG pairs spanned beyond ±2 bp (including 141 long-range pairs out to 15 bp), 12 of 12 three-way APOBEC couplings replicated (capturing stem pairing rather than loop apex), external interaction effect sizes correlated strongly with PCAWG (*r* = 0.908 across 232 pairs in 11 mutational processes), and POLE exonuclease mutagenesis (SBS10a) showed strictly downstream +2 to +6 couplings. Unlike the downstream (+2,+3) sensitivity tests, the broad ±15 bp exploratory scan did not mask $\ge 4$ bp homopolymers.
2. Germline and *de novo* boundary checks (Supplementary Table S4): Across 1000 Genomes chromosomes 22, 18, and 20, deCODE 2025 *de novo* mutations (206,639 SNVs), and 929 PCR-free HGDP genomes on chromosome 21, mirrored rate contrasts against local ±500 bp controls showed predominantly RC-odd structure at upstream (−3,−2) (even/odd conditional per-df ratios 0.16–0.35 versus 1.94–3.88 at (+2,+3)), refuting any universal upstream-even versus downstream-odd rule. Inside 6-df RC-even at (−5,−4), the 3-df B-DNA energetics basis ($\Delta G^\circ_{37}$, Roll, Twist) did not beat 10,000 Haar-uniform random 3-df rotations in two of three datasets (*p* = 0.311 on chromosome 20; *p* = 0.228 in deCODE; driven largely by palindromic AT depletion, *Z* = −4.33 to −6.10) and reversed parity upon $\ge 4$ bp homopolymer removal (2.47× to 0.62×). Non-APOBEC, non-CpG VCN germline sites separated transitions from transversions without separating C>G from C>A (*Z* = +0.27).
3. Negative cross-signature correlation and archived pan-signature checks: An exploratory cross-signature rank correlation between polarity and consistency dropped from 0.6214 in PCAWG discovery to 0.3250 (*p* = 0.1134) in held-out PCAWG and is omitted. Separate pan-signature models across non-APOBEC signatures (including replicated gastric SBS17b alongside SBS40 non-replication in 3 of 5 folds, held-out SBS7a purity loss with ratio 0.709, and coupled SBS2 subset behaviour whose lower confidence bound 0.8339 overlapped contamination simulations up to 0.8430) are archived separately in the repository pan-signature module outside the APOBEC figures.
4. Underpowered and donor-concentrated normal or AID cohorts: Low-count CEPH trios (9,372 DNMs), duplex NanoSeq (10,597 SNVs), Taylor 2013 yeast AID/A3G (7,274 SNVs), and Machado 2022 B-cell AID (8,771 SNVs) lie above the $\gamma \approx 0.25$ detection limit and remain inconclusive. Moore 2021 normal calls concentrate 89.49% in three donors shared with Wang 2023 ($K_{\mathrm{eff}} = 2.77$), Lawson 2020 relies on 10 donors (exact sign-flip *p* = 0.06445 on $\hat\gamma$), and Wang 2023 fails the +0.25 C>A-versus-C>T bound on $\hat\gamma$ (+0.3895) due to SBS18 C>A admixture.
5. Minus-strand indexing fix in POG570: Initial POG570 execution inverted minus-strand replication-fork assignments, flattening lagging-strand bias (0.992×) and failing $\hat\gamma$ equivalence ($\Delta\gamma = +0.2093 \pm 0.0787$, $p_{\mathrm{TOST}} = 0.125$). Correcting that offset restored 1.952× lagging excess (1.55–1.62× per OK-Seq lineage) and passed equivalence constitutively on C>G versus C>T ($\Delta\gamma = -0.0496 \pm 0.0567$) and across all four individual cell lines; both runs appear in Supplementary Table S2.
6. Post-hoc sensitivity and validation analyses: Single-position (−3, −2, +2, +3) tests, (+1,+2) parity decomposition, sequential 15-df deviance splits, empirical 1,536-context pentanucleotides, +2 A/T odds ratios across yeast, cell lines, normal tissues, high-purity subsets, tumour types, and confounders, build-matched transcription strand TOST, mirrored 2×2 comparisons, Haar random-subspace nulls, clustering distances, homopolymer exclusions, and relative information floors were evaluated after primary outcome inspection without modifying earlier primary tests.

---

### Supplementary Table S1 | Exploratory APOBEC closing-pair hairpin stem titration and linear single-TCA ladder

| Analysis series | Cohort or rung | L = 0 | L = 1 (−3,+1) | L = 2 | L = 3 | L = 4 | L ≥ 5 (or $G^2_{\mathrm{dd}}$) | Outcome note |
|---|---|---|---|---|---|---|---|---|
| Closing-pair stem titration | Held-out PCAWG SBS2 | 1.00× | 0.98× | 1.49× | 1.86× | 2.56× | 4.23× (3.60–4.98) | Single pair null |
| Closing-pair stem titration | Held-out PCAWG SBS13 | 1.00× | 1.00× | 1.55× | 2.00× | 2.42× | 4.04× (3.40–4.80) | Monotonic stem rise |
| Closing-pair stem titration | External tumours SBS2 | 1.00× | 0.99× | 1.55× | 1.89× | 2.45× | 4.13× (3.69–4.63) | Replicated externally |
| Closing-pair stem titration | External tumours SBS13 | 1.00× | 0.99× | 1.50× | 1.95× | 2.58× | 3.57× (3.17–4.03) | Replicated externally |
| Closing-pair stem titration | External tumours SBS5 control | 1.00× | 1.01× | 1.02× | 1.05× | 1.06× | 1.17× (0.98–1.39) | Flat negative control |
| Linear $P \ge 0.95$ ladder | All sites (49 external tumours) | — | — | — | — | — | $G^2_{\mathrm{dd}}$ = 1,010.0 | Adjusted *p* = $4.55 \times 10^{-163}$ |
| Linear $P \ge 0.95$ ladder | No closing pair (−3,+1) | — | — | — | — | — | $G^2_{\mathrm{dd}}$ = 458.6 | Adjusted *p* = $2.97 \times 10^{-74}$ |
| Linear $P \ge 0.95$ ladder | Hairpin-free single-TCA sites | — | — | — | — | — | $G^2_{\mathrm{dd}}$ = 161.9 | Adjusted *p* = $1.41 \times 10^{-10}$ |

### Supplementary Table S2 | Somatic APOBEC single-position, (+1,+2) parity, residual $\hat\gamma$, trinucleotide, and organ summaries

| Cohort and analysis | Comparison | C>G vs C>A | C>G vs C>T | Scope and statistical note |
|---|---|---|---|---|
| PCAWG discovery (91 donors; 14 / 48 inf.) | Primary $\hat\gamma$; raw C>G:C>A | +0.926 (+0.768 to +1.084); 8.43:1 | +0.770 (+0.710 to +0.830) | Discovery template; RFD CT $\Delta\gamma = +0.101$ |
| PCAWG held-out (81 donors; 12 / 48 inf.) | Primary $\hat\gamma$; +2 A/T OR | +0.824 (sign-flip *p* = $4.9 \times 10^{-4}$); OR 3.08 | +0.721 (*p* = $1.5 \times 10^{-27}$); OR 2.63 | 15-df add 85.0% / 88.4%; (+1,+2) even/odd 3.2× / 73.6× |
| External non-PCAWG (307 samples; 78 / 192 inf.) | Primary $\hat\gamma$; +2 A/T OR | +0.638 (*p* = $5.1 \times 10^{-36}$); OR 3.04 | +0.736 (*p* = $3.9 \times 10^{-80}$); OR 2.50 | Raw ratio 7.51:1 ($P \ge 0.95$: 12.80:1, $\hat\gamma$ +0.77 / +0.79) |
| External non-PCAWG mirrored (−3,−2) | Conditional even/odd ratio; $T_9$ | 4.18 (vs 0.76); $T_9$ 587.5 → 391.3 | 2.52 (vs 0.51); $T_9$ 2,428.9 → 460.0 | Conditional RC-odd falls 5× / 18× at (−3,−2) |
| POG570 initial run (strand error) | Replication strand TOST | — | Lag/lead 0.992×; $\Delta\gamma = +0.209$ (*p* = 0.125) | Minus-strand indexing offset inverted half of calls |
| POG570 corrected run (110 donors; 48 / 76 inf.) | Primary $\hat\gamma$; +2 A/T OR | +0.653 (*p* = $1.8 \times 10^{-21}$); OR 3.47 | +0.741 (*p* = $1.4 \times 10^{-51}$); OR 2.42 | Constitutive lag 1.95×; $P \ge 0.95$ ratio 19.18:1, $\hat\gamma$ +0.76 / +0.78 |
| POG570 mirrored (−3,−2) | Conditional even/odd ratio; $T_9$ | 5.90 (vs 1.31); $T_9$ 452.7 → 276.7 | 2.85 (vs 0.41); $T_9$ 2,150.8 → 381.4 | Conditional RC-odd falls 5.3× / 25× at (−3,−2) |
| Combined 417 samples (+1,+2) parity | RC-even vs RC-odd share of pw deviance | 74.8% vs 6.5% (ratio 4.6×) | 87.0% vs 0.45% (ratio 460×) | RC-odd accounts for 0.62% / 0.06% of total $R^2$ |
| Combined 417 samples empirical 5-mer check | YTCA; RTCA; YTCT +2 A/T OR | 5.43; 4.89; 1.92 | 4.39; 4.25; 1.28 | +2 = G share in C>T: 35.0% YTCA, 30.6% RTCA |
| Combined 417 samples TCN +2 A/T OR | TCA; TCG; TCC; TCT | 5.26; 3.57; 1.82; 1.83 | 4.35; 3.02; 1.83; 1.26 | Residual $\hat\gamma$: TCA +0.81–0.82 / +0.74–0.76; TCT +0.41–0.48 / +0.77–0.78 |
| Organ heterogeneity (+2 A/T log-OR) | Cochran's *Q* across organs ($K \ge 3$) | POG570 *Q* = 5.85 (*p* = 0.119); comb *Q* = 20.66 | Held-out 0.16; ext 0.77; POG 0.70; comb *p* = 0.69 ($I^2 = 0\%$) | Organ OR range: 2.91–4.15 (CA), 2.31–2.83 (CT) |

### Supplementary Table S3 | Yeast genetics, human cell-line knockouts, normal epithelium, and AID power boundaries

| Cohort or genetic arm | Sample structure | +2 A/T OR (95% CI) | Residual $\hat\gamma$ & interpretation |
|---|---|---|---|
| Puzon 2026 yeast *mph1Δ* | 29 clones (21,337 TCN SNVs; 98,079 total) | CG/CA 2.46 (1.96–3.09); CG/CT 2.65 (2.45–2.87) | $\hat\gamma$ +0.81 / +0.25; +3 OR 1.95 / 2.34; C>A/C>T OR 0.95 |
| Puzon 2026 yeast *mph1Δ* per TCN | TCA; TCC; TCG; TCT | 2.98; 3.60; 4.47; 1.38 (CG/CA) | CG/CT: 3.50; 2.03; 2.94; 1.40; (+1,+2) even/odd 9.9× |
| Puzon 2026 yeast *ung1Δ* comparison | *mph1Δ* C>G vs *ung1Δ* C>T (46 clones) | 2.01 (1.88–2.15) | $\hat\gamma$ +0.16; *mph1Δ* C>T vs *ung1Δ* C>T OR = 0.79 (*p* = $1.2 \times 10^{-17}$) |
| Petljak 2022 *A3B* KO (A3A-only) | 37 clones (23,992 TCN SNVs) | CG/CA 3.15 (2.60–3.82); CG/CT 2.43 (2.23–2.66) | Pure endogenous APOBEC3A retains full +2 bias |
| Petljak 2022 *A3A* KO (A3B-only) | 47 clones (3,637 TCN SNVs) | CG/CA 2.16 (1.65–2.82); CG/CT 1.86 (1.43–2.44) | Endogenous APOBEC3B also retains +2 bias |
| Petljak 2022 *REV1* KO vs isogenic WT | 13 KO vs 18 WT clones (BT-474, MDA-MB-453) | CG/CA 2.84 (0.99–8.14); CG/CT 1.75 (1.31–2.35) | C>G share drops 39.3% → 23.7%; residual C>G retains +2 bias |
| Petljak 2022 *UNG2* KO & *A3A*/*A3B* DKO | 17 *UNG2* KO; 18 double KO clones | DKO CG/CT 0.97 (0.51–1.86) | *UNG2* KO 96.6% C>T (vs WT C>T OR = 1.03, *p* = 0.60) |
| Zou 2021 iPSC repair knockouts | 35 knockout tests (13,318 matched SNVs) | — | PCAWG-vector 1-df tests recover 1.5–2.7× more hits; *OGG1* indistinguishable from *ATP2B4* |
| Wang 2023 normal small intestine | 57 crypts / 21 donors (9,967 TCW) | CG/CA 2.43 (2.07–2.85); CG/CT 2.72 (2.33–3.16) | $\hat\gamma$ +0.42 / +0.86; SBS18 C>A admixture (C>A/C>T OR = 1.10) |
| Lawson 2020 normal bladder | 17 WGS / 10 donors (7,656 TCW) | CG/CA 2.01 (1.58–2.56); CG/CT 2.37 (2.06–2.71) | $\hat\gamma$ +0.53 (sign-flip *p* = 0.064) / +0.74; C>A/C>T OR = 1.09 |
| Taylor 2013 & Machado 2022 AID | 7,274 yeast; 8,771 human B-cell WRC SNVs | — | Underpowered ($\hat\gamma$ CIs span −5.4 to +6.4); inconclusive |

### Supplementary Table S4 | Germline, *de novo*, and donor-concentrated normal boundary controls

| Dataset | Sample and genomic scope | Mirrored rate even/odd ratio (per df) | Haar null and VCN outcome *Z* |
|---|---|---|---|
| 1000 Genomes chr22 / chr18 / chr20 | Three disjoint autosomes (GRCh38) | Chr20: (−5,−4) 2.47×; (−3,−2) 0.28×; (+2,+3) 1.94× | Chr20 Haar *p* = 0.311; VCN CG/CT *Z* = +6.20 / +6.72 / +7.05; no-HP (−5,−4) flips to 0.62× |
| deCODE 2025 & CEPH 2019 DNMs | 206,639 deCODE; 9,372 CEPH SNVs | deCODE: (−5,−4) 1.95×; (−3,−2) 0.16×; (+2,+3) 3.88× | deCODE Haar *p* = 0.228; VCN *Z* = +2.73 / +4.50; CEPH underpowered (pooled TV +2.88) |
| HGDP 929 chr21 | 310,079 pass SNVs (unpolarised) | (−5,−4) 4.58×; (−3,−2) 0.35×; (+2,+3) 2.57× | Haar *p* = 0.0236 (95.3% vs 55.1% null); VCN *Z* = +4.34 / +4.75 |
| Moore 2021 & Abascal 2021 normal | 14 LCM donors; 37 NanoSeq donors | Moore top 3 donors = 89.49% ($K_{\mathrm{eff}} = 2.77$) | Moore shares donors with Wang 2023; NanoSeq null across all four endpoints |

### Supplementary Table S5 | Provenance and traceability: cohort accessions and repository artefact keys

| Manuscript concept or cohort | Genome and accessions | Repository script, result or identifier key | Notes and shared-cohort linkage |
|---|---|---|---|
| Initial PCAWG 50/50 and hairpin closure | hg19 (1,831 donors: 920/911 split) | `splits/pcawg_v1/`; `weft_v1_discovery/results/second_pass_closure/second_pass_closure.json` | Initial scan and closing-pair stem titration |
| Archived pan-signature model suite | hg19 + 1000G (chr22/chr18/chr20) | `polbar/scripts/` & `polbar/results/` | Archived separately in repo; shares PCAWG, non-PCAWG & 1000G |
| Core tumour and 1000G scripts | PCAWG + nonPCAWG + 1000G | `scripts/v03_*.py`, `scripts/v04_*.py`; `results/v0{1,3,4}_*.json`; `examples/run_germline_projection.py` | Discovery vector and held-out evaluations |
| Trio DNMs and PCR-free germline | deCODE (GRCh38), CEPH (hg19), HGDP (GRCh38) | `scripts/p3a_germline_dnm_hgdp_confirmatory.py`; `results/p3a_*.json` | Independent cohorts; zero reference mismatches |
| Metastatic WGS and multi-lineage OK-Seq | POG570 + IMR90/GM06990/K562/HeLa S3 | `scripts/p3b_pog570_somatic_confirmatory.py`; archived initial & strand-corrected JSONs | Independent metastatic cohort; strand fix archived |
| Normal tissues, yeast, and knockouts | Wang/Lawson/NanoSeq/Moore; Puzon/Taylor/Machado; Petljak/Zou | `scripts/p3{c,e}_*.py`; `scripts/v02_*.py`; `results/p3{c,e}_*.json` | Matched hg19 and sacCer3 reference builds |
| Post-hoc stratification and OR validation | All APOBEC tumour, yeast, knockout & normal cohorts | `scripts/p3_posthoc_{ytca_and_tcr,r2_diagnostics,r3_stratification,r4_marginal_and_mirror,r5_headline_validation}.py`; `results/p3_posthoc_*.json` | Includes (+1,+2) parity, sequential deviance, +2 OR validations & confounders |
