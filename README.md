# LiverFat-AVB-MR

Code, harmonised summary-level data and result tables for the Research Letter:

**Genetically Predicted Liver Fat and Atrioventricular Block: A Mendelian Randomization Analysis**
Qiang Luo, Yihang Song, Meijia Liu, Xin Zheng, Yongfeng Shi (corresponding author; ORCID 0000-0002-0963-4443). Submitted to *Heart Rhythm*.

**Version v1.0.4** (text-only revision of the manuscript; no analysis, result table or figure changed from v1.0.3). Previous note, v1.0.3 (final pre-submission version). Changes from v1.0.2: (i) the Q-minimisation (qhet_mvmr) results are replaced by a corrected implementation - non-negative tau^2, heterogeneity target L-K instead of L-2, IVW start values, following the MVMR 0.4.9 release notes (the earlier MVMR 0.4 algorithm passed the optimised objective value rather than the optimised parameter into the weights and targeted L-2) - rerun for the BMI-adjusted instruments, the unadjusted PDFF instruments and an assumed-correlation sensitivity setting (script 10, results/v6_qhet_corrected/; 1,000 SNP bootstrap resamples x 3 settings x 2 cohorts = 6,000 fits, all converged); (ii) Figure 1 redrawn with the corrected estimates and the unadjusted-PDFF Q-minimisation row; (iii) the manuscript, cover letter and supplement are aligned to these numbers. Earlier Q-minimisation outputs (results/v4/V1, results/v5/V2-V3, results/v3/S11) are kept only as superseded history. Version v1.0.2 introduced the new title and framing; the lipid-direction stratification of PDFF variants is archived in results/v3 (S1-S5b) and is not part of the manuscript; manuscript Ref 5 is Chi et al. 2024 (the Pan-UK Biobank paper is cited here, not in the 5-reference letter).

## Summary
Two-sample Mendelian randomization (MR) and multivariable MR (MVMR) tested whether genetically predicted liver fat (MRI proton density fat fraction, PDFF) is related to atrioventricular block (AVB), as a complementary genetic test of the observational MASLD–bradyarrhythmia association (no formal mediation analysis; PDFF is not clinical MASLD, and AVB is not all bradyarrhythmias).
- **Exposure:** PDFF, 56 independent variants (P<5×10⁻⁸, r²<0.001), BMI-adjusted UK Biobank GWAS (GCST90994130). A sensitivity analysis used a separate UK Biobank PDFF GWAS without BMI adjustment (GCST90016673; 10 variants) to address collider bias.
- **Outcomes:** AVB in FinnGen R12 (I9_AVBLOCK) and MVP (phecode 426.2), random-effects meta-analysed; MVP cardiac pacemaker in situ (426.91) and sinoatrial node dysfunction (427.8) are secondary.
- **Covariates (MVMR):** BMI, systolic blood pressure, ApoB, triglycerides, type 2 diabetes.
- **Methods:** IVW (multiplicative random effects) with weighted median, MR-Egger, MR-PRESSO and Cochran Q; multivariable MR (Model D: PDFF, BMI, SBP, ApoB) with MVMR-IVW, MVMR-Median, MVMR-Lasso, MVMR-Egger, corrected Q-minimisation (script 10; 1,000 SNP bootstrap resamples per cohort) and conditional F-statistics; leave-one-out and an exploratory lipid-direction stratification of PDFF variants are archived in results/v3 and not reported in the manuscript.
- **Main finding:** genetically predicted PDFF was not associated with AVB in univariable MR (pooled OR 1.01, 95% CI 0.94–1.09; unadjusted instruments 0.95, 0.88–1.02). In Model D, pooled MVMR-IVW for PDFF was nominally inverse (OR 0.900, 95% CI 0.812–0.998, P=.046) with weak conditional instruments (conditional F about 8; about 4 with unadjusted instruments). The corrected Q-minimisation gave PDFF OR 0.834 (0.590–1.032) in FinnGen R12, 0.915 (0.783–1.168) in MVP and 0.887 (0.769–1.023) pooled (unadjusted instruments: pooled 0.890, 0.769–1.031; assumed-correlation sensitivity: pooled 0.895, 0.772–1.039). Single-cohort Q-minimisation intervals are bootstrap percentile intervals; pooled intervals are DerSimonian-Laird Wald intervals using the cohort bootstrap SEs. Neither instrument set showed evidence of a positive causal association; weak conditional instruments limit inference about an independent effect of liver fat. BMI (pooled Q-minimisation 1.52, 1.24–1.85) and SBP (1.35, 1.19–1.54) were positively associated, consistent with Chi et al. 2024 (not new findings; mediation was not tested). Full tables: results/ and results/v4_statistical_supplement.md.
- **Harmonised variants:** of 56 candidate BMI-adjusted PDFF variants, 51 (FinnGen R12 AVB) and 53 (MVP AVB) were harmonised; all 10 unadjusted-PDFF variants were harmonised in both. Variants not harmonised: FinnGen rs115018611, rs140584594, rs28601761, rs505922, rs9266184; MVP rs11668882, rs28601761, rs505922.

## Instrument selection and harmonisation (added in v1.0.4)
- **Clumping (BMI-adjusted PDFF, GCST90994130):** 4,570 candidate variants at P<5e-8; 49 not present in the 1000 Genomes phase 3 EUR reference were dropped; exact LD clumping with 1000 Genomes EUR genotypes (n=503), greedy by P, r2<0.001 within a **10,000-kb** window, gave **56** instruments (maximum pairwise r2 within 10 Mb in the final set 0.00096). The unadjusted PDFF set (GCST90016673) was clumped the same way (815 variants to 10 instruments). The preparation code is reference-only (`scripts/python_prep/`).
- **Harmonisation with outcomes:** custom Python harmonisation, not TwoSampleMR `harmonise_data`, so no `action=` setting applies. Variants absent from the outcome, with mismatched alleles or invalid SEs were dropped; strand flips were resolved by complement; palindromic (A/T, C/G) variants were dropped when an allele frequency was missing or between 0.42 and 0.58, or when the exposure and outcome allele frequencies disagreed about which allele was major, otherwise kept. Of the 56 candidates, FinnGen R12 AVB lost 4 missing variants and 1 palindromic variant (51 harmonised); MVP AVB lost 2 missing and 1 palindromic variant (53 harmonised).
- **Univariable instrument strength** (`data/python_subtype_mr_results.csv`, F=(beta/se)^2): BMI-adjusted PDFF instruments, mean F 123.0 (FinnGen R12 AVB, 51 variants) and 119.0 (MVP AVB, 53 variants), minimum 30.0; the 56-instrument set before harmonisation had mean F 119.3. Summed instrument R2 about 0.087. Unadjusted PDFF instruments (10): mean F 152.9, median 41.9, minimum 31.1.
- **Between-cohort heterogeneity, core MVMR Model D (MVMR-IVW, DerSimonian-Laird):** PDFF I2=0%; BMI I2=74.0% (results/v3/S12b), so the pooled BMI estimate is an average across two cohorts.
- **FinnGen R12 I9_AVBLOCK counts:** 7,850 cases / 375,343 controls are the counts in the FinnGen R12 GWAS manifest for the summary statistics used in the MR. The Risteys web page for the endpoint lists 8,067 cases, a different analysis denominator; the manuscript keeps the manifest counts. Endpoint definition: hospital discharge or cause of death, ICD-10 I44.0-I44.3 / ICD-9 426[0-1]; controls exclude I9_OTHHEART (other heart disease).

## Public data sources
No individual-level data are used or included. All inputs are public GWAS summary statistics.

| Role | Trait | Accession | Source / reference |
|---|---|---|---|
| Exposure (main) | Liver fat, MRI-PDFF (BMI-adjusted; UKB, n=71,488) | GCST90994130 | Jamialahmadi O et al., Nat Genet 2026;58(11):2772-2777, PMID 42907524 |
| Exposure (sensitivity) | Liver fat, MRI-PDFF (no BMI covariate; UKB, n=32,858) | GCST90016673 | Liu Y et al., eLife 2021;10:e65554, PMID 34128465 |
| Covariate | Body mass index (UKB, BOLT-LMM; n=532,396) | GCST90029007 | Loh PR et al., Mixed-model association for biobank-scale datasets. Nat Genet 2018;50(7):906-908, doi:10.1038/s41588-018-0144-6, PMID 29892013 (as linked in the GWAS Catalog) |
| Covariate | Systolic blood pressure (UKB, BOLT-LMM; n=469,767) | GCST90029011 | Loh PR et al., Nat Genet 2018;50(7):906-908, PMID 29892013 (as linked in the GWAS Catalog) |
| Covariate | Apolipoprotein B (Pan-UKB EUR, n=399,003) | GCST90691568 | Karczewski KJ et al., Nat Genet 2025;57:2408-2417, PMID 40968291 |
| Covariate | Triglycerides (Pan-UKB EUR, n=400,639) | GCST90691583 | PMID 40968291 |
| Covariate | Type 2 diabetes, PheCode 250.2 (Pan-UKB EUR; 22,768 cases) | GCST90691952 | PMID 40968291 |
| Outcome (primary) | Atrioventricular block, PheCode 426.2 (MVP EUR; 14,859 cases / 424,492 controls) | GCST90475953 | Verma A et al., Science 2024;385:eadj1182, PMID 39024449 |
| Outcome (secondary) | Cardiac pacemaker in situ (not implantation), PheCode 426.91 (MVP EUR; 18,459 cases) | GCST90475960 | PMID 39024449 |
| Outcome (secondary) | Sinoatrial node dysfunction, PheCode 427.8 (MVP EUR; 6,431 cases) | GCST90475980 | PMID 39024449 |
| Outcome (primary) | Atrioventricular block, FinnGen R12 `I9_AVBLOCK` (7,850 cases / 375,343 controls; from the FinnGen R12 GWAS manifest) | FinnGen R12 | Kurki MI et al., Nature 2023;613:508-518, PMID 36653562; https://r12.risteys.finngen.fi/endpoints/I9_AVBLOCK (the Risteys web page shows 8,067 cases for the endpoint, a different analysis denominator; the MR uses the GWAS manifest counts) |

Outcome definitions: FinnGen I9_AVBLOCK uses ICD-10 I44.0–I44.3 and ICD-9 426[0-1]. MVP phecode 426.2 maps to ICD-10-CM I44.0–I44.3, I44.30, I44.39 and I45.5 and to ICD-9-CM 426.0, 426.10–426.13 and 426.6 (https://csg.sph.umich.edu/larsf/exprsweb/phecodes/426.2/; the phecode map version used by MVP was not verified). Neither definition separates first-degree from high-grade AVB.

## Repository structure
```
scripts/    R scripts 01-04, 06, 10, then 07 (see run_all.sh; 05, 08 and 09 are superseded); python_prep/ = reference-only data-preparation code
data/       harmonised summary-level data (SNP x outcome tables, MVMR matrices, IV tables)
  harmonised/    exposure-outcome harmonised SNP tables (PDFF 56 IVs, groups, BMI, SBP, ApoB, TG, T2D)
  unadj_pdff/    unadjusted-PDFF (GCST90016673) IV, lipid-direction table, harmonised outcomes, Model D MVMR matrix
  iv_tables/     instrument tables per exposure / MVMR model
results/    result tables (main/, v3/, v4/, v5/, v6_qhet_corrected/) and v4_statistical_supplement.md
            v6_qhet_corrected/ = corrected Q-minimisation (current), incl. Figure1_v103_plot_data.csv and audit/ (verbatim audit scripts and logs)
            v5/ = superseded Q-minimisation (MVMR 0.4 algorithm), kept as history; see results/v5/SUPERSEDED.md
figure/     Figure 1 (PDF vector and 600-dpi PNG); written by scripts/07_figure1.R
CHECKSUMS.sha256   SHA-256 of every file in scripts/, data/ and results/
```

| Script | Purpose | Main outputs |
|---|---|---|
| 01_main_univariable_mr_mrpresso.R | Univariable MR (IVW-MRE, weighted median, Egger, Q), MR-PRESSO (PDFF), FinnGen+MVP meta, core MVMR-IVW with conditional F | results/main/ |
| 02_univariable_pleiotropy_meta.R | Univariable pleiotropy table, FE vs DL meta | results/v3/S6, S12a |
| 03_lipid_groups_exclusions_loo.R | Archived exploratory analysis (not in the manuscript): lipid-direction stratification, locus exclusions, alternative groupings, Wald P_het, leave-one-out | results/v3/S1–S5b |
| 04_mvmr_modelsABCD_robust_methods.R | MVMR Models A–D: IVW, Median, Lasso, Egger, heterogeneity Q, `qhet_mvmr` point estimates, conditional F (gencov=0 vs phenotypic covariance) | results/v3/S7–S12b |
| 05_qhet_mvmr_bootstrap_modelD.R | (v1.0.0, superseded by script 10) 100-resample percentile bootstrap with the package function; kept for comparison | results/v4/V1 |
| 08_qhet_mvmr_bootstrap_1000.R | (v1.0.1, superseded by script 10 in v1.0.3) qhet_mvmr percentile bootstrap, 1,000 resamples, Model D (FinnGen R12 and MVP AVB); vectorised re-implementation of the same algorithm, checked against MVMR::qhet_mvmr before each run | results/v5/ (draws, point estimates, logs) |
| 09_qhet_mvmr_summarise_1000.R | (superseded) percentile CIs, convergence rate, DerSimonian-Laird pooled OR (95% CI, I²) and comparison with the 100-resample result | results/v5/V2, V3 |
| 06_unadjusted_pdff_sensitivity.R | Unadjusted-PDFF sensitivity analysis (univariable, MR-PRESSO, grouping, Model D MVMR) | results/v4/U1–U5 |
| 10_qhet_corrected_modelD.R | **v1.0.3:** corrected Q-minimisation (non-negative tau^2, target L-K, IVW start; MVMR 0.4.9 algorithm implemented independently), Model D with BMI-adjusted PDFF, unadjusted PDFF and assumed-correlation settings; 1,000 SNP bootstrap resamples per cohort (seed 20261212); about 2 min on 2 cores | results/v6_qhet_corrected/Qhet_corrected_results.csv and 6 draw files |
| 07_figure1.R | Figure 1 (v1.0.3): panel A univariable PDFF MR with two instrument sets; panel B Model D MVMR-IVW vs corrected Q-minimisation (BMI-adjusted and unadjusted PDFF). Run after 10 | figure/Figure1.pdf, figure/Figure1.png (600 dpi), results/v6_qhet_corrected/Figure1_v103_plot_data.csv |

Q-minimisation notes. (1) Algorithm: the corrected implementation (script 10) uses a non-negative tau^2, a heterogeneity target of L-K (L variants, K exposures) and the IVW estimate as start value, following the MVMR 0.4.9 release notes; no package was installed or upgraded (the shipped MVMR remains 0.4). The earlier outputs came from the MVMR 0.4 algorithm, which used the optimised objective value instead of the parameter optimum in the weights and a target of L-2, and are superseded. (2) Intervals: MVMR::qhet_mvmr(CI = TRUE) uses BCa intervals that need one refit per variant and were not feasible; single-cohort intervals are SNP-resampling bootstrap percentile intervals (1,000 resamples, seed 20261212, all converged), and pooled intervals are DerSimonian-Laird Wald intervals using the cohort bootstrap SEs. (3) The corrected results were first obtained in an independent audit run (verbatim scripts and logs in results/v6_qhet_corrected/audit/); script 10 reproduces them byte-for-byte (Qhet_corrected_results.csv and all six draw files identical, checked in v1.0.3). (4) The audit's recalculated conditional F with the MVMR 0.4.9 denominator (L-K+1) is 8.15 (FinnGen) and 8.01 (MVP) for BMI-adjusted PDFF and 4.00 and 3.93 for unadjusted PDFF; the older tables (results/v3/S9, results/v4/U5) use the earlier denominator (8.08, 7.94; 3.96, 3.89), so the manuscript says "about 8" and "about 4".

## Software
R 4.5.1 (macOS arm64). Packages (base R 'parallel' is also used): TwoSampleMR 0.6.3, MVMR 0.4, MRPRESSO 1.0, MendelianRandomization 0.10.0, meta 8.2.1, metafor 4.8.0, boot 1.3.31, ggplot2 4.0.0, patchwork 1.3.2, dplyr 1.1.4. The scripts never install packages; a missing package is reported and the related step is skipped. The data-preparation scripts in `scripts/python_prep/` used Python 3 with pandas and pysam (1000 Genomes phase 3 EUR clumping).

## Reproduce
```bash
git clone https://github.com/shiyongfeng-R/LiverFat-AVB-MR.git
cd LiverFat-AVB-MR
bash run_all.sh            # scripts 01-04, 06, 10, 07 (about 1-2 h; MR-PRESSO and MVMR-Lasso dominate; script 10 about 2 min)
sha256sum -c CHECKSUMS.sha256   # verify the shipped files
```
Scripts take paths relative to the repository root, so they can be launched from any directory. Re-running writes new tables to results/main, results/v3, results/v4 and results/v6_qhet_corrected and the figure to figure/, overwriting the shipped copies. MR-PRESSO and bootstrap steps use fixed seeds, but the shipped results came from a macOS arm64 build and may differ in the last digits on other platforms. The harmonisation step (raw GWAS to `data/`) is not part of the one-click run because it needs large raw GWAS files; the harmonised tables are provided.

## Citation and licence
Please cite the manuscript when published.

**Licence scope.** The MIT License (see LICENSE) applies only to the original analysis scripts in this repository and to the derived result tables and figure produced by the authors. The third-party GWAS summary statistics from which the harmonised tables in `data/` are derived (UK Biobank, FinnGen, the Million Veteran Program and the GWAS Catalog, including Pan-UK Biobank) remain subject to the terms of use of their respective cohorts and data providers; the MIT License does not relicense them. Please consult the original sources and cite them when reusing these data.
