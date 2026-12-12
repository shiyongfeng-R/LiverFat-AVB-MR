# LiverFat-AVB-MR

Code, harmonised summary-level data and result tables for the Research Letter:

**Genetically Predicted Liver Fat and Atrioventricular Block: A Mendelian Randomization Analysis**
Qiang Luo, Yihang Song, Meijia Liu, Xin Zheng, Yongfeng Shi (corresponding author; ORCID 0000-0002-0963-4443). Submitted to *Heart Rhythm*.

**Version v1.0.2** (final pre-submission version): new title and framing; Figure 1 redrawn (liver fat univariable MR with two instrument sets; core Model D with MVMR-IVW next to 1,000-resample Q-minimization); the lipid-direction stratification of PDFF variants is archived in results/v3 (S1–S5b) and is not part of the manuscript; exact harmonised SNP counts (51 FinnGen R12, 53 MVP) stated; manuscript Ref 5 is now Chi et al. 2024 (the Pan-UK Biobank paper is cited here, not in the 5-reference letter).

## Summary
Two-sample Mendelian randomization (MR) and multivariable MR (MVMR) tested whether genetically predicted liver fat (MRI proton density fat fraction, PDFF) is related to atrioventricular block (AVB), or whether adiposity and blood pressure explain the observational MASLD–bradyarrhythmia association.
- **Exposure:** PDFF, 56 independent variants (P<5×10⁻⁸, r²<0.001), BMI-adjusted UK Biobank GWAS (GCST90994130). A sensitivity analysis used an independent PDFF GWAS without BMI adjustment (GCST90016673; 10 variants) to address collider bias.
- **Outcomes:** AVB in FinnGen R12 (I9_AVBLOCK) and MVP (phecode 426.2), random-effects meta-analysed; MVP cardiac pacemaker in situ (426.91) and sinoatrial node dysfunction (427.8) are secondary.
- **Covariates (MVMR):** BMI, systolic blood pressure, ApoB, triglycerides, type 2 diabetes.
- **Methods:** IVW (multiplicative random effects) with weighted median, MR-Egger, MR-PRESSO and Cochran Q; multivariable MR (Model D: PDFF, BMI, SBP, ApoB) with MVMR-IVW, MVMR-Median, MVMR-Lasso, MVMR-Egger, Q-minimisation (qhet_mvmr; percentile bootstrap CI, 1,000 resamples) and conditional F-statistics; leave-one-out and an exploratory lipid-direction stratification of PDFF variants are archived in results/v3 and not reported in the manuscript.
- **Main finding:** genetically predicted PDFF was not associated with AVB in univariable MR (pooled OR 1.01, 95% CI 0.94–1.09). In Model D, pooled MVMR-IVW for PDFF was nominally inverse (OR 0.900, 95% CI 0.812–0.998, P=.046) with weak conditional instruments (conditional F 8.1; unadjusted instruments 4.0); Q-minimisation (1,000 resamples) gave 0.90 (0.77–1.05), so an independent effect of liver fat remains uncertain. BMI and SBP stayed positively associated with AVB. Full numbers: \`results/\` and the manuscript.
- **Harmonised variants:** of 56 candidate BMI-adjusted PDFF variants, 51 (FinnGen R12 AVB) and 53 (MVP AVB) were harmonised; all 10 unadjusted-PDFF variants were harmonised in both. Variants not harmonised: FinnGen rs115018611, rs140584594, rs28601761, rs505922, rs9266184; MVP rs11668882, rs28601761, rs505922.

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
| Outcome (primary) | Atrioventricular block, FinnGen R12 `I9_AVBLOCK` (7,850 cases / 375,343 controls) | FinnGen R12 | Kurki MI et al., Nature 2023;613:508-518, PMID 36653562; https://r12.risteys.finngen.fi/endpoints/I9_AVBLOCK |

Outcome definitions: FinnGen I9_AVBLOCK uses ICD-10 I44.0–I44.3 and ICD-9 426[0-1]. MVP phecode 426.2 maps to ICD-10-CM I44.0–I44.3, I44.30, I44.39 and I45.5 and to ICD-9-CM 426.0, 426.10–426.13 and 426.6 (https://csg.sph.umich.edu/larsf/exprsweb/phecodes/426.2/; the phecode map version used by MVP was not verified). Neither definition separates first-degree from high-grade AVB.

## Repository structure
```
scripts/    R scripts 01-07 (run in order; see run_all.sh); python_prep/ = reference-only data-preparation code
data/       harmonised summary-level data (SNP x outcome tables, MVMR matrices, IV tables)
  harmonised/    exposure-outcome harmonised SNP tables (PDFF 56 IVs, groups, BMI, SBP, ApoB, TG, T2D)
  unadj_pdff/    unadjusted-PDFF (GCST90016673) IV, lipid-direction table, harmonised outcomes, Model D MVMR matrix
  iv_tables/     instrument tables per exposure / MVMR model
results/    result tables (main/, v3/, v4/) and v4_statistical_supplement.md
figure/     Figure 1 (PDF vector and 600-dpi PNG)
CHECKSUMS.sha256   SHA-256 of every file in scripts/, data/ and results/
```

| Script | Purpose | Main outputs |
|---|---|---|
| 01_main_univariable_mr_mrpresso.R | Univariable MR (IVW-MRE, weighted median, Egger, Q), MR-PRESSO (PDFF), FinnGen+MVP meta, core MVMR-IVW with conditional F | results/main/ |
| 02_univariable_pleiotropy_meta.R | Univariable pleiotropy table, FE vs DL meta | results/v3/S6, S12a |
| 03_lipid_groups_exclusions_loo.R | Archived exploratory analysis (not in the manuscript): lipid-direction stratification, locus exclusions, alternative groupings, Wald P_het, leave-one-out | results/v3/S1–S5b |
| 04_mvmr_modelsABCD_robust_methods.R | MVMR Models A–D: IVW, Median, Lasso, Egger, heterogeneity Q, `qhet_mvmr` point estimates, conditional F (gencov=0 vs phenotypic covariance) | results/v3/S7–S12b |
| 05_qhet_mvmr_bootstrap_modelD.R | (v1.0.0, superseded) 100-resample percentile bootstrap with the package function; kept for comparison | results/v4/V1 |
| 08_qhet_mvmr_bootstrap_1000.R | **v1.0.1:** qhet_mvmr percentile bootstrap, 1,000 resamples, Model D (FinnGen R12 and MVP AVB); vectorised re-implementation of the same algorithm, checked against MVMR::qhet_mvmr before each run | results/v5/ (draws, point estimates, logs) |
| 09_qhet_mvmr_summarise_1000.R | percentile CIs, convergence rate, DerSimonian-Laird pooled OR (95% CI, I²) and comparison with the 100-resample result | results/v5/V2, V3 |
| 06_unadjusted_pdff_sensitivity.R | Unadjusted-PDFF sensitivity analysis (univariable, MR-PRESSO, grouping, Model D MVMR) | results/v4/U1–U5 |
| 07_figure1.R | Figure 1 (v1.0.2): panel A univariable PDFF MR with two instrument sets; panel B Model D MVMR-IVW vs Q-minimisation (1,000 resamples) | results/v5/Figure1.pdf/png (copied to figure/) |

Deviation to note: `MVMR::qhet_mvmr(CI = TRUE)` uses BCa intervals, which need one refit per SNP (about 40 s per fit with the package code) and were not feasible. We report SNP-resampling percentile bootstrap intervals (seed 20261212). v1.0.0 used 100 resamples; v1.0.1 uses 1,000 resamples (all converged) with script 08, a vectorised re-implementation of the package algorithm whose point estimates were identical to the package output (maximum absolute difference 0) on the full sample and on 5 bootstrap resamples per outcome. With 1,000 resamples the FinnGen PDFF interval is 0.46–1.21 (0.42–0.97 with 100); see results/v5/V3_qhet_100_vs_1000_comparison.csv.

## Software
R 4.5.1 (macOS arm64). Packages (base R 'parallel' is also used): TwoSampleMR 0.6.3, MVMR 0.4, MRPRESSO 1.0, MendelianRandomization 0.10.0, meta 8.2.1, metafor 4.8.0, boot 1.3.31, ggplot2 4.0.0, patchwork 1.3.2, dplyr 1.1.4. The scripts never install packages; a missing package is reported and the related step is skipped. The data-preparation scripts in `scripts/python_prep/` used Python 3 with pandas and pysam (1000 Genomes phase 3 EUR clumping).

## Reproduce
```bash
git clone https://github.com/shiyongfeng-R/LiverFat-AVB-MR.git
cd LiverFat-AVB-MR
bash run_all.sh            # scripts 01-04, 06-09 (about 1-2 h; MR-PRESSO and MVMR-Lasso dominate)
for o in FinnGenR12_I9_AVBLOCK MVP_AVB_GCST90475953; do Rscript scripts/08_qhet_mvmr_bootstrap_1000.R $o 6; done   # 1,000 resamples, under 1 min each
Rscript scripts/09_qhet_mvmr_summarise_1000.R
sha256sum -c CHECKSUMS.sha256   # verify the shipped files
```
Scripts take paths relative to the repository root, so they can be launched from any directory. Re-running writes new tables to `results/main`, `results/v3` and `results/v4`, overwriting the shipped copies. MR-PRESSO and bootstrap steps use fixed seeds, but the shipped results came from a macOS arm64 build and may differ in the last digits on other platforms. The harmonisation step (raw GWAS to `data/`) is not part of the one-click run because it needs large raw GWAS files; the harmonised tables are provided.

## Citation and licence
Please cite the manuscript when published.

**Licence scope.** The MIT License (see LICENSE) applies only to the original analysis scripts in this repository and to the derived result tables and figure produced by the authors. The third-party GWAS summary statistics from which the harmonised tables in `data/` are derived (UK Biobank, FinnGen, the Million Veteran Program and the GWAS Catalog, including Pan-UK Biobank) remain subject to the terms of use of their respective cohorts and data providers; the MIT License does not relicense them. Please consult the original sources and cite them when reusing these data.
