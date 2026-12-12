# LiverFat-AVB-MR

Code, harmonised summary-level data and result tables for the Research Letter:

**Liver Fat or Cardiometabolic Burden? Mendelian Randomization Evidence on Atrioventricular Block**
Qiang Luo, Yihang Song, Meijia Liu, Xin Zheng, Yongfeng Shi (corresponding author; ORCID 0000-0002-0963-4443). Submitted to *Heart Rhythm*.

## Summary
Two-sample Mendelian randomization (MR) and multivariable MR (MVMR) tested whether genetically predicted liver fat (MRI proton density fat fraction, PDFF) is related to atrioventricular block (AVB), or whether adiposity and blood pressure explain the observational MASLD–bradyarrhythmia association.
- **Exposure:** PDFF, 56 independent variants (P<5×10⁻⁸, r²<0.001), BMI-adjusted UK Biobank GWAS (GCST90994130). A sensitivity analysis used an independent PDFF GWAS without BMI adjustment (GCST90016673; 10 variants) to address collider bias.
- **Outcomes:** AVB in FinnGen R12 (I9_AVBLOCK) and MVP (phecode 426.2), random-effects meta-analysed; MVP pacemaker (426.91) and sinoatrial node dysfunction (427.8) are secondary.
- **Covariates (MVMR):** BMI, systolic blood pressure, ApoB, triglycerides, type 2 diabetes.
- **Methods:** IVW (multiplicative random effects), weighted median, MR-Egger, MR-PRESSO, Cochran Q, leave-one-out, Wald test for an exploratory lipid-direction stratification of PDFF variants, MVMR-IVW, MVMR-Median, MVMR-Lasso, MVMR-Egger, Q-minimisation (`qhet_mvmr`) with a percentile-bootstrap CI, and conditional F-statistics.
- **Main finding:** genetically predicted PDFF was not associated with AVB (meta-analysed OR 1.01, 95% CI 0.94–1.09); BMI and systolic blood pressure stayed associated with AVB in MVMR. Full numbers: `results/` and the manuscript.

## Public data sources
No individual-level data are used or included. All inputs are public GWAS summary statistics.

| Role | Trait | Accession | Source / reference |
|---|---|---|---|
| Exposure (main) | Liver fat, MRI-PDFF (BMI-adjusted; UKB, n=71,488) | GCST90994130 | Jamialahmadi O et al., Nat Genet 2026;58(11):2772-2777, PMID 42907524 |
| Exposure (sensitivity) | Liver fat, MRI-PDFF (no BMI covariate; UKB, n=32,858) | GCST90016673 | Liu Y et al., eLife 2021;10:e65554, PMID 34128465 |
| Covariate | Body mass index (n=532,396) | GCST90029007 | PMID 29892013 (per GWAS Catalog) |
| Covariate | Systolic blood pressure (n=469,767) | GCST90029011 | PMID 29892013 (per GWAS Catalog) |
| Covariate | Apolipoprotein B (Pan-UKB EUR, n=399,003) | GCST90691568 | Karczewski KJ et al., Nat Genet 2025;57:2408-2417, PMID 40968291 |
| Covariate | Triglycerides (Pan-UKB EUR, n=400,639) | GCST90691583 | PMID 40968291 |
| Covariate | Type 2 diabetes, PheCode 250.2 (Pan-UKB EUR; 22,768 cases) | GCST90691952 | PMID 40968291 |
| Outcome (primary) | Atrioventricular block, PheCode 426.2 (MVP EUR; 14,859 cases / 424,492 controls) | GCST90475953 | Verma A et al., Science 2024;385:eadj1182, PMID 39024449 |
| Outcome (secondary) | Cardiac pacemaker in situ, PheCode 426.91 (MVP EUR; 18,459 cases) | GCST90475960 | PMID 39024449 |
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
| 03_lipid_groups_exclusions_loo.R | Exploratory lipid-direction stratification, locus exclusions, alternative groupings, Wald P_het, leave-one-out | results/v3/S1–S5b |
| 04_mvmr_modelsABCD_robust_methods.R | MVMR Models A–D: IVW, Median, Lasso, Egger, heterogeneity Q, `qhet_mvmr` point estimates, conditional F (gencov=0 vs phenotypic covariance) | results/v3/S7–S12b |
| 05_qhet_mvmr_bootstrap_modelD.R | `qhet_mvmr` percentile bootstrap CI for Model D (100 resamples) | results/v4/V1 |
| 06_unadjusted_pdff_sensitivity.R | Unadjusted-PDFF sensitivity analysis (univariable, MR-PRESSO, grouping, Model D MVMR) | results/v4/U1–U5 |
| 07_figure1.R | Figure 1 | results/v4/Figure1_v4.* (copied to figure/) |

Deviation to note: `MVMR::qhet_mvmr(CI = TRUE)` uses BCa intervals, which need one refit per SNP and were not feasible; script 05 reports percentile bootstrap intervals from SNP resampling (boot::boot, 100 resamples, seed 20261212).

## Software
R 4.5.1 (macOS arm64). Packages: TwoSampleMR 0.6.3, MVMR 0.4, MRPRESSO 1.0, MendelianRandomization 0.10.0, meta 8.2.1, metafor 4.8.0, boot 1.3.31, ggplot2 4.0.0, patchwork 1.3.2, dplyr 1.1.4. The scripts never install packages; a missing package is reported and the related step is skipped. The data-preparation scripts in `scripts/python_prep/` used Python 3 with pandas and pysam (1000 Genomes phase 3 EUR clumping).

## Reproduce
```bash
git clone https://github.com/shiyongfeng-R/LiverFat-AVB-MR.git
cd LiverFat-AVB-MR
bash run_all.sh            # scripts 01-04, 06, 07 (about 1-2 h; MR-PRESSO and MVMR-Lasso dominate)
ITER=100 Rscript scripts/05_qhet_mvmr_bootstrap_modelD.R   # about 25 min on 10 cores
sha256sum -c CHECKSUMS.sha256   # verify the shipped files
```
Scripts take paths relative to the repository root, so they can be launched from any directory. Re-running writes new tables to `results/main`, `results/v3` and `results/v4`, overwriting the shipped copies. MR-PRESSO and bootstrap steps use fixed seeds, but the shipped results came from a macOS arm64 build and may differ in the last digits on other platforms. The harmonisation step (raw GWAS to `data/`) is not part of the one-click run because it needs large raw GWAS files; the harmonised tables are provided.

## Citation and licence
Please cite the manuscript when published. Code and data tables are released under the MIT License (see LICENSE). The underlying GWAS summary statistics remain subject to the terms of their original sources.
