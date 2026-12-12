# v4 statistical supplement (Heart Rhythm Research Letter: MASLD/PDFF and AVB)

> **v1.0.3 notice:** all Q-minimisation (qhet_mvmr) numbers in sections 2-7 below come from the earlier MVMR 0.4 algorithm and are superseded by section 8 (corrected algorithm). Other analyses are unchanged.

Generated 2026-12-12 (Apia time, UTC+13). All R ran on 史教授's Mac with /usr/local/bin/Rscript and no new packages. Number sources are in `mac_r_output_v4/`.

## 1. BMI collider bias and unadjusted PDFF
- **GCST90994130** (Jamialahmadi O, Nat Genet 2026, PMID 42907524) included "BMI at MRI" among its covariates, so it is BMI-adjusted. It is the only GCST accession for that paper, so the paper provides no unadjusted version.
- **Unadjusted alternative: GCST90016673**
  - Liu Y et al. eLife 2021;10:e65554; doi:10.7554/eLife.65554; PMID 34128465.
  - UK Biobank White British, n=32,858, BOLT-LMM, no BMI covariate.
  - Units: SD (inferred: the SE-implied SD was 0.987).
  - File MD5 verified.
  - Haas ME and Parisinos CA were not searched (未核实).
- Both studies come from the UK Biobank imaging subsample, so their samples probably overlap. Neither overlaps the outcome cohorts.
- **Instruments:** 815 SNVs at P<5e-8, reduced to 10 independent IVs by 1000G EUR exact clumping (r²<0.001, 10 Mb).
- **Univariable results (U1/U2)**

  | Outcome | IVW OR (95% CI); P | Weighted median | Egger | Q / MR-PRESSO |
  |---|---|---|---|---|
  | FinnGen AVB | 0.91 (0.76–1.09); P=0.32 | 0.85 (0.74–0.98) | 0.89; intercept P=0.80 | Q P=0.006; MR-PRESSO global P=0.018, 1 outlier, corrected OR 0.84 |
  | MVP AVB | 0.96 (0.88–1.04); P=0.27 | — | — | — |
  | MVP cardiac pacemaker in situ (PPM) | 0.87 (0.79–0.96); P=0.007 | — | — | — |
  | MVP SSS | 0.83 (0.70–0.99); P=0.042 | — | — | — |
  | **AVB meta** | **0.95 (0.88–1.02); P=0.16**; I²=0, Q P=0.65 | — | — | — |

  For comparison, the BMI-adjusted main analysis gave AVB meta 1.01 (0.94–1.09).
- **Lipid-direction grouping (U3/U3b), 5 vs 5 IVs**
  - Retention variants: PNPLA3, TM6SF2, APOE, rs10787429, rs2642438.
  - AVB meta: concordant 0.97 (0.79–1.19); retention 0.95 (0.86–1.04); P_het=0.82.
  - P_het for the other outcomes: cardiac pacemaker in situ (PPM) 0.084; SSS 0.213.
  - The main-analysis P_het=0.009 was therefore **not replicated**, although power with 10 IVs is low.
- **Model D MVMR (U4/U5; FinnGen 343 SNPs, MVP 351)**
  - AVB meta IVW: PDFF 0.92 (0.85–1.00), P=0.045; BMI 1.58 (1.34–1.86); SBP 1.31 (1.19–1.45); ApoB 1.00 (0.90–1.12).
  - Other methods, PDFF: Median 0.92 (0.83–1.02); Lasso 0.90 (0.83–0.97); Egger 0.94 (0.86–1.04).
  - Conditional F (gencov=0): PDFF **3.9–4.0** (weak), BMI 33.7, SBP 34.2, ApoB 25.3.

## 2. Model C (PDFF + BMI + SBP + ApoB + TG + T2D), AVB meta DL (S8/S12b)

| Method | PDFF | BMI | SBP | ApoB |
|---|---|---|---|---|
| IVW | 0.89 (0.81–0.98) | 1.42 (1.23–1.65) | 1.37 (1.23–1.52) | 1.09 (1.01–1.16) |
| Median | 0.88 (0.78–0.995) | — | — | — |
| Lasso | 0.90 (0.82–0.98) | — | — | — |
| Egger | 0.93 (0.83–1.03) | — | — | — |

- TG 1.01 (0.95–1.09); T2D 1.05 (0.98–1.13).
- Egger intercept P: 0.16 / 0.44 / 0.92 / 0.84.
- Q P≤0.0015.
- Conditional F (gencov=0 vs phenocov sensitivity): PDFF 7.4/8.2, BMI 21.2/23.2, SBP 24.6/27.2, ApoB 35.6/44.0, TG 39.6/59.4, T2D 6.3/7.7.
- qhet point estimates (FinnGen): PDFF 0.83, BMI 1.23, SBP 1.49. No CI was computed because it is too slow.
- Conclusion: Model C agrees with Model D in direction and size.

## 3. qhet_mvmr (Q-minimization, weak-instrument robust), Model D
- Point estimates
  - FinnGen: PDFF 0.77, BMI 1.19, SBP 1.36, ApoB 1.04.
  - MVP AVB: PDFF 0.91, BMI 1.62, SBP 1.25, ApoB 1.03.
- **Bootstrap 95% CI, 1,000 resamples (results/v5/V2_qhet_mvmr_modelD_bootstrap1000.csv; v1.0.1 replaces the earlier 100-resample table V1)**

  | Exposure | Outcome | 100 resamples OR (95% CI) | 1,000 resamples OR (95% CI) | Pooled I² |
  |---|---|---|---|---|
  | PDFF | FinnGen R12 | 0.77 (0.42–0.97) | 0.77 (0.46–1.21) | — |
  | PDFF | MVP AVB | 0.91 (0.84–1.14) | 0.91 (0.81–1.13) | — |
  | PDFF | Pooled (DL) | 0.90 (0.77–1.04) | 0.90 (0.77–1.05) | 0% |
  | BMI | FinnGen R12 | 1.19 (0.91–1.57) | 1.19 (0.95–1.55) | — |
  | BMI | MVP AVB | 1.62 (1.44–1.85) | 1.62 (1.42–1.85) | — |
  | BMI | Pooled (DL) | 1.42 (1.05–1.92) | 1.42 (1.05–1.91) | 79% |
  | SBP | FinnGen R12 | 1.36 (1.10–1.66) | 1.36 (1.11–1.71) | — |
  | SBP | MVP AVB | 1.25 (0.95–1.45) | 1.25 (0.99–1.52) | — |
  | SBP | Pooled (DL) | 1.29 (1.10–1.52) | 1.30 (1.12–1.52) | 0% |
  | ApoB | FinnGen R12 | 1.04 (0.85–1.28) | 1.04 (0.88–1.28) | — |
  | ApoB | MVP AVB | 1.03 (0.87–1.14) | 1.03 (0.85–1.14) | — |
  | ApoB | Pooled (DL) | 1.03 (0.92–1.16) | 1.03 (0.92–1.16) | 0% |

  - Point estimates are unchanged (they do not depend on the bootstrap). Only the percentile limits moved: with 1,000 resamples the FinnGen PDFF interval is 0.46–1.21 (it was 0.42–0.97 with 100 resamples, which crossed the null only by chance of the small number of draws). All 1,000 resamples were finite and converged (optim code 0) for both outcomes (convergence rate 100%).
  - Pooled PDFF is 0.90 (0.77–1.05; I²=0%), so the weak-instrument-robust method gives no support for a direct PDFF effect. The pooled BMI estimate is heterogeneous across cohorts (I²=79%).
  - **Deviation from the package default:** MVMR::qhet_mvmr(CI = TRUE) returns BCa intervals, whose jackknife needs one refit per SNP (about 340 fits at about 40 s each with the package code). We report SNP-resampling **percentile bootstrap** intervals (seed 20261212; resample indices drawn in the master process, so results do not depend on the number of cores). The pooled estimate is a DerSimonian-Laird meta-analysis of the two cohort point estimates using their bootstrap SEs.
  - **Implementation:** the package code recomputes a 344-SNP loop inside every objective call, so one fit takes about 40 s. scripts/08 uses a vectorised re-implementation of the same algorithm (same optimize() over tau, same Nelder-Mead starts and weights, only the loops replaced by matrix operations; 0.1 s per fit). Before each run the script compares the two on the full sample and on 5 bootstrap resamples; the maximum absolute difference was 0 (identical to floating-point precision) for both outcomes. This is a re-implementation, not the package function itself, and is stated as such in the repository.
  - qhet was not run for the unadjusted-PDFF Model D.
- **Why results were identical under different pcor:** pcor is the correlation between the estimation errors of the SNP–exposure associations. In the Q weights it enters only through βᵀΣβ (SNP-exposure SEs ≈ 0.002–0.01, squared ≈ 1e-5). This is several orders of magnitude smaller than the variance of the SNP–outcome association, sy² (FinnGen ≈ 1e-4–1e-3). Changing pcor therefore barely affects the weights or the estimates (identical to 3+ decimal places), so the identity matrix was used.
- **Conditional F, gencov=0 vs phenocov_mvmr (Model D, FinnGen):** PDFF 8.1/8.0, BMI 43.4/38.4, SBP 32.7/34.1, ApoB 35.4/32.5. The conclusion does not change, and PDFF stays below 10.

## 4. Method classification
- **Weak-instrument robust:** Q-minimization (qhet_mvmr) with bootstrap CI. Conditional F is the diagnostic.
- **Pleiotropy robust:** MVMR-Median (majority valid), MVMR-Lasso (penalizes invalid IVs), MVMR-Egger (InSIDE, directional pleiotropy intercept).
- IVW is neither.

## 5. AVB coding (verified)
- **FinnGen R12 I9_AVBLOCK** (https://r12.risteys.finngen.fi/endpoints/I9_AVBLOCK)
  - Hospital discharge and cause of death: ICD-10 I44.0–I44.3; ICD-9 426[0-1].
  - Control exclusion: I9_OTHHEART.
  - Does not include I44.4–I44.7 (fascicular or bundle branch block) or I45.x.
- **Phecode 426.2 "Atrioventricular block"** (https://csg.sph.umich.edu/larsf/exprsweb/phecodes/426.2/)
  - ICD-10-CM I44.0, I44.1, I44.2, I44.3, I44.30, I44.39, I45.5.
  - ICD-9-CM 426.0, 426.10–426.13, 426.6.
  - Contains no bundle branch block, but I45.5 / 426.6 (other specified heart block, including sinoatrial block) are included.
  - The exact phecode map version used by MVP is 未核实.
- **Common limitation:** neither definition can distinguish first-degree from second- or third-degree (high-grade) AVB.

## 6. v1.0.1 addendum
- **Outcome naming:** the MVP secondary outcome (GCST90475960, phecode 426.91) is called **cardiac pacemaker in situ** everywhere; it records the presence of a pacemaker, not the implantation procedure.
- **Exposure units (SE-based check):** median of SE·√(2pq·N) over common variants (MAF 5–95%, first 1.5 million rows or full file): PDFF BMI-adjusted ≈ 0.99 (earlier check), PDFF unadjusted 0.987, BMI 0.986, SBP 0.988, ApoB 1.126, triglycerides 1.127. The first four are consistent with SD units; the Pan-UKB values are about 1.13, so the text says 'approximately per 1-SD'. Type 2 diabetes is on the log-odds scale.
- **BMI and SBP sources:** GCST90029007 (BMI) and GCST90029011 (SBP) are linked in the GWAS Catalog to PMID 29892013 (Loh PR et al., Mixed-model association for biobank-scale datasets, Nat Genet 2018;50:906-908, doi:10.1038/s41588-018-0144-6). They are distinct from Reference 5 (Pan-UK Biobank, PMID 40968291), which supplies ApoB, triglycerides and type 2 diabetes (GCST90691568, GCST90691583, GCST90691952). The letter cites the BMI/SBP accessions only, because of the 5-reference limit.
- **Wording:** the unadjusted PDFF GWAS is described as 'a separate UK Biobank PDFF GWAS', since it probably overlaps in samples with the BMI-adjusted GWAS.

## 7. v1.0.2 addendum
- **Reference 5 of the letter is Chi X et al.** (Effects of body mass index and blood pressure on atrioventricular block: two-sample Mendelian randomization. Heart Rhythm 2024;21(2):174-183; doi:10.1016/j.hrthm.2023.10.024; PMID 37918507; verified in PubMed). Its abstract reports that genetically predicted BMI (OR 1.40, 1.10–1.78), SBP and DBP were associated with AV block, so our BMI and SBP results are consistent with it and are not presented as new. The Pan-UK Biobank paper (Karczewski KJ et al., Nat Genet 2025;57:2408-2417, PMID 40968291) is cited only in the repository README; the letter gives GWAS Catalog accessions.
- **Case/control counts:** FinnGen R12 I9_AVBLOCK 7,850 / 375,343 (R12 manifest, finngen_R12_manifest.tsv); MVP AVB phecode 426.2 14,859 / 424,492 (GCST90475953); cardiac pacemaker in situ 426.91 18,459 / 427,553 (GCST90475960); sinoatrial node dysfunction 427.8 6,431 / 439,404 (GCST90475980); counts from the GWAS Catalog study records.
- **Harmonised variants:** of 56 candidate BMI-adjusted PDFF variants, 51 (FinnGen R12 AVB) and 53 (MVP AVB; the same 53 for pacemaker in situ and SSS) entered the models; 50 are shared and 54 are in at least one. Not harmonised: FinnGen rs115018611, rs140584594, rs28601761, rs505922, rs9266184; MVP rs11668882, rs28601761, rs505922 (six of the eight variant-outcome omissions were absent from the extracted outcome rows; rs28601761 was extracted for both outcomes but is not in the harmonised table; the exact exclusion rule for it was not re-audited). All 10 unadjusted-PDFF variants were harmonised in every outcome. MVMR Model D used 344 (FinnGen) and 352 (MVP) variants.
- **Core estimates quoted in the letter (pooled, DerSimonian-Laird; results/v3/S12b):** MVMR-IVW PDFF OR 0.900 (0.812–0.998), P=0.0457; BMI 1.50 (1.23–1.82); SBP 1.34 (1.21–1.48); ApoB 1.06 (0.99–1.14). Q-minimisation PDFF 0.90 (0.77–1.05) (results/v5/V2). Pleiotropy-robust pooled ranges: PDFF 0.88–0.92, BMI 1.49–1.59, SBP 1.33–1.37 (earlier drafts quoted up to 1.60 for BMI; recomputation from the random-effects rows gives 1.59). Conditional F for PDFF 8.1 (phenotypic-covariance version 8.0); unadjusted instruments 4.0 (FinnGen; 3.9 in MVP).
- **Figure 1 (v1.0.2):** the lipid-direction panel was removed; it is archived in results/v3 (S1–S5b). The new figure shows (A) univariable PDFF MR with BMI-adjusted and unadjusted instruments and (B) Model D MVMR-IVW beside Q-minimisation; plot data in results/v5/Figure1_v102_plot_data.csv. Secondary outcomes (cardiac pacemaker in situ, sinoatrial node dysfunction) are in results/main and results/v3.

## 8. v1.0.3 addendum: corrected Q-minimisation (supersedes the Q-minimisation numbers in sections 2-6 and 7)

**What changed.** The earlier Q-minimisation (qhet_mvmr via the MVMR 0.4 algorithm and its vectorised copy, scripts 05/08/09) used the optimised objective value instead of the parameter optimum in the weights and a heterogeneity target of L-2. It was recomputed following the MVMR 0.4.9 release notes (non-negative tau^2, target L-K, IVW start values; script 10, implemented independently, no package installed or upgraded). Three settings x two cohorts x 1,000 SNP bootstrap resamples = 6,000 fits, all converged (n_ok = 1,000 each). Seed 20261212; script 10 reproduces the audit run (results/v6_qhet_corrected/audit/) byte-for-byte.

**Intervals.** Single cohorts: bootstrap percentile 95% CI. Pooled: DerSimonian-Laird random-effects Wald CI using the cohort bootstrap SEs (tau^2 = 0 for PDFF, SBP; BMI tau^2 = 0.016 adjusted, 0.010 unadjusted).

**BMI-adjusted PDFF instruments, exposure-effect covariance 0**

| Exposure | FinnGen R12 | MVP | Pooled |
|---|---|---|---|
| PDFF | 0.834 (0.590-1.032) | 0.915 (0.783-1.168) | 0.887 (0.769-1.023) |
| BMI | 1.358 (1.156-1.579) | 1.665 (1.500-1.851) | 1.516 (1.242-1.850) |
| SBP | 1.369 (1.124-1.669) | 1.342 (1.125-1.570) | 1.353 (1.191-1.536) |
| ApoB | 1.034 (0.939-1.147) | 1.081 (0.972-1.174) | 1.058 (0.990-1.131) |

**Unadjusted PDFF instruments, covariance 0**

| Exposure | FinnGen R12 | MVP | Pooled |
|---|---|---|---|
| PDFF | 0.883 (0.601-1.153) | 0.893 (0.716-1.048) | 0.890 (0.769-1.031) |
| BMI | 1.474 (1.271-1.758) | 1.752 (1.546-1.963) | 1.622 (1.371-1.918) |
| SBP | 1.321 (1.102-1.611) | 1.317 (1.120-1.549) | 1.319 (1.164-1.494) |
| ApoB | 0.943 (0.831-1.123) | 1.053 (0.977-1.158) | 1.019 (0.924-1.124) |

**BMI-adjusted PDFF instruments, assumed phenotypic correlation matrix (results/v3/S7)**

| Exposure | FinnGen R12 | MVP | Pooled |
|---|---|---|---|
| PDFF | 0.843 (0.602-1.072) | 0.927 (0.818-1.219) | 0.895 (0.772-1.039) |
| BMI | 1.359 (1.155-1.590) | 1.670 (1.504-1.861) | 1.519 (1.241-1.858) |
| SBP | 1.368 (1.122-1.669) | 1.344 (1.129-1.572) | 1.354 (1.192-1.538) |
| ApoB | 1.035 (0.940-1.144) | 1.083 (0.976-1.177) | 1.060 (0.991-1.133) |

**Reading.** In every setting the PDFF intervals include 1 in each cohort and pooled (BMI-adjusted: pooled 0.887, 0.769-1.023; unadjusted: 0.890, 0.769-1.031; assumed-correlation: 0.895, 0.772-1.039). Together with the MVMR-IVW estimate (0.900, 0.812-0.998; unadjusted 0.920, 0.848-0.998) this supports "no evidence of a positive causal association", with the independent effect of liver fat uncertain because the conditional instruments are weak. Corrected pooled BMI 1.516 (1.242-1.850) and SBP 1.353 (1.191-1.536) are positive. The previous pooled Q-minimisation PDFF 0.90 (0.77-1.05), BMI 1.42 and SBP 1.30 should no longer be cited.

**Conditional F.** With the MVMR 0.4.9 denominator (L-K+1) the audit gives 8.15 (FinnGen) and 8.01 (MVP) for BMI-adjusted PDFF and 4.00 and 3.93 for unadjusted PDFF; tables S9/U5 use the earlier denominator (8.08, 7.94; 3.96, 3.89). The manuscript therefore says "about 8" and "about 4". Heterogeneity Q degrees of freedom should be L-K in the corrected convention; Q is only indicative when instruments are weak.

**FinnGen case count.** I9_AVBLOCK 7,850 cases / 375,343 controls are the counts in the R12 GWAS manifest used for the MR; the Risteys web page lists 8,067 cases for the endpoint (a different analysis denominator), and the manuscript keeps the manifest counts.

**Files.** results/v6_qhet_corrected/ (Qhet_corrected_results.csv, six draws files, run log, Figure1_v103_plot_data.csv, audit/). Figure 1 is written to figure/ by scripts/07_figure1.R.
