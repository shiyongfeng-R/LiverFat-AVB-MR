# v4 statistical supplement (Heart Rhythm Research Letter: MASLD/PDFF and AVB)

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
  | MVP PPM | 0.87 (0.79–0.96); P=0.007 | — | — | — |
  | MVP SSS | 0.83 (0.70–0.99); P=0.042 | — | — | — |
  | **AVB meta** | **0.95 (0.88–1.02); P=0.16**; I²=0, Q P=0.65 | — | — | — |

  For comparison, the BMI-adjusted main analysis gave AVB meta 1.01 (0.94–1.09).
- **Lipid-direction grouping (U3/U3b), 5 vs 5 IVs**
  - Retention variants: PNPLA3, TM6SF2, APOE, rs10787429, rs2642438.
  - AVB meta: concordant 0.97 (0.79–1.19); retention 0.95 (0.86–1.04); P_het=0.82.
  - P_het for the other outcomes: PPM 0.084; SSS 0.213.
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
- **Bootstrap 95% CI (V1_qhet_mvmr_modelD_bootstrapCI.csv)**

  | Exposure | FinnGen | MVP AVB | DL meta (bootstrap SE) |
  |---|---|---|---|
  | PDFF | 0.77 (0.42–0.97) | 0.91 (0.84–1.14) | 0.90 (0.77–1.04) |
  | BMI | 1.19 (0.91–1.57) | 1.62 (1.44–1.85) | 1.42 (1.05–1.92) |
  | SBP | 1.36 (1.10–1.66) | 1.25 (0.95–1.45) | 1.29 (1.10–1.52) |
  | ApoB | 1.04 (0.85–1.28) | 1.03 (0.87–1.14) | 1.03 (0.92–1.16) |

  The weak-instrument-robust method gives a PDFF CI that crosses 1 in the meta, so it does not support a direct PDFF effect. This deviates from the package default: CI=TRUE in qhet_mvmr uses BCa, whose jackknife step needs about one refit per SNP (about 340 fits × 40 s), which is not feasible. We used a nonparametric SNP-resampling **percentile bootstrap** (boot::boot, 100 resamples, 10-core multicore, seed fixed), which must be stated in the methods.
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
