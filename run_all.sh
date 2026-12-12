#!/usr/bin/env bash
# Re-run the analysis pipeline from the repository root. Needs R with the packages listed in README.md (nothing is installed).
set -euo pipefail
cd "$(dirname "$0")"
for s in 01_main_univariable_mr_mrpresso 02_univariable_pleiotropy_meta 03_lipid_groups_exclusions_loo 04_mvmr_modelsABCD_robust_methods 06_unadjusted_pdff_sensitivity 07_figure1; do
  echo "== $s"; Rscript "scripts/$s.R"
done
for o in FinnGenR12_I9_AVBLOCK MVP_AVB_GCST90475953; do echo "== 08 $o"; Rscript scripts/08_qhet_mvmr_bootstrap_1000.R $o 6; done
echo "== 09"; Rscript scripts/09_qhet_mvmr_summarise_1000.R
