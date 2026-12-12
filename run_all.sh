#!/usr/bin/env bash
# Re-run the analysis pipeline from the repository root. Needs R with the packages listed in README.md (nothing is installed).
set -euo pipefail
cd "$(dirname "$0")"
for s in 01_main_univariable_mr_mrpresso 02_univariable_pleiotropy_meta 03_lipid_groups_exclusions_loo 04_mvmr_modelsABCD_robust_methods 06_unadjusted_pdff_sensitivity 07_figure1; do
  echo "== $s"; Rscript "scripts/$s.R"
done
echo "Skipped: scripts/05_qhet_mvmr_bootstrap_modelD.R (slow). Run it separately: ITER=100 Rscript scripts/05_qhet_mvmr_bootstrap_modelD.R"
