#!/usr/bin/env bash
# Re-run the analysis pipeline from the repository root. Needs R with the packages listed in README.md (nothing is installed).
set -euo pipefail
cd "$(dirname "$0")"
for s in 01_main_univariable_mr_mrpresso 02_univariable_pleiotropy_meta 03_lipid_groups_exclusions_loo 04_mvmr_modelsABCD_robust_methods 06_unadjusted_pdff_sensitivity; do
  echo "== $s"; Rscript "scripts/$s.R"
done
# Scripts 05, 08 and 09 (earlier qhet_mvmr bootstrap) are superseded by script 10 in v1.0.3 and are not part of the pipeline.
echo "== 10"; Rscript scripts/10_qhet_corrected_modelD.R
echo "== 07 (Figure 1; needs results from 01-04, 06 and 10)"; Rscript scripts/07_figure1.R
