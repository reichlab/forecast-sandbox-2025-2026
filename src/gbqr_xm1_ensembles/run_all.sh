#!/bin/bash
# Build the GBQR x AR6_fP_tP_cal_xm1_slsp_{shared,nssp} ensembles from existing model-output files, then validate them.
# No model fitting happens here. Needs R with dplyr, readr, hubUtils and hubEnsembles.
# Run from this directory: bash run_all.sh
set -euo pipefail

# output_model_id  gbqr_component  ar_component  [us_gbqr_component]
pairs=(
  "UMass-gbqr_3src_spatial_ar6xm1  UMass-gbqr_3src_spatial  UMass-AR6_fP_tP_cal_xm1_slsp_shared  UMass-gbqr_3src"
  "UMass-gbqr_4src_ar6xm1          UMass-gbqr_4src          UMass-AR6_fP_tP_cal_xm1_slsp_shared"
  "UMass-gbqr_4src_ar6xm1_nssp     UMass-gbqr_4src_nssp     UMass-AR6_fP_tP_cal_xm1_slsp_nssp"
)

for p in "${pairs[@]}"; do
  # shellcheck disable=SC2086
  Rscript ../gbqr_ar_ensembles/ensemble_pair.R $p
done

cd ../gbqr_ar_ensembles
python3 validate.py "${pairs[@]}"
