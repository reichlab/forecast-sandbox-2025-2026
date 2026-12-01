# GBQR x AR6_fP_tP_cal_xm1_slsp_{shared,nssp} ensembles

Candidate components for the 2026/27 FluSight submission. Each is an equally weighted quantile average
(`hubEnsembles::simple_ensemble`) of a GBQR model and the holiday AR model `AR6_fP_tP_cal_xm1_slsp_shared` (its NSSP
version is `AR6_fP_tP_cal_xm1_slsp_nssp`; see `src/AR6_fourierP_holiday_sl`), built from the components' existing
files in `model-output/`. No model fitting happens here.

| Ensemble | Target | GBQR component | AR component | Reference dates |
|---|---|---|---|---|
| UMass-gbqr_3src_spatial_ar6xm1 | wk inc flu hosp | UMass-gbqr_3src_spatial (US: UMass-gbqr_3src) | UMass-AR6_fP_tP_cal_xm1_slsp_shared | 2023/24 – 2025/26 |
| UMass-gbqr_4src_ar6xm1 | wk inc flu hosp | UMass-gbqr_4src | UMass-AR6_fP_tP_cal_xm1_slsp_shared | 2023/24 – 2025/26 |
| UMass-gbqr_4src_ar6xm1_nssp | wk inc flu prop ed visits | UMass-gbqr_4src_nssp | UMass-AR6_fP_tP_cal_xm1_slsp_nssp | 2025/26 |

There are two candidate submissions, A and B. They use different hospitalization ensembles:

- **A**: `gbqr_3src_spatial_ar6xm1`, the current submission (`UMass-gbqr_3src_spatial_wisar`) with the AR model in place
  of WISAR6.
- **B**: `gbqr_4src_ar6xm1`, using the same non-spatial GBQR for all locations, the hospitalization version of the
  ED-visit ensemble.

Both use the same ED-visit ensemble, `gbqr_4src_ar6xm1_nssp`, which adds the AR model to `gbqr_4src_nssp`, the current
submission's ED-visit model. So both candidates change the ED-visit forecasts too. A submission file would row-bind
the two targets.

Caveats:

- For 2023/24 and 2024/25, `gbqr_4src` uses current NSSP data cut off at each date, not real-time vintages (see
  `src/gbqr_4src/README.md`).
- The NSSP ensemble covers the 25 reference dates its components share: none for the Thanksgiving, Christmas and New
  Year's reference dates 2025-11-29, 2025-12-27 and 2026-01-03 (NSSP's holiday-week reporting lag).
- The sandbox's `gbqr_4src_nssp` outputs were made with idmodels `fc3b39ff`; the production pipeline in
  `src/gbqr_3src_spatial_wisar/nssp/` pins `a8ad6840`. The later commit has fixes that can change GBQR forecasts (for
  example, ILINet HHS-region rows no longer leak into state data) and a newer iddata. So the scores here may not match
  what production's `gbqr_4src_nssp` would give; the two have not been compared.
- The AR components depend on unmerged sarix and idmodels branches; see `src/AR6_fourierP_holiday_sl/README.md`.

## Files

- `run_all.sh`: builds the three ensembles with `../gbqr_ar_ensembles/ensemble_pair.R`, then checks them with
  `../gbqr_ar_ensembles/validate.py`. Needs R with dplyr, readr, hubUtils and hubEnsembles. Run from this directory.
