# AR6_fourierP_holiday_sl

`AR6_fourierP_thetaP_cal_xm1` (variant `fp_xm1` of `src/AR6_pooled_holiday`: AR(6), Fourier seasonality with K = 2
harmonics, and holiday effects for the xm1 set of weeks: the week before Christmas week and the Christmas and New
Year's weeks, all shared across locations) with an innovation standard deviation that depends on the previous week's
level (`slsp` in the model names: sigma depends on the level, through a softplus link). Each location's innovation sd
at week t is sigma * softplus(a + coef * x) / softplus(a), where x = y[t-1] minus the location's mean of y, and y is
the series as modeled (fourth root, centered and scaled; `inc_trans_cs`). coef has sarix's data-based default prior
and is shared by all locations; the offset a is learned and shared by all locations. The sd grows at most linearly in
x: at high levels it is about proportional to the distance of x from -a / coef. Three NHSN models, chosen with
`--variant` (two NSSP versions are below):

| variant           | model                                  | holidays | innovations                           |
|-------------------|----------------------------------------|----------|---------------------------------------|
| `slsp_shared`     | `UMass-AR6_fP_tP_cal_xm1_slsp_shared`  | xm1      | normal, as in `fp_xm1`                |
| `slsp_tdf_shared` | `UMass-AR6_fP_tP_cal_xm1_slsp_tdf`     | xm1      | Student's t, one df for all locations |
| `slsp_none`       | `UMass-AR6_fP_tP_cal_none_slsp_shared` | none     | normal                                |

Compare the xm1 variants with `UMass-AR6_fourierP_thetaP_cal_xm1`, which differs only in the innovation sd (and, for
`slsp_tdf_shared`, its distribution), and with each other. `slsp_none` is `slsp_shared` without the holiday effects;
compare it with `UMass-AR6_fourierP_thetaP_cal_none`, which differs only in the innovation sd, and with
`slsp_shared`. The motivation is the residual check in `sarix-flu-dev` (`sarix/holiday-effects/06-residuals.ipynb`):
the residual spread of `fp_xm1` rises with the level on the modeled scale. `slsp_tdf_shared` follows a second check
(`07-residuals-slsp.ipynb`), where the residuals of `slsp_shared` fit a t with about 7 df; in the fits, though, the df
went to its lower bound of 2, and its scores are worse than `slsp_shared`'s.

An earlier version used sd = sigma * exp(coef * x). The feedback of simulated values on the sd made some forecast
paths overflow near the 2024/25 peak (absurd upper quantiles in small locations, and no forecast at all for
2025-01-18), so it was dropped, and sarix no longer offers it.

**Exploratory.** These models were run on 2023/24, 2024/25 and 2025/26 after those seasons' data had been seen, so no
season is held out for them. Do not run or look at forecasts or data for 2026/27 until we decide to unblind it; see the
README of the `sarix-flu-dev` repo.

**Development versions.** The level-dependent sd is in a sarix branch (`elr/sigma-level`, reichlab/sarix PR 19, stacked on PRs 18
and 17) and an idmodels branch (`sigma-level`, reichlab/idmodels PR 49, stacked on PRs 48 and 47), neither merged
yet. `requirements.txt` pins the idmodels branch by commit, and that commit pins the sarix branch.

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt

python main.py --variant=slsp_shared --today_date=2023-12-20 --short_run
```

`run-all-forecasts.sh [variant ...]` runs all 80 reference dates of the three seasons sequentially.

## NSSP versions

Variants `slsp_nssp` and `slsp_none_nssp` are `slsp_shared` and `slsp_none` fit to NSSP's weekly % of ED visits for
flu (target `wk inc flu prop ed visits`) instead of NHSN, as `UMass-AR6_fP_tP_cal_xm1_slsp_nssp` and
`UMass-AR6_fP_tP_cal_none_slsp_nssp` (`_shared` is dropped to fit the hub's 30-character limit on `model_abbr`). The
holiday weeks are the xm1 weeks chosen on NHSN. An EDA of NSSP in 2022/23 and 2023/24, on data reported after those
seasons (not real-time snapshots), gave the same pattern as on NHSN: clear effects in the Christmas and New Year's
weeks, an effect in the week before Christmas week in 2023/24 only, and no Thanksgiving effect. Compare the two with
each other, and with the hub's other NSSP models (e.g. `UMass-AR6_fourierP_thetaP_nssp`).

`run-all-forecasts-nssp.sh [variant ...]` runs them for the 2025/26 reference dates of the hub's other NSSP models:
iddata has NSSP snapshots only from 2025-09-17, and the Thanksgiving, Christmas and New Year's reference dates
(2025-11-29, 2025-12-27 and 2026-01-03) are left out because NSSP's holiday-week reporting lag gives invalid output for
them. The script lists run dates (the Wednesday before each reference date).

```bash
python main.py --variant=slsp_nssp --today_date=2025-12-17 --short_run
```
