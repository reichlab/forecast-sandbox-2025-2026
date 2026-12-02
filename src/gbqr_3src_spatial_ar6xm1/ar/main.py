import datetime
from pathlib import Path

import click
from dateutil import relativedelta
from iddata.enums import Disease
from idmodels.config import (
    PoolingStrategy,
    PowerTransform,
    RunConfig,
    SARIXFourierModelConfig,
    SourceType,
)
from idmodels.sarix import SARIXFourierModel

# Production copy of src/AR6_fourierP_holiday_sl/main.py, with only the two variants this pipeline uses, no holdout
# guard on the reference date (that directory's LAST_REFERENCE_DATE), and output written to ../intermediate-output.
#
# AR6_fourierP_thetaP_cal_xm1 (src/AR6_pooled_holiday, variant fp_xm1) with an innovation sd that depends on the
# previous week's level. Everything else is as in fp_xm1: Fourier seasonality (K = 2, shared across locations) and
# holiday effects for the week before Christmas week and the Christmas and New Year's weeks, shared across locations.
# Variant slsp_nssp is slsp_shared fit to NSSP (% of ED visits for flu; target wk inc flu prop ed visits) instead of
# NHSN
HOLIDAYS_XM1 = ["christmas-1", "christmas", "new_year"]
CALENDAR_EFFECT_SD_PRIOR_SCALE = 0.25
CALENDAR_EFFECT_MU_PRIOR_SCALE = 0.5
FOURIER_K = 2
FOURIER_POOLING = PoolingStrategy.SHARED

# variant -> (model_name, main_source, calendar_holidays, calendar_pooling, sigma_level_pooling,
# innovation_df_pooling). Each location's innovation sd at week t is sigma * softplus(a + coef * x) / softplus(a), where
# x = y[t-1] - the location's mean of y, y = inc_trans_cs, coef has sarix's data-based default prior and a is a learned
# offset (see sarix's SARIX docs). Innovations are normal. The hub caps model_abbr at 30 characters, so the NSSP model
# name drops "_shared"
VARIANTS = {
    "slsp_shared": ("AR6_fP_tP_cal_xm1_slsp_shared", SourceType.NHSN, HOLIDAYS_XM1, PoolingStrategy.SHARED,
                    PoolingStrategy.SHARED, None),
    "slsp_nssp": ("AR6_fP_tP_cal_xm1_slsp_nssp", SourceType.NSSP, HOLIDAYS_XM1, PoolingStrategy.SHARED,
                  PoolingStrategy.SHARED, None),
}

OUTPUT_ROOT = Path(__file__).resolve().parents[1] / "intermediate-output" / "model-output"

STATES = ["US", "01", "02", "04", "05", "06", "08", "09", "10", "11", "12", "13", "15", "16", "17", "18", "19", "20",
          "21", "22", "23", "24", "25", "26", "27", "28", "29", "30", "31", "32", "33", "34", "35", "36", "37", "38",
          "39", "40", "41", "42", "44", "45", "46", "47", "48", "49", "50", "51", "53", "54", "55", "56", "72"]


def build_configs(variant: str, reference_date: datetime.date, short_run: bool = False,
                  output_root: Path = OUTPUT_ROOT) -> tuple[SARIXFourierModelConfig, RunConfig]:
    """Model and run configs for one variant and reference date."""
    if reference_date.weekday() != 5:
        raise ValueError(f"reference_date must be a Saturday, got {reference_date} ({reference_date:%A})")
    (model_name, main_source, calendar_holidays, calendar_pooling, sigma_level_pooling,
     innovation_df_pooling) = VARIANTS[variant]
    model_config = SARIXFourierModelConfig(
        model_name=model_name,
        main_source=main_source,
        fit_locations_separately=False,
        power_transform=PowerTransform.FOURTH_ROOT,
        p=6,
        P=0,
        d=0,
        D=0,
        season_period=1,
        theta_pooling=PoolingStrategy.SHARED,
        sigma_pooling=PoolingStrategy.NONE,
        x=[],
        num_warmup=2000,
        num_samples=2000,
        num_chains=1,
        fourier_K=FOURIER_K,
        fourier_pooling=FOURIER_POOLING,
        calendar_holidays=calendar_holidays,
        calendar_pooling=calendar_pooling,
        calendar_effect_sd_prior_scale=CALENDAR_EFFECT_SD_PRIOR_SCALE,
        calendar_effect_mu_prior_scale=CALENDAR_EFFECT_MU_PRIOR_SCALE,
        sigma_level=True,
        sigma_level_pooling=sigma_level_pooling,
        innovation_dist="normal" if innovation_df_pooling is None else "t",
        innovation_df_pooling=innovation_df_pooling)

    run_config = RunConfig(
        disease=Disease.FLU,
        ref_date=reference_date,
        output_root=output_root,
        artifact_store_root=None,
        max_horizon=4,
        states=STATES,
        hsas=[],
        q_levels=[0.01, 0.025, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30,
                  0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70,
                  0.75, 0.80, 0.85, 0.90, 0.95, 0.975, 0.99],
        q_labels=["0.01", "0.025", "0.05", "0.1", "0.15", "0.2",
                  "0.25", "0.3", "0.35", "0.4", "0.45", "0.5",
                  "0.55", "0.6", "0.65", "0.7", "0.75", "0.8",
                  "0.85", "0.9", "0.95", "0.975", "0.99"])

    if short_run:
        run_config.q_levels = [0.025, 0.1, 0.25, 0.5, 0.75, 0.9, 0.975]
        run_config.q_labels = ["0.025", "0.1", "0.25", "0.5", "0.75", "0.9", "0.975"]
        model_config.num_warmup = 200
        model_config.num_samples = 200

    return model_config, run_config


@click.command()
@click.option("--variant", type=click.Choice(list(VARIANTS)), required=True,
              help="Model variant: slsp_shared (NHSN) or slsp_nssp (NSSP) (see VARIANTS)")
@click.option("--today_date", type=click.DateTime(["%Y-%m-%d"]), required=True,
              help="Date to use as effective model run date (YYYY-MM-DD)")
@click.option("--short_run", is_flag=True, help="Run with reduced parameters for faster testing")
def main(variant: str, today_date: datetime.datetime, short_run: bool = False):
    """Generate flu hospitalization (NHSN) or ED-visit (NSSP) forecasts from AR(6) SARIX models with Fourier
    seasonality, holiday effects and a level-dependent innovation sd."""
    reference_date = today_date.date() + relativedelta.relativedelta(weekday=5)

    model_config, run_config = build_configs(variant, reference_date, short_run)
    model = SARIXFourierModel(model_config)
    model.run(run_config)
    if model.sarix_fit.num_divergences > 0:
        print(f"WARNING: {model.sarix_fit.num_divergences} divergent transitions "
              f"({model_config.model_name}, {reference_date})")


if __name__ == "__main__":
    main()
