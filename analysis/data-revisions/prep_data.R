# Forecast scores for data-revisions-eda.qmd, cached in analysis/data-revisions/data/ (gitignored). The NHSN revision
# data come from build_revision_dataset.R. Run from the repository root, with SCORES_HUB_PATH pointing at a checkout of
# the sandbox's main branch (which has every model):
#   SCORES_HUB_PATH=<main checkout> Rscript analysis/data-revisions/prep_data.R
# Re-running only rebuilds what is missing; delete a cache file to rebuild it.
#
# - scores.parquet: WIS and log-WIS (log(x + 1) scale) of each forecast of the focal models, horizons 0-3.
# - quantiles.parquet: the 2.5, 25, 50, 75 and 97.5% quantiles of the same forecasts, for plotting.
suppressPackageStartupMessages({
  library(dplyr)
  library(arrow)
})
hub_path <- "."
out_dir <- "analysis/data-revisions/data"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

## Scores of the focal models -----------------------------------------------------------------------------------------
scores_path <- file.path(out_dir, "scores.parquet")
if (!file.exists(scores_path)) {
  suppressPackageStartupMessages({
    library(hubData)
    library(hubEvals)
  })
  MODELS <- c("UMass-gbqr_5src_nihflu_otid10", "UMass-gbqr_4src_spatial", "UMass-gbqr_3src_spatial", "UMass-gbqr_4src",
              "UMass-WISAR6_fourthroot_adaptive_t", "UMass-flusion", "FluSight-baseline")
  # the forecasts are read from a checkout of the sandbox's main branch (SCORES_HUB_PATH), which has every model
  scores_hub <- Sys.getenv("SCORES_HUB_PATH", hub_path)
  model_out <- connect_hub(scores_hub) |>
    filter(model_id %in% MODELS, target == "wk inc flu hosp", output_type == "quantile", horizon >= 0) |>
    collect()
  oracle <- connect_target_oracle_output(scores_hub) |>
    filter(target == "wk inc flu hosp", output_type == "quantile" | is.na(output_type_id)) |>
    collect() |> select(-any_of("as_of"))
  scores <- score_model_out(model_out, oracle, metrics = c("wis", "ae_median", "interval_coverage_95"),
                            summarize = FALSE, transform = scoringutils::log_shift, transform_append = TRUE, offset = 1)
  scores <- scores |> as_tibble() |>
    select(model_id, location, reference_date, horizon, target_end_date, scale, wis, ae_median, interval_coverage_95) |>
    mutate(across(c(reference_date, target_end_date), as.Date))
  write_parquet(scores, scores_path)
  model_out |> filter(output_type_id %in% c("0.025", "0.25", "0.5", "0.75", "0.975")) |>
    transmute(model_id, location, reference_date = as.Date(reference_date), horizon,
              target_end_date = as.Date(target_end_date), q = paste0("q", output_type_id), value) |>
    tidyr::pivot_wider(names_from = q, values_from = value) |>
    write_parquet(file.path(out_dir, "quantiles.parquet"))
  message(nrow(scores), " score rows for ", n_distinct(scores$model_id), " models")
}
