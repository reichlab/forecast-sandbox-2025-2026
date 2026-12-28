# Scores of the nowcast comparison models (src/nowcast_models): GBQR and SARIX models run without a nowcast
# (_nc_none), with the newest NHSN week scaled by completeness (_nc_scale), and scaled then corrected by a factor for
# the location (_nc_state), for the 2025/26 reference dates (2025-11-22 to 2026-05-30).
#
# Run from the repository root:
#   Rscript analysis/nowcast-retro/score_nowcast_models.R
# Writes analysis/nowcast-retro/scores.parquet and analysis/nowcast-retro/nowcast-retro.pdf, and prints summaries.
#
# The models forecast horizons 0-3 (horizon 0 is the week ending on the reference date, one week after the newest
# week of data, which the nowcasts adjust). Scores are computed on counts (WIS) and on log(count + 1) (log WIS);
# relative WIS is the ratio of mean WIS of a variant to that of the same base model without a nowcast, over the same
# forecasts.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(arrow)
  library(ggplot2)
  library(hubData)
  library(hubEvals)
})
out_dir <- "analysis/nowcast-retro"
BASES <- c("gbqr_1src", "gbqr_4src", "AR6_pooled", "AR2")
VARIANTS <- c(nc_none = "no nowcast", nc_scale = "scale", nc_state = "scale x state")
MODELS <- paste0("UMass-", outer(BASES, names(VARIANTS), paste, sep = "_"))
REF_DATES <- c(as.Date("2025-11-22"), as.Date("2026-05-30"))

model_out <- connect_hub(".") |>
  filter(
    model_id %in% MODELS,
    target == "wk inc flu hosp",
    output_type == "quantile"
  ) |>
  collect() |>
  filter(
    as.Date(reference_date) >= REF_DATES[1],
    as.Date(reference_date) <= REF_DATES[2]
  )
oracle <- connect_target_oracle_output(".") |>
  filter(target == "wk inc flu hosp", output_type == "quantile" | is.na(output_type_id)) |>
  collect() |>
  select(-any_of("as_of"))
scores <- score_model_out(
  model_out,
  oracle,
  metrics = c("wis", "ae_median", "interval_coverage_50", "interval_coverage_95"),
  summarize = FALSE,
  transform = scoringutils::log_shift,
  transform_append = TRUE,
  offset = 1
) |>
  as_tibble() |>
  select(
    model_id, location, reference_date, horizon, target_end_date, scale,
    wis, ae_median, interval_coverage_50, interval_coverage_95
  ) |>
  mutate(
    across(c(reference_date, target_end_date), as.Date),
    model = sub("^UMass-", "", model_id),
    base = factor(sub("_nc_.*$", "", model), BASES),
    variant = factor(VARIANTS[sub("^.*_(nc_[a-z]+)$", "\\1", model)], VARIANTS),
    scale = ifelse(scale == "natural", "count", "log")
  )
write_parquet(scores, file.path(out_dir, "scores.parquet"))

# keep only forecasts that every variant of a base model has, so that the variants are compared on the same tasks
complete <- scores |>
  group_by(base, location, reference_date, horizon, scale) |>
  filter(n_distinct(variant) == length(VARIANTS)) |>
  ungroup()
n_dropped <- nrow(scores) - nrow(complete)
message(
  n_distinct(scores$model_id), " models, ", n_distinct(scores$reference_date), " reference dates; ",
  n_dropped, " score rows dropped for lack of a matching forecast from every variant"
)
print(
  scores |>
    filter(scale == "count") |>
    count(model, name = "forecasts") |>
    mutate(reference_dates = forecasts / (53 * 4)),
  n = Inf
)

summarise_scores <- function(d, ...) {
  d |>
    group_by(base, variant, ...) |>
    summarise(
      n = n(),
      wis = mean(wis),
      ae_median = mean(ae_median),
      cov50 = mean(interval_coverage_50),
      cov95 = mean(interval_coverage_95),
      .groups = "drop"
    ) |>
    group_by(base, ...) |>
    mutate(rel_wis = wis / wis[variant == "no nowcast"]) |>
    ungroup()
}
fmt <- function(d) mutate(d, across(where(is.double), \(x) round(x, 3)))

cat("\n== All horizons: mean scores by model (count scale) ==\n")
print(summarise_scores(filter(complete, scale == "count")) |> fmt(), n = Inf, width = Inf)
cat("\n== All horizons: mean log WIS by model ==\n")
print(
  summarise_scores(filter(complete, scale == "log")) |> select(base, variant, n, wis, rel_wis) |> fmt(),
  n = Inf, width = Inf
)
cat("\n== Relative WIS (count scale) by horizon: variant / no nowcast ==\n")
print(
  summarise_scores(filter(complete, scale == "count"), horizon) |>
    filter(variant != "no nowcast") |>
    select(base, variant, horizon, rel_wis) |>
    pivot_wider(names_from = horizon, names_prefix = "h", values_from = rel_wis) |>
    fmt(),
  n = Inf, width = Inf
)
cat("\n== Relative log WIS by horizon ==\n")
print(
  summarise_scores(filter(complete, scale == "log"), horizon) |>
    filter(variant != "no nowcast") |>
    select(base, variant, horizon, rel_wis) |>
    pivot_wider(names_from = horizon, names_prefix = "h", values_from = rel_wis) |>
    fmt(),
  n = Inf, width = Inf
)
# how consistent the difference is: share of reference dates on which the variant has the lower mean WIS
by_date <- summarise_scores(filter(complete, scale == "count"), reference_date)
cat("\n== Share of reference dates on which the variant beats no nowcast (count WIS, all horizons) ==\n")
print(
  by_date |>
    filter(variant != "no nowcast") |>
    group_by(base, variant) |>
    summarise(dates = n(), share_better = mean(rel_wis < 1), .groups = "drop") |>
    fmt(),
  width = Inf
)

## Figures -------------------------------------------------------------------------------------------------------------
theme_set(theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank()))
variant_colors <- c("no nowcast" = "grey45", "scale" = "#2a78d6", "scale x state" = "#d6452a")
pdf(file.path(out_dir, "nowcast-retro.pdf"), width = 11, height = 8.5)
rel_h <- bind_rows(
  summarise_scores(filter(complete, scale == "count"), horizon) |> mutate(scale = "WIS (counts)"),
  summarise_scores(filter(complete, scale == "log"), horizon) |> mutate(scale = "WIS of log(count + 1)")
)
print(
  ggplot(rel_h, aes(horizon, rel_wis, color = variant)) +
    geom_hline(yintercept = 1, color = "grey60") +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    facet_grid(scale ~ base) +
    scale_color_manual(values = variant_colors) +
    labs(
      x = "horizon (weeks after the reference date)",
      y = "relative WIS (vs the same model without a nowcast)",
      color = NULL,
      title = "Does nowcasting the newest NHSN week improve forecasts? 2025/26, 28 reference dates",
      subtitle = "Below 1: the nowcast variant scores better than the same model without a nowcast"
    ) +
    theme(legend.position = "top")
)
print(
  ggplot(
    filter(by_date, variant != "no nowcast"),
    aes(reference_date, rel_wis, color = variant)
  ) +
    geom_hline(yintercept = 1, color = "grey60") +
    geom_line(linewidth = 0.7) +
    geom_point(size = 1.5) +
    facet_wrap(~base, ncol = 2) +
    scale_y_log10() +
    scale_color_manual(values = variant_colors) +
    labs(
      x = "reference date",
      y = "relative WIS (log scale), all horizons and locations",
      color = NULL,
      title = "Relative WIS by reference date (counts)"
    ) +
    theme(legend.position = "top")
)
cov <- summarise_scores(filter(complete, scale == "count"), horizon) |>
  select(base, variant, horizon, `50%` = cov50, `95%` = cov95) |>
  pivot_longer(c(`50%`, `95%`), names_to = "interval", values_to = "coverage")
print(
  ggplot(cov, aes(horizon, coverage, color = variant)) +
    geom_hline(
      data = tibble(interval = c("50%", "95%"), nominal = c(0.5, 0.95)),
      aes(yintercept = nominal), color = "grey60", linetype = "22"
    ) +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2) +
    facet_grid(interval ~ base, scales = "free_y") +
    scale_color_manual(values = variant_colors) +
    labs(
      x = "horizon", y = "empirical coverage", color = NULL,
      title = "Prediction interval coverage (dashed: nominal)"
    ) +
    theme(legend.position = "top")
)
invisible(dev.off())
message("wrote ", file.path(out_dir, "nowcast-retro.pdf"))
