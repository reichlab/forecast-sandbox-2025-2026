library(hubEvals)
library(dplyr)

model_out <- hubExamples::forecast_outputs |>
  filter(output_type == "quantile", target == "wk inc flu hosp")
oracle <- hubExamples::forecast_oracle_output
metrics <- c("wis", "ae_median", "interval_coverage_50", "interval_coverage_90")
disaggregate_by <- list(NULL, "location", "reference_date", "horizon", "target_end_date")

# What hubPredEvalsData does today: one full score_model_out() call per disaggregation (with "scale" in `by`, as
# hubPredEvalsData passes it, so relative skill is computed within each scale; see hubverse-org/hubEvals#162)
per_by <- lapply(disaggregate_by, function(by) {
  score_model_out(model_out, oracle, metrics = metrics, relative_metrics = c("wis", "ae_median"),
                  baseline = "Flusight-baseline", by = c("model_id", by, "scale"), include_count = TRUE,
                  transform = scoringutils::log_shift, transform_append = TRUE, offset = 1)
})

# Score once per eval set, then add relative skill and summarise per disaggregation. Relative skill is computed
# within each `by` grouping, so it is redone per disaggregation, but from per-forecast scores. Doing this today
# needs hubEvals internals (`:::`): the public surface is hubverse-org/hubEvals#143.
row_scores <- score_model_out(model_out, oracle, metrics = metrics, summarize = FALSE,
                              transform = scoringutils::log_shift, transform_append = TRUE, offset = 1)
once <- lapply(disaggregate_by, function(by) {
  summary_by <- c("model_id", by, "scale")
  counts <- count(row_scores, across(all_of(summary_by)), name = "count")
  scores <- hubEvals:::add_relative_skill_metrics(row_scores, c("wis", "ae_median"), summary_by,
                                                  "Flusight-baseline")
  scores <- scoringutils::summarize_scores(scores, by = summary_by)
  hubEvals:::left_join_scores(scores, counts, by = summary_by) |> tibble::as_tibble()
})

# Same results for every disaggregation
same <- mapply(function(a, b) {
  cols <- names(a)
  key <- intersect(c("model_id", "location", "reference_date", "horizon", "target_end_date", "scale"), cols)
  isTRUE(all.equal(arrange(as_tibble(a), across(all_of(key))), arrange(b[cols], across(all_of(key))),
                   check.attributes = FALSE))
}, per_by, once)
setNames(same, c("overall", unlist(disaggregate_by)))
packageVersion("hubEvals"); packageVersion("scoringutils")
