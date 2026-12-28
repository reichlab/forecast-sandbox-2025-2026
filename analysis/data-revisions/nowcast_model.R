# Exploratory nowcast of the settled NHSN flu admissions count for the latest week of a Wednesday release, from what
# was known at that release: the first-published count, hospitals reporting, the previous weeks' counts as of the
# release, and NSSP % ED visits for flu for the current and previous weeks.
#
# Methods compared:
#   no adjustment          the first-published count
#   scale by completeness  the first count divided by completeness (hospitals reporting / the usual number)
#   scale x NSSP class     the scaled count times a correction factor for its NSSP class (see below), estimated on the
#                          training weeks
#   scale x state          the scaled count times the state's correction factor (the state effect, below)
#   regression             linear regression of the log correction
#   xgboost                gradient boosted trees for the log correction
#   hybrid                 scale x state when completeness is at least HYBRID_THRESHOLD, otherwise xgboost
#   hybrid + regression    the hybrid, but using the regression instead of xgboost for "NSSP >> NHSN" weeks below
#                          the threshold
#
# NSSP class (known at the release): how much faster NSSP grew than the reported count from the previous week, in
# four classes cut at -20%, 0 and +20% (nssp_vs_adm, the log of NSSP's week-over-week ratio divided by the count's),
# plus "no NSSP" when NSSP was not yet published.
#
# State effect: scaling by completeness over-corrects in some states (the missing hospitals have few flu admissions,
# or never report) and under-corrects in others (hospitals that did report revise their counts upward). The effect is
# the state's mean log error of the scaled count, log((settled + 1) / (scaled + 1)), over its training weeks, shrunk
# toward 0 by n / (n + STATE_SHRINK). It is also a feature of the regression and xgboost; training rows get the
# leave-one-out value, so a model cannot learn a week's revision from the week itself. The models and hybrids are
# also run without it, to measure what it adds.
#
# In-sample exploration only: 2025/26 season (weeks ending 2025-10-04 to 2026-05-30, all settled), states plus DC and
# PR (not US), a random 3/4 of location-weeks for training and the rest for testing. Neighboring weeks of the same
# state land in both sets, so the test error is optimistic relative to a real-time evaluation; a state effect can
# also absorb some of that leak. The forward-in-time evaluation addresses both: each week is nowcast from models
# trained only on weeks at least FORWARD_GAP_WEEKS older. It still uses those weeks' settled values, which in real
# time would not all have settled yet.
#
# Needs build_revision_dataset.R to have been run (uses its dataset and raw archive caches). Run from the repo root:
#   Rscript analysis/data-revisions/nowcast_model.R
# Writes analysis/data-revisions/data/nowcast_features.parquet and analysis/data-revisions/nowcast-model.pdf.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(arrow)
  library(ggplot2)
  library(xgboost)
})
data_dir <- "analysis/data-revisions/data"
SEED <- 20251004
N_REPEATS <- 25 # extra random splits, to show how much the comparison depends on the split
HYBRID_THRESHOLD <- 0.9
NSSP_LEAD_CUT <- log(1.2) # NSSP growing 20% faster than the count
STATE_SHRINK <- 10 # a state effect from n training weeks is shrunk by n / (n + STATE_SHRINK)
FORWARD_GAP_WEEKS <- 4 # forward-in-time: train on weeks at least this much older than the nowcast week
FORWARD_MIN_WEEKS <- 8 # forward-in-time: start once this many weeks are available for training
METHODS <- c(
  "no adjustment",
  "scale by completeness",
  "scale x NSSP class",
  "scale x state",
  "regression",
  "xgboost",
  "hybrid",
  "hybrid + regression"
)

## Dataset -------------------------------------------------------------------------------------------------------------
# one row per location x week: the week's first (lag-0 Wednesday) release and its settled (final) value
ds <- read_parquet(file.path(data_dir, "revision_dataset.parquet")) |>
  filter(
    abbreviation != "US",
    week_end >= as.Date("2025-10-01"),
    week_end <= as.Date("2026-05-31"),
    settled,
    !is.na(admissions_first)
  )
pop <- readr::read_csv(
  "auxiliary-data/locations.csv",
  show_col_types = FALSE
) |>
  select(abbreviation, population)

# values of earlier weeks as they stood at the same release, from the raw archive (the revision panel keeps only
# in-season weeks, so it lacks the September lags of early-October releases)
nhsn_raw <- read_parquet(file.path(
  data_dir,
  "raw",
  "nhsn_v5_archive.parquet"
)) |>
  filter(
    signal %in%
      c("confirmed_admissions_flu_ew", "hosprep_confirmed_admissions_flu_ew")
  ) |>
  mutate(
    var = ifelse(signal == "confirmed_admissions_flu_ew", "adm", "hosp")
  ) |>
  select(-signal)
nssp_raw <- read_parquet(file.path(
  data_dir,
  "raw",
  "nssp_v5_archive.parquet"
)) |>
  mutate(var = "nssp")
raw <- bind_rows(nhsn_raw, nssp_raw)
as_of_lags <- ds |>
  select(
    abbreviation,
    week_end0 = week_end,
    release_date = release_date_first
  ) |>
  crossing(lag = 0:3, var = c("adm", "hosp", "nssp")) |>
  mutate(week_end = week_end0 - 7 * lag) |>
  left_join(
    raw,
    by = join_by(
      abbreviation,
      var,
      week_end,
      closest(release_date >= report_date)
    )
  ) |>
  # lag 0 NHSN values are already in the dataset
  filter(!(lag == 0 & var != "nssp")) |>
  transmute(
    abbreviation,
    week_end = week_end0,
    name = paste0(var, "_", lag),
    value
  ) |>
  pivot_wider()

l1p <- log1p
safe_log <- function(x, floor = 0.05) log(pmax(x, floor))
feat <- ds |>
  left_join(as_of_lags, by = c("abbreviation", "week_end")) |>
  left_join(pop, by = "abbreviation") |>
  transmute(
    abbreviation,
    week_end,
    admissions_first,
    admissions_final,
    rev_pct,
    adm_1,
    adm_2,
    adm_3,
    hosp_reporting_first,
    hosp_typical,
    completeness,
    pct_reporting_first,
    nssp_0,
    nssp_1,
    nssp_2,
    nssp_3,
    # target: log correction from the first-published to the settled count
    y = l1p(admissions_final) - l1p(admissions_first),
    # size
    log_rate = log1p(1e5 * admissions_first / population),
    log_first = l1p(admissions_first),
    # reporting
    log_completeness = safe_log(completeness),
    pct_reporting = pct_reporting_first / 100,
    log_hosp_typical = log(hosp_typical),
    log_completeness_1 = safe_log(hosp_1 / hosp_typical),
    # latest count against the previous weeks' counts as of the same release
    d_adm_1 = l1p(adm_1) - l1p(admissions_first),
    d_adm_2 = l1p(adm_2) - l1p(admissions_first),
    trend_prev = l1p(adm_1) - l1p(adm_2),
    # NSSP level and growth (NA when not yet published at the release)
    log_nssp = log(nssp_0 + 0.05),
    nssp_growth_0 = log(nssp_0 + 0.05) - log(nssp_1 + 0.05),
    nssp_growth_1 = log(nssp_1 + 0.05) - log(nssp_2 + 0.05),
    nssp_growth_2 = log(nssp_2 + 0.05) - log(nssp_3 + 0.05),
    # NSSP growth from 2 and 3 weeks before to the current week: steadier than week-over-week growth
    nssp_growth_02 = log(nssp_0 + 0.05) - log(nssp_2 + 0.05),
    nssp_growth_03 = log(nssp_0 + 0.05) - log(nssp_3 + 0.05),
    # NSSP growth minus the growth of the reported count (> 0: NSSP grew more than the count)
    nssp_vs_adm = nssp_growth_0 + d_adm_1,
    nssp_diff_class = cut(
      nssp_vs_adm,
      c(-Inf, -NSSP_LEAD_CUT, 0, NSSP_LEAD_CUT, Inf),
      right = FALSE,
      labels = c("NSSP << NHSN", "NSSP < NHSN", "NSSP > NHSN", "NSSP >> NHSN")
    ) |>
      forcats::fct_na_value_to_level("no NSSP"),
    rev_class = cut(
      abs(rev_pct),
      c(-Inf, 10, 50, Inf),
      right = FALSE,
      labels = c("< 10%", "10-50%", ">= 50%")
    )
  )
write_parquet(feat, file.path(data_dir, "nowcast_features.parquet"))

xgb_features <- c(
  "log_rate",
  "log_first",
  "log_completeness",
  "pct_reporting",
  "log_hosp_typical",
  "log_completeness_1",
  "d_adm_1",
  "d_adm_2",
  "trend_prev",
  "log_nssp",
  "nssp_growth_0",
  "nssp_growth_1",
  "nssp_growth_2",
  "nssp_growth_02",
  "nssp_growth_03",
  "nssp_vs_adm"
)
message(
  nrow(feat),
  " location-weeks, ",
  n_distinct(feat$abbreviation),
  " locations; missing values per feature:"
)
print(colSums(is.na(feat[xgb_features])))

## Models -------------------------------------------------------------------------------------------------------------
# The linear model needs complete rows: missing NSSP growth is set to 0 (no information) with an indicator, missing
# previous-week features likewise. nssp_lead_excess lets the NSSP effect bend upward where NSSP grew more than 20%
# faster than the count. Its interaction with the share of hospitals missing (1 - completeness, 0 when at least the
# usual number reported) lets that effect grow with the number of hospitals missing: NSSP running ahead of the count
# signals a revision mainly when hospitals are missing.
lm_frame <- function(d) {
  d |>
    mutate(
      nssp_missing = as.integer(is.na(nssp_growth_0)),
      nssp_lead_excess = pmax(nssp_vs_adm - NSSP_LEAD_CUT, 0),
      share_missing = coalesce(1 - pmin(completeness, 1), 0),
      across(
        c(
          nssp_growth_0,
          nssp_growth_1,
          nssp_growth_02,
          nssp_growth_03,
          nssp_vs_adm,
          nssp_lead_excess,
          d_adm_1,
          trend_prev,
          log_completeness_1
        ),
        \(x) coalesce(x, 0)
      )
    )
}
lm_formula <- y ~ log_completeness +
  I(log_completeness^2) +
  pct_reporting +
  log_completeness_1 +
  log_rate +
  d_adm_1 +
  trend_prev +
  nssp_growth_0 +
  nssp_growth_1 +
  nssp_growth_02 +
  nssp_growth_03 +
  nssp_vs_adm +
  nssp_lead_excess +
  nssp_lead_excess:share_missing +
  nssp_missing

fit_xgb <- function(train, features = xgb_features) {
  dtrain <- xgb.DMatrix(as.matrix(train[features]), label = train$y)
  params <- list(
    objective = "reg:squarederror",
    eta = 0.03,
    max_depth = 3,
    min_child_weight = 5,
    subsample = 0.8,
    colsample_bytree = 0.8,
    nthread = 4
  )
  cv <- xgb.cv(
    params,
    dtrain,
    nrounds = 2000,
    nfold = 5,
    early_stopping_rounds = 50,
    verbose = 0
  )
  best <- cv$early_stop$best_iteration
  if (is.null(best)) {
    best <- which.min(cv$evaluation_log$test_rmse_mean)
  }
  xgb.train(params, dtrain, nrounds = best, verbose = 0)
}

# the first count divided by completeness, capped at 20x so near-empty weeks do not explode
scale_up <- function(d) d$admissions_first / pmin(pmax(d$completeness, 0.05), 1)
# correction factor per NSSP class: the median of (settled + 1) / (scaled + 1) over the training weeks, as a log
fit_class_factors <- function(train) {
  train |>
    mutate(log_factor = l1p(admissions_final) - l1p(scale_up(train))) |>
    group_by(nssp_diff_class) |>
    summarise(n = n(), log_factor = median(log_factor), .groups = "drop")
}
# completeness is missing only if hospitals reporting is; such weeks get the model nowcast
use_scaling <- function(d) coalesce(d$completeness >= HYBRID_THRESHOLD, FALSE)

# the state effect (see the header) for the training rows (leave-one-out) and the test rows (all training weeks of
# the state; 0 for a state without training weeks)
scale_log_err <- function(d) l1p(d$admissions_final) - l1p(scale_up(d))
add_state_effect <- function(train, test) {
  train <- train |>
    mutate(.e = scale_log_err(train)) |>
    group_by(abbreviation) |>
    mutate(state_effect = (sum(.e) - .e) / (n() - 1 + STATE_SHRINK)) |>
    ungroup() |>
    select(-.e)
  effects <- train |>
    mutate(.e = scale_log_err(train)) |>
    group_by(abbreviation) |>
    summarise(state_effect = sum(.e) / (n() + STATE_SHRINK))
  test <- test |>
    select(-any_of("state_effect")) |>
    left_join(effects, by = "abbreviation") |>
    mutate(state_effect = coalesce(state_effect, 0))
  list(train = train, test = test)
}
lm_formula_state <- update(lm_formula, . ~ . + state_effect)
xgb_features_state <- c(xgb_features, "state_effect")

# predictions of the settled count for the test rows, from each method. state = FALSE leaves the state effect out of
# the regression and xgboost and makes the hybrids scale by completeness alone ("scale x state" is always included).
predict_all <- function(train, test, xgb_model = NULL, state = TRUE) {
  st <- add_state_effect(train, test)
  train <- st$train
  test <- st$test
  lm_fit <- lm(
    if (state) lm_formula_state else lm_formula,
    data = lm_frame(train)
  )
  features <- if (state) xgb_features_state else xgb_features
  if (is.null(xgb_model)) {
    xgb_model <- fit_xgb(train, features)
  }
  factors <- fit_class_factors(train)
  log_factor <- factors$log_factor[match(
    test$nssp_diff_class,
    factors$nssp_diff_class
  )]
  back <- function(y_hat) pmax(expm1(test$log_first + y_hat), 0)
  scaled <- scale_up(test)
  scaled_class <- pmax(expm1(l1p(scaled) + coalesce(log_factor, 0)), 0)
  scaled_state <- pmax(expm1(l1p(scaled) + test$state_effect), 0)
  hybrid_scaled <- if (state) scaled_state else scaled
  xgb <- back(predict(xgb_model, as.matrix(test[features])))
  reg <- back(predict(lm_fit, lm_frame(test)))
  test |>
    transmute(
      abbreviation,
      week_end,
      admissions_first,
      admissions_final,
      rev_class,
      completeness,
      nssp_diff_class,
      `no adjustment` = admissions_first,
      `scale by completeness` = scaled,
      `scale x NSSP class` = scaled_class,
      `scale x state` = scaled_state,
      regression = reg,
      xgboost = xgb,
      hybrid = ifelse(use_scaling(test), hybrid_scaled, xgb),
      `hybrid + regression` = case_when(
        use_scaling(test) ~ hybrid_scaled,
        test$nssp_diff_class == "NSSP >> NHSN" ~ reg,
        TRUE ~ xgb
      )
    ) |>
    pivot_longer(all_of(METHODS), names_to = "method", values_to = "pred") |>
    mutate(
      method = factor(method, METHODS),
      log_err = l1p(pred) - l1p(admissions_final)
    )
}
# errors are on the log(count + 1) scale; bias is the mean signed error (positive: over-prediction), and the shares of
# under- and over-predictions leave out exact predictions (e.g. no adjustment of a week that was not revised)
score <- function(p, ...) {
  p |>
    group_by(method, ...) |>
    summarise(
      n = n(),
      mean_abs_log_err = mean(abs(log_err)),
      bias_log = mean(log_err),
      pct_under = 100 * mean(pred < admissions_final),
      pct_over = 100 * mean(pred > admissions_final),
      within_10pct = mean(abs(log_err) < log(1.1)),
      mae_count = mean(abs(pred - admissions_final)),
      bias_count = mean(pred - admissions_final),
      .groups = "drop"
    )
}
print_score <- function(title, p, ...) {
  cat("\n== ", title, " ==\n", sep = "")
  print(score(p, ...) |> arrange(..., method), width = Inf, n = Inf)
}

## Main split ----------------------------------------------------------------------------------------------------------
set.seed(SEED)
train_idx <- sample(nrow(feat), round(0.75 * nrow(feat)))
train <- feat[train_idx, ]
test <- feat[-train_idx, ]
message(
  "train ",
  nrow(train),
  " / test ",
  nrow(test),
  " location-weeks; test revisions: ",
  paste(names(table(test$rev_class)), table(test$rev_class), collapse = ", ")
)
train <- add_state_effect(train, test)$train
xgb_model <- fit_xgb(train, xgb_features_state)
preds <- predict_all(train, test, xgb_model)

cat("\n== Linear regression of the log correction (train set) ==\n")
print(
  summary(lm(lm_formula_state, data = lm_frame(train)))$coefficients |> round(3)
)
cat(
  "\n== State effects: shrunk mean log error of the scaled count, as a factor (all weeks, largest first) ==\n"
)
state_effects <- feat |>
  mutate(.e = scale_log_err(feat)) |>
  group_by(abbreviation) |>
  summarise(
    n = n(),
    pct_scaled_up = round(100 * mean(coalesce(completeness < 1, FALSE))),
    factor = round(exp(sum(.e) / (n + STATE_SHRINK)), 3)
  ) |>
  arrange(desc(factor))
print(as.data.frame(state_effects))
cat("\n== NSSP class correction factors for the scaled count (train set) ==\n")
print(
  fit_class_factors(train) |>
    mutate(
      factor = round(exp(log_factor), 3),
      log_factor = round(log_factor, 3)
    )
)

print_score("Test set: all weeks", preds)
# completeness is known at the release: hospitals reporting the newest week / the usual number (hosp_typical, the
# median number reporting the 2-4 previous weeks in the same release)
pct_usual_bin <- function(x) {
  cut(
    100 * x,
    c(-Inf, 60, 80, 90, 100, Inf),
    right = FALSE,
    labels = c("< 60%", "60-80%", "80-90%", "90-100%", ">= 100%")
  )
}
print_score(
  "Test set: by hospitals reporting the newest week, as % of the usual number (known at the release)",
  preds |> mutate(pct_of_usual = pct_usual_bin(completeness)),
  pct_of_usual
)
print_score(
  "Test set: by NSSP class (known at the release)",
  preds,
  nssp_diff_class
)
# diagnostic only: the size of the actual revision is known only after the data settle
print_score(
  "Test set: by size of the actual revision (known only afterwards)",
  preds,
  rev_class
)

importance <- xgb.importance(xgb_features_state, model = xgb_model)
cat("\n== xgboost feature importance (gain) ==\n")
print(importance[, .(Feature, Gain = round(Gain, 3))])

## Repeated random splits --------------------------------------------------------------------------------------------
# the test set has few severe revisions, so repeat the split to see how stable the ranking is
# scores by group, for the tables and figures below
score_groups <- function(p) {
  bind_rows(
    score(p) |> mutate(group = "all weeks"),
    score(p, nssp_diff_class) |> mutate(group = as.character(nssp_diff_class)),
    score(p, rev_class) |> mutate(group = paste("revision", rev_class))
  ) |>
    select(-nssp_diff_class, -rev_class)
}
# each split is scored with and without the state effect (the methods it does not change score the same in both)
rep_scores_both <- bind_rows(lapply(seq_len(N_REPEATS), \(i) {
  set.seed(SEED + i)
  idx <- sample(nrow(feat), round(0.75 * nrow(feat)))
  bind_rows(
    score_groups(predict_all(feat[idx, ], feat[-idx, ])) |>
      mutate(state = TRUE),
    score_groups(predict_all(feat[idx, ], feat[-idx, ], state = FALSE)) |>
      mutate(state = FALSE)
  ) |>
    mutate(split = i)
}))
rep_scores <- filter(rep_scores_both, state) |> select(-state)
group_order <- c(
  "all weeks",
  levels(feat$nssp_diff_class),
  paste("revision", levels(feat$rev_class))
)
cat(
  "\n== ",
  N_REPEATS,
  " random splits: mean absolute log error, mean across splits ==\n",
  sep = ""
)
print(
  rep_scores |>
    group_by(group = factor(group, group_order), method) |>
    summarise(err = round(mean(mean_abs_log_err), 3), .groups = "drop") |>
    pivot_wider(names_from = group, values_from = err),
  width = Inf
)
cat(
  "\nbias and % under / over predicted, mean across splits, all test weeks:\n"
)
print(
  rep_scores |>
    filter(group == "all weeks") |>
    group_by(method) |>
    summarise(across(
      c(mean_abs_log_err, bias_log, pct_under, pct_over, bias_count),
      \(x) round(mean(x), 3)
    )),
  width = Inf
)
cat(
  "\nshare of splits in which the first method has the lower mean absolute log error:\n"
)
pairs <- list(
  c("xgboost", "regression"),
  c("hybrid", "xgboost"),
  c("scale x NSSP class", "scale by completeness"),
  c("scale x state", "scale by completeness"),
  c("hybrid + regression", "hybrid"),
  c("hybrid + regression", "xgboost")
)
wide_scores <- rep_scores |>
  select(split, group, method, mean_abs_log_err) |>
  pivot_wider(names_from = method, values_from = mean_abs_log_err)
print(
  bind_rows(lapply(pairs, \(pr) {
    wide_scores |>
      group_by(group = factor(group, group_order)) |>
      summarise(
        share = mean(.data[[pr[1]]] < .data[[pr[2]]]),
        .groups = "drop"
      ) |>
      mutate(comparison = paste(pr[1], "vs", pr[2]))
  })) |>
    pivot_wider(names_from = group, values_from = share),
  width = Inf
)

# what the state effect adds to the methods it changes
STATE_METHODS <- c("regression", "xgboost", "hybrid", "hybrid + regression")
cat(
  "\n== State effect: mean absolute log error without / with it, mean across splits ==\n"
)
print(
  rep_scores_both |>
    filter(method %in% STATE_METHODS) |>
    group_by(group = factor(group, group_order), method, state) |>
    summarise(err = mean(mean_abs_log_err), .groups = "drop") |>
    pivot_wider(names_from = state, values_from = err) |>
    transmute(group, method, cell = sprintf("%.3f / %.3f", `FALSE`, `TRUE`)) |>
    pivot_wider(names_from = group, values_from = cell),
  width = Inf
)
cat("\nshare of splits in which the state effect lowers the error:\n")
print(
  rep_scores_both |>
    filter(method %in% STATE_METHODS) |>
    select(split, group, method, state, mean_abs_log_err) |>
    pivot_wider(names_from = state, values_from = mean_abs_log_err) |>
    group_by(group = factor(group, group_order), method) |>
    summarise(share = mean(`TRUE` < `FALSE`), .groups = "drop") |>
    pivot_wider(names_from = group, values_from = share),
  width = Inf
)

## Forward in time ----------------------------------------------------------------------------------------------------
# each week is nowcast by models trained on all weeks at least FORWARD_GAP_WEEKS older (so state effects come only
# from the state's past), starting once FORWARD_MIN_WEEKS weeks are available for training
weeks <- sort(unique(feat$week_end))
forward_weeks <- weeks[
  weeks >= weeks[FORWARD_MIN_WEEKS] + 7 * FORWARD_GAP_WEEKS
]
forward_preds <- bind_rows(lapply(forward_weeks, \(w) {
  set.seed(SEED)
  train_w <- filter(feat, week_end <= w - 7 * FORWARD_GAP_WEEKS)
  test_w <- filter(feat, week_end == w)
  bind_rows(
    predict_all(train_w, test_w) |> mutate(state = TRUE),
    predict_all(train_w, test_w, state = FALSE) |> mutate(state = FALSE)
  )
}))
forward_scores <- bind_rows(
  score_groups(filter(forward_preds, state)) |> mutate(state = TRUE),
  score_groups(filter(forward_preds, !state)) |> mutate(state = FALSE)
)
cat(
  "\n== Forward in time: ",
  length(forward_weeks),
  " weeks (",
  format(min(forward_weeks)),
  " to ",
  format(max(forward_weeks)),
  "), ",
  sum(forward_preds$state & forward_preds$method == METHODS[1]),
  " location-weeks; mean absolute log error (without the state effect / with it) ==\n",
  sep = ""
)
print(
  forward_scores |>
    group_by(group = factor(group, group_order), method) |>
    summarise(
      cell = if (n_distinct(round(mean_abs_log_err, 6)) == 1) {
        sprintf("%.3f", mean_abs_log_err[1])
      } else {
        sprintf(
          "%.3f / %.3f",
          mean_abs_log_err[!state],
          mean_abs_log_err[state]
        )
      },
      .groups = "drop"
    ) |>
    pivot_wider(names_from = group, values_from = cell),
  width = Inf
)
cat(
  "\nbias and % under / over predicted, forward in time, with the state effect, all weeks:\n"
)
print(
  forward_scores |>
    filter(state, group == "all weeks") |>
    select(
      method,
      n,
      mean_abs_log_err,
      bias_log,
      pct_under,
      pct_over,
      bias_count
    ) |>
    mutate(across(where(is.double), \(x) round(x, 3))),
  width = Inf
)

## Figures -------------------------------------------------------------------------------------------------------------
theme_set(
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank())
)
rev_colors <- c("< 10%" = "grey60", "10-50%" = "#2a78d6", ">= 50%" = "#d6452a")
pdf("analysis/data-revisions/nowcast-model.pdf", width = 11, height = 8.5)
print(
  ggplot(preds, aes(admissions_final + 1, pred + 1, color = rev_class)) +
    geom_abline(color = "grey50", linetype = "22") +
    geom_point(alpha = 0.7, size = 1.6) +
    scale_x_log10() +
    scale_y_log10() +
    facet_wrap(~method) +
    scale_color_manual(values = rev_colors) +
    labs(
      x = "settled count + 1",
      y = "predicted count + 1",
      color = "actual revision",
      title = "Nowcasts of the settled count, test set (2025/26, random 1/4 of location-weeks)"
    )
)
print(
  ggplot(feat, aes(completeness, exp(y), color = rev_class)) +
    geom_hline(yintercept = 1, color = "grey50") +
    geom_function(fun = \(x) 1 / x, color = "grey30", linetype = "22") +
    geom_point(alpha = 0.6, size = 1.4) +
    scale_y_log10() +
    coord_cartesian(xlim = c(0, 1.15)) +
    scale_color_manual(values = rev_colors) +
    labs(
      x = "completeness (hospitals reporting / typical)",
      y = "(settled + 1) / (first + 1)",
      color = "actual revision",
      title = "Revision against completeness, 2025/26",
      subtitle = "dashed: 1 / completeness (the naive scaling)"
    )
)
print(
  ggplot(importance, aes(Gain, reorder(Feature, Gain))) +
    geom_col(fill = "#2a78d6", width = 0.6) +
    labs(x = "gain", y = NULL, title = "xgboost feature importance")
)

# how hybrid + regression picks a method for each week, from what is known at the release
method_colors <- c(
  "scale up" = "grey85",
  "regression" = "#f3c9a3",
  "xgboost" = "#c6d9f1"
)
regions <- tibble(
  method = c("scale up", "regression", "xgboost"),
  xmin = c(100 * HYBRID_THRESHOLD, -Inf, -Inf),
  xmax = c(Inf, 100 * HYBRID_THRESHOLD, 100 * HYBRID_THRESHOLD),
  ymin = c(0.01, exp(NSSP_LEAD_CUT), 0.01),
  ymax = c(Inf, Inf, exp(NSSP_LEAD_CUT))
)
pct_label <- function(x) {
  paste0(ifelse(x >= 1, "+", ""), round(100 * (x - 1)), "%")
}
lead_breaks <- c(0.5, 0.7, 0.85, 1, 1.2, 1.5, 2, 3, 4)
print(
  ggplot() +
    geom_rect(
      data = regions,
      aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = method),
      alpha = 0.8
    ) +
    geom_point(
      data = filter(feat, !is.na(nssp_vs_adm)),
      aes(100 * completeness, exp(nssp_vs_adm), color = rev_class),
      alpha = 0.6,
      size = 1.3
    ) +
    geom_vline(xintercept = 100 * HYBRID_THRESHOLD, color = "grey40") +
    geom_hline(
      yintercept = exp(NSSP_LEAD_CUT),
      color = "grey40",
      linetype = "22"
    ) +
    scale_y_log10(breaks = lead_breaks, labels = pct_label) +
    scale_fill_manual(values = method_colors) +
    scale_color_manual(values = rev_colors) +
    coord_cartesian(xlim = c(40, 115), ylim = c(0.3, 5)) +
    labs(
      x = "hospitals reporting the newest week, % of the usual number",
      y = "NSSP lead: how much faster NSSP grew than the reported count",
      fill = "hybrid + regression uses",
      color = "actual revision",
      title = "How hybrid + regression picks a nowcast for each week (2025/26, all location-weeks with NSSP)",
      subtitle = paste0(
        "At least ",
        100 * HYBRID_THRESHOLD,
        "% of hospitals reporting: scale up the count. ",
        "Otherwise: regression if NSSP grew 20% or more faster than the count, else xgboost."
      )
    )
)

# what the regression learned: the correction factors implied by its completeness and NSSP lead terms, other features
# held fixed (main training split)
lm_main <- lm(lm_formula, data = lm_frame(train))
co <- coef(lm_main)
# the regression's predicted correction for each test week, against completeness, with the actual corrections and
# the simple scale-up for comparison
reg_test <- preds |>
  filter(method %in% c("regression", "no adjustment")) |>
  select(
    abbreviation,
    week_end,
    method,
    pred,
    admissions_first,
    admissions_final,
    completeness,
    rev_class
  ) |>
  pivot_wider(names_from = method, values_from = pred) |>
  mutate(
    actual = (admissions_final + 1) / (admissions_first + 1),
    predicted = (regression + 1) / (admissions_first + 1)
  )
print(
  ggplot(reg_test, aes(100 * completeness)) +
    geom_hline(yintercept = 1, color = "grey60") +
    geom_point(aes(y = actual, color = rev_class), alpha = 0.5, size = 1.3) +
    geom_point(aes(y = predicted), shape = 4, size = 1.4, color = "black") +
    geom_function(
      fun = \(x) 100 / x,
      xlim = c(40, 100),
      color = "grey30",
      linetype = "22"
    ) +
    scale_y_log10() +
    scale_color_manual(values = rev_colors) +
    coord_cartesian(xlim = c(40, 115), ylim = c(0.7, 4)) +
    labs(
      x = "hospitals reporting the newest week, % of the usual number",
      y = "correction factor: (settled + 1) / (first + 1)",
      color = "actual correction,\nby revision",
      title = "Regression nowcasts of the correction factor, test set",
      subtitle = "Points: actual correction; x: regression prediction; dashed: 1 / completeness (the simple scale-up)"
    )
)
lead_effect <- crossing(
  nssp_vs_adm = seq(log(0.7), log(3), length.out = 200),
  share_missing = c(0, 0.1, 0.2, 0.3)
) |>
  mutate(
    excess = pmax(nssp_vs_adm - NSSP_LEAD_CUT, 0),
    factor = exp(
      co["nssp_vs_adm"] *
        nssp_vs_adm +
        co["nssp_lead_excess"] * excess +
        co["nssp_lead_excess:share_missing"] * excess * share_missing
    ),
    share_missing = factor(paste0(
      100 * share_missing,
      "% of hospitals missing"
    ))
  )
print(
  ggplot(lead_effect, aes(exp(nssp_vs_adm), factor, color = share_missing)) +
    geom_hline(yintercept = 1, color = "grey60") +
    geom_vline(
      xintercept = exp(NSSP_LEAD_CUT),
      color = "grey40",
      linetype = "22"
    ) +
    geom_line(linewidth = 1) +
    scale_x_log10(breaks = lead_breaks, labels = pct_label) +
    scale_color_manual(values = c("grey50", "#9ecae1", "#4292c6", "#08519c")) +
    labs(
      x = "NSSP lead: how much faster NSSP grew than the reported count",
      y = "correction factor (relative to no NSSP lead)",
      color = NULL,
      title = "Regression: NSSP running ahead of the count signals a larger revision when more hospitals are missing",
      subtitle = paste0(
        "From the NSSP lead terms only, other features held fixed. Below a 20% lead (dashed) the effect is small and the\n",
        "same for all; above it, it grows with the share of hospitals missing."
      )
    )
)
coefs <- summary(lm_main)$coefficients |>
  as_tibble(rownames = "term") |>
  filter(term != "(Intercept)") |>
  transmute(
    term,
    estimate = Estimate,
    lo = Estimate - 1.96 * `Std. Error`,
    hi = Estimate + 1.96 * `Std. Error`
  )
print(
  ggplot(coefs, aes(estimate, reorder(term, estimate))) +
    geom_vline(xintercept = 0, color = "grey60") +
    geom_errorbar(
      aes(xmin = lo, xmax = hi),
      width = 0,
      orientation = "y",
      color = "grey40"
    ) +
    geom_point(size = 2, color = "#d6452a") +
    labs(
      x = "coefficient (change in the log correction per unit of the feature), with 95% interval",
      y = NULL,
      title = "Regression of the log correction: coefficients (main training split)"
    )
)

# results across the repeated splits: mean absolute log error of each method, mean and range across splits
split_summary <- rep_scores |>
  group_by(group = factor(group, group_order), method) |>
  summarise(
    mean = mean(mean_abs_log_err),
    min = min(mean_abs_log_err),
    max = max(mean_abs_log_err),
    .groups = "drop"
  ) |>
  mutate(highlight = method == "hybrid + regression")
# panel titles with the number of location-weeks in each group (all 2025/26 weeks; each test set has about a quarter)
group_n <- c(
  "all weeks" = nrow(feat),
  table(feat$nssp_diff_class),
  setNames(
    as.vector(table(feat$rev_class)),
    paste("revision", levels(feat$rev_class))
  )
)
group_labels <- setNames(
  paste0(
    names(group_n),
    " (n = ",
    trimws(format(group_n, big.mark = ",")),
    ")"
  ),
  names(group_n)
)
print(
  ggplot(split_summary, aes(mean, method, color = highlight)) +
    geom_errorbar(aes(xmin = min, xmax = max), width = 0, orientation = "y") +
    geom_point(size = 2) +
    facet_wrap(
      ~group,
      scales = "free_x",
      ncol = 3,
      labeller = as_labeller(group_labels)
    ) +
    scale_y_discrete(limits = rev(METHODS)) +
    scale_color_manual(
      values = c(`TRUE` = "#d6452a", `FALSE` = "grey40"),
      guide = "none"
    ) +
    labs(
      x = "mean absolute error of log(count + 1)",
      y = NULL,
      title = paste0(
        "Nowcast error across ",
        N_REPEATS,
        " random splits: mean (point) and range (bar)"
      ),
      subtitle = paste(
        "n: location-weeks in 2025/26; each test set has about a quarter of them.",
        "NSSP classes are known at the release; revision classes only afterwards. x axes differ between panels.",
        sep = "\n"
      )
    )
)

# state effects from all weeks: the shrunk factor used by "scale x state", and a 95% interval for the unshrunk mean
state_plot <- feat |>
  mutate(.e = scale_log_err(feat)) |>
  group_by(abbreviation) |>
  summarise(
    n = n(),
    factor = exp(sum(.e) / (n + STATE_SHRINK)),
    lo = exp(mean(.e) - 1.96 * sd(.e) / sqrt(n)),
    hi = exp(mean(.e) + 1.96 * sd(.e) / sqrt(n))
  )
print(
  ggplot(state_plot, aes(factor, reorder(abbreviation, factor))) +
    geom_vline(xintercept = 1, color = "grey60") +
    geom_errorbar(
      aes(xmin = lo, xmax = hi),
      width = 0,
      orientation = "y",
      color = "grey60"
    ) +
    geom_point(size = 2, color = "#2a78d6") +
    scale_x_log10(labels = pct_label) +
    labs(
      x = "state effect: change to the scaled count (settled vs scaled by completeness)",
      y = NULL,
      title = "Scaling by completeness over-corrects in some states and under-corrects in others (2025/26)",
      subtitle = paste0(
        "Point: the state's mean log error of the scaled count, shrunk by n / (n + ",
        STATE_SHRINK,
        "), as used by scale x state. Bar: 95% interval of the unshrunk mean."
      )
    ) +
    theme(axis.text.y = element_text(size = 7))
)

# all-weeks error under the two evaluations, with and without the state effect
eval_compare <- bind_rows(
  rep_scores_both |>
    filter(group == "all weeks") |>
    group_by(method, state) |>
    summarise(err = mean(mean_abs_log_err), .groups = "drop") |>
    mutate(evaluation = paste(N_REPEATS, "random splits (mean)")),
  forward_scores |>
    filter(group == "all weeks") |>
    transmute(method, state, err = mean_abs_log_err) |>
    mutate(
      evaluation = paste0(
        "forward in time (",
        length(forward_weeks),
        " weeks from ",
        format(min(forward_weeks)),
        ")"
      )
    )
) |>
  # methods that the state effect does not change score the same with and without it
  filter(state | method %in% STATE_METHODS) |>
  mutate(
    state = ifelse(
      method == "scale x state" | (state & method %in% STATE_METHODS),
      "with state effect",
      "without"
    ),
    method = factor(method, METHODS)
  )
print(
  ggplot(eval_compare, aes(err, method)) +
    geom_line(aes(group = method), color = "grey70") +
    geom_point(aes(color = state), size = 2.4) +
    facet_wrap(~evaluation) +
    scale_y_discrete(limits = rev(METHODS)) +
    scale_color_manual(
      values = c("with state effect" = "#d6452a", without = "grey40")
    ) +
    labs(
      x = "mean absolute error of log(count + 1), all weeks",
      y = NULL,
      color = NULL,
      title = "Random splits flatter the models; the state effect helps in both evaluations",
      subtitle = paste0(
        "Forward in time: each week nowcast by models trained on weeks at least ",
        FORWARD_GAP_WEEKS,
        " weeks older.\n",
        "The two evaluations cover different weeks, so compare methods within a panel, not across panels.\n",
        "Scale x state always uses the state effect; with it, the hybrids use scale x state for the weeks they scale."
      )
    ) +
    theme(legend.position = "top")
)
invisible(dev.off())
message("wrote analysis/data-revisions/nowcast-model.pdf")
