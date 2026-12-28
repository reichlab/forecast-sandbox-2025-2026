library(scoringutils)
library(data.table)

# Simulated quantile forecasts: 120,000 forecasts with 23 quantile levels each (same generator as the first example)
make_forecasts <- function(n_models = 20, n_locations = 50, n_dates = 30, n_horizons = 4) {
  set.seed(1)
  q <- c(0.01, 0.025, seq(0.05, 0.95, by = 0.05), 0.975, 0.99)
  units <- CJ(model = paste0("m", seq_len(n_models)), location = sprintf("%02d", seq_len(n_locations)),
              date = seq_len(n_dates), horizon = seq_len(n_horizons) - 1L)
  units[, `:=`(mu = exp(rnorm(.N, 4, 1)), observed = rpois(.N, 60))]
  dt <- units[, .(quantile_level = q), by = names(units)]
  dt[, predicted := pmax(0, qnorm(quantile_level, mu, mu / 3))][, mu := NULL]
  dt[]
}
fc <- as_forecast_quantile(make_forecasts())

# score() with the default metrics
metrics <- get_metrics(fc)
names(metrics)
system.time(scores <- score(fc, metrics))

# Before calling the metrics, score.forecast_quantile() collapses each forecast to one row with list columns,
# ordering within every group and building a string key of its quantile levels:
forecast_unit <- get_forecast_unit(fc)
system.time(
  as.data.table(fc)[, .(predicted = list(predicted[order(quantile_level)]), observed = unique(observed),
                        quantile_level = list(sort(quantile_level, na.last = TRUE)),
                        scoringutils_quantile_level = toString(sort(quantile_level, na.last = TRUE))),
                    by = forecast_unit]
)
# One sort and a reshape give the same observed vector and predicted matrix (one row per forecast) that the
# metrics receive (after checking that every forecast has the same quantile levels)
system.time({
  dt <- setorderv(as.data.table(fc), c(forecast_unit, "quantile_level"))
  quantile_level <- sort(unique(dt$quantile_level))
  stopifnot(dt[, .N, by = forecast_unit][, all(N == length(quantile_level))],
            all(dt$quantile_level == quantile_level))
  predicted <- matrix(dt$predicted, ncol = length(quantile_level), byrow = TRUE)
  observed <- dt$observed[seq(1, nrow(dt), by = length(quantile_level))]
})

# Time per metric: the four WIS components each call wis(), which reshapes into intervals with
# quantile_to_interval() (a dcast); each coverage level reshapes again; bias loops over forecasts with sapply()
sapply(metrics, function(f) system.time(f(observed, predicted, quantile_level))[["elapsed"]])

# Matrix versions. With weigh = TRUE (the default), WIS is the mean of the quantile scores, and its components
# can be read off the matched lower/upper quantile columns without building intervals.
wis_components <- function(observed, predicted, quantile_level) {
  lower <- which(quantile_level < 0.5)
  upper <- match(round(1 - quantile_level[lower], 10), round(quantile_level, 10))
  med <- predicted[, quantile_level == 0.5]
  alpha <- 2 * quantile_level[lower]
  denom <- length(lower) + 0.5                      # intervals have weight 1, the median 0.5
  list(
    wis = rowMeans(2 * sweep((observed <= predicted) * 1, 2, quantile_level) * (predicted - observed)),
    dispersion = drop((predicted[, upper] - predicted[, lower]) %*% (alpha / 2)) / denom,
    overprediction = (rowSums(pmax(predicted[, lower] - observed, 0)) + 0.5 * pmax(med - observed, 0)) / denom,
    underprediction = (rowSums(pmax(observed - predicted[, upper], 0)) + 0.5 * pmax(observed - med, 0)) / denom
  )
}
coverage_fast <- function(observed, predicted, quantile_level, interval_range) {
  l <- match(round((100 - interval_range) / 200, 10), round(quantile_level, 10))
  u <- match(round(1 - (100 - interval_range) / 200, 10), round(quantile_level, 10))
  observed >= predicted[, l] & observed <= predicted[, u]
}
system.time({
  fast <- wis_components(observed, predicted, quantile_level)
  fast$interval_coverage_50 <- coverage_fast(observed, predicted, quantile_level, 50)
  fast$interval_coverage_90 <- coverage_fast(observed, predicted, quantile_level, 90)
})

# Identical to scoringutils
ref <- setorderv(as.data.table(scores), forecast_unit)
sapply(names(fast), function(m) max(abs(ref[[m]] - fast[[m]])))
packageVersion("scoringutils")
