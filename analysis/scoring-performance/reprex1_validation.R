library(scoringutils)
library(data.table)

# Simulated quantile forecasts shaped like a forecast hub: 20 models x 50 locations x 30 dates x 4 horizons,
# 23 quantile levels each (120,000 forecasts, 2.76 million rows)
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
dt <- make_forecasts()
fc <- as_forecast_quantile(dt)

# One validation of this forecast object takes about 2 s
system.time(assert_forecast(fc))

# Count how often the full validation runs inside transform_forecasts() and score()
n_validations <- 0
trace("assert_forecast_generic", where = asNamespace("scoringutils"), print = FALSE,
      tracer = quote(n_validations <<- n_validations + 1))

system.time(fc_log <- transform_forecasts(fc, fun = log_shift, offset = 1, append = TRUE))
n_validations

n_validations <- 0
system.time(scores <- score(fc_log, get_metrics(fc_log, select = "wis")))
n_validations
untrace("assert_forecast_generic", where = asNamespace("scoringutils"))

# The validations come from `[.forecast`, which re-validates after any `[` call on a forecast object, including
# the `:=` updates that transform_forecasts() makes to columns
n_validations <- 0
trace("assert_forecast_generic", where = asNamespace("scoringutils"), print = FALSE,
      tracer = quote(n_validations <<- n_validations + 1))
fc2 <- copy(fc)
system.time(fc2[, predicted := predicted + 1])
n_validations
untrace("assert_forecast_generic", where = asNamespace("scoringutils"))

# The same transform done on a plain data.table and validated once gives an identical forecast object
system.time({
  natural <- copy(dt)[, scale := "natural"]
  logged <- copy(dt)[, `:=`(predicted = log_shift(predicted, offset = 1),
                            observed = log_shift(observed, offset = 1), scale = "log")]
  fc_log2 <- as_forecast_quantile(rbind(natural, logged))
})
all.equal(as.data.table(fc_log)[order(scale, model, location, date, horizon, quantile_level)],
          as.data.table(fc_log2)[order(scale, model, location, date, horizon, quantile_level)])
packageVersion("scoringutils")
