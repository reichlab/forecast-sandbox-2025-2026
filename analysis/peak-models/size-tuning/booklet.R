# PDF booklet comparing the live peakGB size model (T0) with the median-start, lr 0.1 variant (Tmed_lr1) and the same
# with 20-week revisions (Tmed_lr1_rev20) in the NHSN real-time hindcasts, 2023/24-2025/26.
#
# One page per location (US first, then states by name): rows = seasons, columns = the three models, same y axis within a row.
# Each panel shows, for every reference date, the peak-size forecast as nested bars (1-99%, 2.5-97.5%, 25-75%) and
# the median (black tick), over the final NHSN weekly counts (grey line), on a log y axis. Dashed line = the true peak; dotted vertical line = the
# peak week. Forecasts whose 97.5% quantile is below the true peak are drawn in red. Panel subtitles give the
# location-season mean WIS, log-WIS and 95% coverage from scores-nhsn.csv.
#
# Usage (from this directory): Rscript booklet.R [model ...]   (default T0 Tmed_lr1 Tmed_lr1_rev20)
#   -> booklet-<model>-<model>-....pdf, one column per model, 5.5 in wide each

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
})

DESCRIPTIONS <- c(
  T0 = "live model to 2026-12-05: upper levels boost from their unconditional quantile, lr 0.05, 10-wk revisions",
  T0_rev20 = "live model from 2026-12-12: T0 with 20-wk revisions",
  Tmed_lr1 = "upper levels boost from the median, lr 0.1, 10-wk revisions",
  Tmed_lr1_rev20 = "upper levels boost from the median, lr 0.1, 20-wk revisions",
  T0_rev20_c5 = "T0_rev20 with revision ratios winsorized at 5x",
  Tmed_lr1_rev20_c5 = "Tmed_lr1_rev20 with revision ratios winsorized at 5x",
  T0_rev20_c5l25 = "T0_rev20, ratios winsorized at 5x (2.5x for releases with newest count >= 500)",
  Tmed_lr1_rev20_c5l25 = "Tmed_lr1_rev20, ratios winsorized at 5x (2.5x for releases with newest count >= 500)")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) args <- c("T0", "Tmed_lr1", "Tmed_lr1_rev20")
MODELS <- DESCRIPTIONS[args]
if (anyNA(MODELS)) stop("unknown model(s): ", paste(args[is.na(MODELS)], collapse = ", "))
PEAK <- ".."
ROOT <- "../../.."
BLUE <- "#2a78d6"
RED <- "#d03b2f"

theme_set(
  theme_minimal(base_size = 9) +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "#e4e2dc", linewidth = 0.3),
          plot.title = element_text(face = "bold", size = 9), plot.subtitle = element_text(size = 7.5, color = "#52514e"),
          plot.title.position = "plot", plot.background = element_rect(fill = "white", color = NA))
)

season_of <- function(d) {
  y <- as.integer(format(d, "%Y")) - (as.integer(format(d, "%m")) < 7)
  paste0(y, "/", substr(y + 1, 3, 4))
}

# ---- forecasts
fc <- bind_rows(lapply(names(MODELS), function(m) {
  files <- list.files(file.path(PEAK, "nhsn-hindcasts", paste0("UMass-peak_gbqr__", m)), "\\.csv$", full.names = TRUE)
  bind_rows(lapply(files, read_csv, col_types = cols(.default = col_character()))) |>
    filter(target == "peak inc flu hosp", output_type_id %in% c("0.01", "0.025", "0.25", "0.5", "0.75", "0.975", "0.99")) |>
    transmute(model = m, location, reference_date = as.Date(reference_date),
              q = paste0("q", output_type_id), value = as.numeric(value))
})) |>
  pivot_wider(names_from = q, values_from = value) |>
  mutate(season = season_of(reference_date))

# ---- truth
oracle <- read_csv(file.path(PEAK, "peak-oracle.csv"), col_types = cols(location = "c", peak_week = "D"))
fc <- fc |> inner_join(oracle |> select(season, location, peak_week, peak_count), by = c("season", "location")) |>
  mutate(miss = peak_count > q0.975)
weekly <- read_csv(file.path(ROOT, "target-data", "oracle-output.csv"), col_types = cols(.default = "c")) |>
  filter(target == "wk inc flu hosp") |>
  distinct(location, date = as.Date(target_end_date), value = as.numeric(oracle_value))
rng <- fc |> group_by(season) |> summarise(lo = min(reference_date) - 21, hi = as.Date(paste0(substr(season[1], 1, 4), "-06-30")) + 365)
weekly <- weekly |> mutate(season = season_of(date)) |> inner_join(rng, by = "season") |> filter(date >= lo, date <= hi)

# ---- scores
sc <- read_csv("scores-nhsn.csv", col_types = cols(location = "c")) |>
  filter(model %in% names(MODELS)) |>
  group_by(model, season, location) |>
  summarise(wis = mean(wis), wis_log = mean(wis_log), cov95 = mean(cov95), .groups = "drop")

locs <- read_csv(file.path(ROOT, "auxiliary-data", "locations.csv"), col_types = cols(.default = "c")) |>
  filter(location %in% fc$location) |>
  arrange(location != "US", location_name)

panel <- function(loc, s, m, ylim) {
  d <- fc |> filter(location == loc, season == s, model == m)
  w <- weekly |> filter(location == loc, season == s)
  k <- sc |> filter(location == loc, season == s, model == m)
  tr <- oracle |> filter(location == loc, season == s)
  col <- ifelse(d$miss, RED, BLUE)
  ggplot(d, aes(x = reference_date)) +
    geom_line(data = w, aes(date, value), color = "#9a9893", linewidth = 0.5) +
    geom_hline(yintercept = tr$peak_count, linetype = "dashed", linewidth = 0.3) +
    geom_vline(xintercept = tr$peak_week, linetype = "dotted", linewidth = 0.3) +
    geom_linerange(aes(ymin = q0.01, ymax = q0.99), color = col, alpha = 0.25, linewidth = 1.6) +
    geom_linerange(aes(ymin = q0.025, ymax = q0.975), color = col, alpha = 0.45, linewidth = 1.6) +
    geom_linerange(aes(ymin = q0.25, ymax = q0.75), color = col, alpha = 0.9, linewidth = 1.6) +
    geom_point(aes(y = q0.5), color = "black", shape = 95, size = 2.5) +
    scale_x_date(date_labels = "%b", date_breaks = "1 month") +
    scale_y_log10(labels = scales::label_comma(), breaks = scales::breaks_log(6)) +
    coord_cartesian(ylim = ylim) +
    labs(x = NULL, y = NULL, title = paste(s, "-", m),
         subtitle = if (nrow(k)) sprintf("WIS %.1f   log-WIS %.3f   95%% cov %.2f   (%d/%d misses above 97.5%%)",
                                         k$wis, k$wis_log, k$cov95, sum(d$miss), nrow(d)) else NULL)
}

out <- paste0("booklet-", paste(names(MODELS), collapse = "-"), ".pdf")
pdf(out, width = 5.5 * length(MODELS), height = 8.5)
# cover page with overall scores
cover <- sc |> group_by(model, season) |> summarise(wis = mean(wis), wis_log = mean(wis_log), cov95 = mean(cov95), .groups = "drop")
txt <- paste(
  paste("peakGB size:", paste(names(MODELS), collapse = " vs "), "- NHSN real-time hindcasts"),
  "",
  paste0(names(MODELS), " = ", MODELS, collapse = "\n"),
  "",
  "Bars per reference date: light 1-99%, mid 2.5-97.5%, dark 25-75%; white dot = median.",
  "Red = true peak above the 97.5% quantile. Dashed = true peak; dotted = peak week; grey line = final NHSN counts.",
  "Log y axis, the same for both models within a season (1% to 99% quantiles and the data). Counts of 0 are off the axis.",
  "",
  "Mean over reference dates and locations (states + US, all peak sizes):",
  paste(capture.output(print(as.data.frame(cover |> mutate(across(where(is.numeric), \(x) round(x, 3)))), row.names = FALSE)), collapse = "\n"),
  sep = "\n")
print(ggplot() + annotate("text", x = 0, y = 1, label = txt, hjust = 0, vjust = 1, family = "mono", size = 3.3) +
        xlim(0, 1) + ylim(0, 1) + theme_void())
for (i in seq_len(nrow(locs))) {
  loc <- locs$location[i]
  ps <- list()
  for (s in sort(unique(fc$season))) {
    v <- c(fc$q0.01[fc$location == loc & fc$season == s], fc$q0.99[fc$location == loc & fc$season == s],
           weekly$value[weekly$location == loc & weekly$season == s])
    v <- v[is.finite(v) & v > 0]
    ylim <- c(max(min(v), 1), max(v))
    for (m in names(MODELS)) ps[[length(ps) + 1]] <- panel(loc, s, m, ylim)
  }
  print(wrap_plots(ps, ncol = length(MODELS)) + plot_annotation(title = paste0(locs$location_name[i], " (", loc, ")"),
                                                    theme = theme(plot.title = element_text(face = "bold", size = 13))))
}
invisible(dev.off())
cat("wrote", out, "\n")
