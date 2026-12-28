# Compare all FluSight peak forecasts (peak week pmf and peak size quantiles) for one reference date.
#
# Usage (from analysis/peak-models/):
#   Rscript R/flusight_peak_comparison.R <flusight hub path> <reference date> [output pdf]
#   Rscript R/flusight_peak_comparison.R ../../../FluSight-forecast-hub 2026-10-17
#
# Reads the hub's model output with hubData and the NHSN release of the Wednesday before the reference date from the
# Reich Lab snapshot archive. Writes one page per location (US first, then states alphabetically); also writes a PNG of the
# US page next to the PDF.

suppressPackageStartupMessages({
  library(hubData)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
hub_path <- if (length(args) >= 1) args[1] else "../../../FluSight-forecast-hub"
ref_date <- as.Date(if (length(args) >= 2) args[2] else Sys.Date() + (6 - as.POSIXlt(Sys.Date())$wday) %% 7)
out_pdf <- if (length(args) >= 3) args[3] else file.path("flusight-peak-comparison", paste0(ref_date, "-flusight-peak-forecasts.pdf"))
HIGHLIGHT <- c("UMass-peakGB" = "#eb6834", "FluSight-ensemble" = "#1baf7a")
INK <- "#1f1f1f"

theme_set(theme_minimal(base_size = 10) +
            theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 11),
                  plot.title.position = "plot", legend.position = "bottom",
                  plot.background = element_rect(fill = "white", color = NA)))

# ---- forecasts
fc <- connect_hub(hub_path) |>
  filter(reference_date == ref_date, target %in% c("peak week inc flu hosp", "peak inc flu hosp")) |>
  collect()
if (nrow(fc) == 0) stop("no peak forecasts for ", ref_date, " in ", hub_path)
pmf <- fc |> filter(target == "peak week inc flu hosp") |>
  transmute(model_id, location, week = as.Date(output_type_id), p = value)
size <- fc |> filter(target == "peak inc flu hosp") |>
  mutate(tau = round(as.numeric(output_type_id), 3)) |>
  filter(tau %in% c(0.025, 0.25, 0.5, 0.75, 0.975)) |>
  select(model_id, location, tau, value) |>
  pivot_wider(names_from = tau, values_from = value, names_prefix = "q")
quartile_weeks <- pmf |> group_by(model_id, location) |> arrange(week, .by_group = TRUE) |>
  mutate(cum = cumsum(p) / sum(p)) |>
  summarise(q25 = week[which(cum >= 0.25 - 1e-9)[1]], q50 = week[which(cum >= 0.5 - 1e-9)[1]],
            q75 = week[which(cum >= 0.75 - 1e-9)[1]], .groups = "drop")

# one model order for every location: ensembles first, then by the US median peak week
models <- sort(unique(fc$model_id))
us_order <- quartile_weeks |> filter(location == "US") |> arrange(q50, model_id) |> pull(model_id)
first <- intersect(c("FluSight-ensemble", "FluSight-lop_norm"), models)
model_levels <- rev(unique(c(first, us_order, models)))  # rev: first model at the top of each panel
label_color <- ifelse(model_levels %in% names(HIGHLIGHT), HIGHLIGHT[model_levels], INK)
label_face <- ifelse(model_levels %in% names(HIGHLIGHT), "bold", "plain")

# ---- data as published and earlier seasons
locations <- read_csv(file.path(hub_path, "auxiliary-data/locations.csv"), show_col_types = FALSE,
                      col_types = cols(.default = "c")) |> select(abbreviation, location, location_name)
data_date <- ref_date - 3
nhsn <- read_csv(paste0("https://infectious-disease-data.s3.amazonaws.com/data-raw/influenza-nhsn/nhsn-", data_date, ".csv"),
                 show_col_types = FALSE, col_types = cols(.default = "c")) |>
  transmute(abbreviation = ifelse(`Geographic aggregation` == "USA", "US", `Geographic aggregation`),
            date = as.Date(`Week Ending Date`), value = as.numeric(`Total Influenza Admissions`)) |>
  inner_join(select(locations, abbreviation, location), by = "abbreviation") |>
  filter(!is.na(value))
season_start <- as.Date(paste0(as.integer(format(ref_date, "%Y")) - (as.integer(format(ref_date, "%m")) < 8), "-08-01"))
xlim <- c(season_start, max(pmf$week) + 7)
current <- nhsn |> filter(date >= season_start)
past <- purrr::map_dfr(1:3, function(k) {
  nhsn |> filter(date >= season_start - 364 * k, date < season_start - 364 * (k - 1)) |>
    mutate(date = date + 364 * k, season = paste0(as.integer(format(season_start, "%Y")) - k, "/",
                                                    substr(as.integer(format(season_start, "%Y")) - k + 1, 3, 4)))
})
past_peaks <- past |> group_by(location, season) |> summarise(peak = max(value), .groups = "drop")

# ---- one location: data over peak-week heat strip (shared date axis), peak size intervals on the right
xs <- scale_x_date(NULL, limits = xlim, date_breaks = "1 month", date_labels = "%b", expand = expansion(0))
plot_location <- function(loc) {
  name <- locations$location_name[locations$location == loc]
  cur <- current |> filter(location == loc, value > 0)
  pst <- past |> filter(location == loc, value > 0)
  p_data <- ggplot() +
    geom_line(data = pst, aes(date, value, group = season), color = "#c9ced6", linewidth = 0.4) +
    geom_line(data = cur, aes(date, value), color = INK, linewidth = 0.9) +
    geom_point(data = slice_max(cur, date, n = 1), aes(date, value), color = INK, size = 1.6) +
    geom_vline(xintercept = ref_date, linetype = 3) + xs +
    scale_y_log10("admissions (log scale)", labels = comma) +
    labs(title = paste0(name, ": peak forecasts for reference date ", format(ref_date, "%b %d %Y"))) +
    theme(axis.text.x = element_blank())
  pm <- pmf |> filter(location == loc) |> mutate(model = factor(model_id, levels = model_levels))
  qw <- quartile_weeks |> filter(location == loc) |> mutate(model = factor(model_id, levels = model_levels)) |>
    pivot_longer(c(q25, q50, q75), names_to = "q", values_to = "week")
  p_week <- ggplot(pm, aes(week, model, fill = p)) +
    geom_tile(width = 6.5, height = 0.85) +
    geom_point(data = qw, aes(week, model, size = q == "q50"), inherit.aes = FALSE, color = INK) +
    geom_vline(xintercept = ref_date, linetype = 3) +
    scale_fill_gradient("P(peak week)", low = "#f4f6f9", high = "#0d366b", labels = percent, limits = c(0, NA)) +
    scale_size_manual(values = c(`TRUE` = 1.6, `FALSE` = 0.8), guide = "none") +
    scale_y_discrete(NULL, drop = FALSE) + xs +
    theme(axis.text.y = element_text(color = label_color, face = label_face, size = 8),
          panel.grid.major.y = element_blank(), legend.key.height = unit(0.3, "cm"), legend.key.width = unit(1.2, "cm"),
          legend.title.position = "top")
  sz <- size |> filter(location == loc) |> mutate(model = factor(model_id, levels = model_levels))
  cur_max <- max(cur$value, na.rm = TRUE)
  p_size <- ggplot(sz, aes(y = model)) +
    geom_vline(data = past_peaks |> filter(location == loc), aes(xintercept = peak), color = "#c9ced6") +
    geom_vline(xintercept = cur_max, linetype = 2, color = INK) +
    geom_linerange(aes(xmin = q0.025, xmax = q0.975), color = "#9ec5f4", linewidth = 1) +
    geom_linerange(aes(xmin = q0.25, xmax = q0.75), color = "#2a78d6", linewidth = 2.6) +
    geom_point(aes(x = q0.5), shape = "|", size = 3.5, color = INK) +
    scale_x_log10("peak weekly admissions (log scale)", labels = comma) +
    scale_y_discrete(NULL, drop = FALSE, labels = NULL) +
    theme(panel.grid.major.y = element_blank())
  design <- "AA#\nBBC"
  wrap_plots(A = p_data, B = p_week, C = p_size, design = design, heights = c(1, 3),
             widths = c(2.2, 1.2, 1.3))
}

note <- paste0("Forecasts submitted to the FluSight hub for ", format(ref_date, "%b %d %Y"), " (", length(models),
               " models). Top: NHSN data as published ", format(data_date, "%b %d %Y"),
               " (black) and the three previous seasons on this season's calendar (grey). ",
               "\nLeft: probability of each peak week; dots mark the weeks where the cumulative probability reaches 25%, 50% (large) and 75%. ",
               "Right: peak size median, 50% and 95% intervals; dashed: maximum so far, grey: previous seasons' peaks.")

dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
us <- plot_location("US") + plot_annotation(caption = note, theme = theme(plot.caption = element_text(hjust = 0, size = 8)))
ggsave(sub("\\.pdf$", "-US.png", out_pdf), us, width = 13, height = 8.5, dpi = 130, bg = "white")
states <- locations |> filter(location %in% unique(fc$location), location != "US") |> arrange(location_name) |> pull(location)
pdf(out_pdf, width = 13, height = 8.5)
print(us)
for (loc in states) {
  print(plot_location(loc) +
          plot_annotation(caption = note, theme = theme(plot.caption = element_text(hjust = 0, size = 8))))
}
invisible(dev.off())
cat("wrote", out_pdf, "and the US page as PNG;", length(models), "models,", length(states) + 1, "locations\n")
