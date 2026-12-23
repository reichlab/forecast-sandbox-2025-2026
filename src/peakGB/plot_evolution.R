# PDF booklet of how the UMass-peakGB forecasts have evolved this season: one page per location, with every forecast
# made so far in the season of the latest one. Same two views as slides "US 2025/26: peak-week forecasts through the
# season" and "US: peak-size forecasts through the season" in analysis/peak-models/peak-models-slides.qmd:
#   left: peak-week pmf heat strip (one row per forecast date, black tick = forecast date) above the NHSN data so far and
#     earlier seasons (since 2022/23)
#   right: peak-size median, 50% and 95% intervals by forecast date, with the NHSN data so far on the same axes
#
# Usage (from this directory): Rscript plot_evolution.R [reference_date]
# Reads output/model-output/UMass-peakGB/*.csv for forecasts up to reference_date (default: the latest one) in that
# season and the latest NHSN snapshot on or before reference_date; writes
# output/plots/<reference_date>-UMass-peakGB-evolution.pdf.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})

MODEL <- "UMass-peakGB"
BLUE <- "#2a78d6"
INK <- "#0b0b0b"
INK2 <- "#52514e"

theme_set(
  theme_minimal(base_size = 11) +
    theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "#e4e2dc", linewidth = 0.3),
          plot.title = element_text(face = "bold", size = 12), plot.title.position = "plot",
          plot.background = element_rect(fill = "white", color = NA))
)

season_of <- function(date) {
  d <- as.Date(date)
  y <- as.integer(format(d, "%Y")) - (as.integer(format(d, "%m")) < 7)
  paste0(y, "/", substr(y + 1, 3, 4))
}

# earlier seasons shifted onto the calendar of `season_` (whole weeks), for context lines (same as in plot.R)
past_seasons <- function(weekly, season_) {
  y0 <- as.integer(substr(season_, 1, 4))
  weekly |> mutate(season = season_of(date)) |>
    filter(season < season_) |>
    mutate(date = date + round((y0 - as.integer(substr(season, 1, 4))) * 52.1775) * 7)
}

# ---------------------------------------------------------------------------------------------------------------
# data

fc_dir <- file.path("output/model-output", MODEL)
files <- list.files(fc_dir, pattern = paste0("^\\d{4}-\\d{2}-\\d{2}-", MODEL, "\\.csv$"))
all_refs <- as.Date(substr(files, 1, 10))
args <- commandArgs(trailingOnly = TRUE)
ref_date <- if (length(args) >= 1) as.Date(args[1]) else max(all_refs)
season <- season_of(ref_date)
refs <- sort(all_refs[all_refs <= ref_date & season_of(all_refs) == season])
if (!ref_date %in% refs) stop("no ", MODEL, " forecast for ", ref_date, " in ", fc_dir)

fc <- bind_rows(lapply(refs, function(r) {
  read_csv(file.path(fc_dir, paste0(r, "-", MODEL, ".csv")), col_types = cols(.default = col_character()))
})) |>
  mutate(reference_date = as.Date(reference_date), value = as.numeric(value))
pmf_all <- fc |> filter(target == "peak week inc flu hosp") |>
  transmute(location, reference_date, week = as.Date(output_type_id), value)
size_all <- fc |> filter(target == "peak inc flu hosp") |>
  mutate(tau = round(as.numeric(output_type_id), 3)) |>
  filter(tau %in% c(0.025, 0.25, 0.5, 0.75, 0.975)) |>
  select(location, reference_date, tau, value) |>
  pivot_wider(names_from = tau, values_from = value, names_prefix = "q")

# the latest NHSN snapshot on or before ref_date (the data the latest forecast used). List the previous year's snapshots
# too: for a reference date in the first days of January the latest release is from December.
s3_listing <- paste(vapply(as.integer(format(ref_date, "%Y")) - 1:0, function(year) {
  paste(readLines(paste0("https://infectious-disease-data.s3.amazonaws.com/?list-type=2&prefix=",
                         "data-raw/influenza-nhsn/nhsn-", year), warn = FALSE), collapse = "")
}, character(1)), collapse = "")
snapshot_dates <- as.Date(regmatches(s3_listing, gregexpr("(?<=nhsn-)\\d{4}-\\d{2}-\\d{2}(?=\\.csv)", s3_listing,
                                                          perl = TRUE))[[1]])
data_date <- max(snapshot_dates[snapshot_dates <= ref_date])

locations <- read_csv(
  "https://raw.githubusercontent.com/cdcepi/FluSight-forecast-hub/refs/heads/main/auxiliary-data/locations.csv",
  col_types = cols(.default = col_character())
)
nhsn_all <- read_csv(paste0("https://infectious-disease-data.s3.amazonaws.com/data-raw/influenza-nhsn/nhsn-", data_date,
                        ".csv"), show_col_types = FALSE) |>
  transmute(date = as.Date(`Week Ending Date`), abbreviation = `Geographic aggregation`,
            value = as.numeric(`Total Influenza Admissions`)) |>
  mutate(abbreviation = ifelse(abbreviation == "USA", "US", abbreviation)) |>
  inner_join(locations |> select(abbreviation, location), by = "abbreviation") |>
  filter(!is.na(value))
nhsn <- nhsn_all |> filter(season_of(date) == season)
nhsn_past <- past_seasons(nhsn_all, season) |> filter(season >= "2022/23")
loc_name <- setNames(locations$location_name, locations$location)
loc_name["US"] <- "United States"

# ---------------------------------------------------------------------------------------------------------------
# plots

window <- range(pmf_all$week)
xlim_pmf <- c(window[1] - 4 * 7, window[2] + 4)
xlim_size <- c(window[1] - 8 * 7, max(refs) + 7)
month_breaks <- function(lim) {
  b <- seq(as.Date(format(lim[1], "%Y-%m-01")), lim[2], by = "1 month")
  b[b >= lim[1] & b <= lim[2] - 10]
}
pmf_fill <- scale_fill_gradientn("P(peak in week)", colours = c("#f4f6f9", "#cde2fb", "#6da7ec", "#256abf", "#0d366b"),
                                 values = rescale(c(0, 0.05, 0.15, 0.35, 1)), limits = c(0, 1))

location_page <- function(loc) {
  d_pmf <- pmf_all |> filter(location == loc)
  d_size <- size_all |> filter(location == loc)
  d_obs <- nhsn |> filter(location == loc)
  d_past <- nhsn_past |> filter(location == loc, date >= xlim_pmf[1], date <= xlim_pmf[2])
  xs_pmf <- scale_x_date(NULL, limits = xlim_pmf, breaks = month_breaks, date_labels = "%b", expand = expansion(0))

  # left: peak-week pmf strip, rows = forecast dates, then the data so far (and earlier seasons, grey) on the same date axis
  strip <- ggplot(d_pmf, aes(week, reference_date, fill = value)) +
    geom_tile(height = 6.2, width = 6.2) +
    geom_point(aes(x = reference_date, y = reference_date), data = distinct(d_pmf, reference_date), shape = 124,
               size = 3, color = INK, inherit.aes = FALSE) +
    pmf_fill + xs_pmf +
    scale_y_date("Forecast date", breaks = refs, date_labels = "%b %d", expand = expansion(add = 4)) +
    labs(title = "Peak week") +
    theme(axis.text.x = element_blank(), panel.grid.major.y = element_blank(),
          legend.position = "right", legend.key.height = unit(1.2, "cm"))
  data_strip <- ggplot(d_obs |> filter(date >= xlim_pmf[1]), aes(date, value)) +
    geom_line(data = d_past, aes(group = season), color = "#c9ced6", linewidth = 0.5) +
    geom_line(color = INK, linewidth = 0.8) + geom_point(data = slice_max(d_obs, date, n = 1), color = INK, size = 1.8) +
    xs_pmf + scale_y_continuous("weekly\nadmissions", labels = label_comma(), n.breaks = 3, limits = c(0, NA)) +
    theme(axis.title.y = element_text(size = 9), axis.text.x = element_text(hjust = 0))
  left <- strip / data_strip + plot_layout(heights = c(3.2, 1))

  # right: peak-size intervals by forecast date, with the data so far
  size <- ggplot(d_size, aes(reference_date)) +
    geom_ribbon(aes(ymin = q0.025, ymax = q0.975), fill = BLUE, alpha = 0.2) +
    geom_ribbon(aes(ymin = q0.25, ymax = q0.75), fill = BLUE, alpha = 0.45) +
    geom_line(aes(y = q0.5), color = BLUE, linewidth = 1) +
    geom_point(aes(y = q0.5), color = BLUE, size = 1.8) +
    geom_line(data = d_obs |> filter(date >= xlim_size[1], value > 0), aes(date, value), color = INK,
              linewidth = 0.8) +
    scale_y_log10("Weekly admissions (log scale)", labels = label_comma()) +
    scale_x_date("Forecast date / week", limits = xlim_size, date_breaks = "1 month", date_labels = "%b",
                 expand = expansion(0)) +
    labs(title = "Peak size")

  (left | size) + plot_layout(widths = c(1.9, 1)) +
    plot_annotation(title = unname(ifelse(is.na(loc_name[loc]), loc, loc_name[loc])),
                    theme = theme(plot.title = element_text(face = "bold", size = 16)))
}

# US first, then alphabetical by name
locs <- unique(fc$location)
locs <- locs[order(locs != "US", loc_name[locs])]

out_pdf <- paste0("output/plots/", ref_date, "-", MODEL, "-evolution.pdf")
dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)
pdf(out_pdf, width = 13, height = 7)
cover <- ggplot() + theme_void() +
  annotate("text", x = 0, y = 1, hjust = 0, vjust = 1, size = 4.2, lineheight = 1.1, label = paste0(
    MODEL, ": how the ", season, " peak forecasts have evolved\n\n",
    length(refs), " forecasts, ", format(min(refs), "%b %d"), " to ", format(max(refs), "%b %d %Y"),
    "; one page per location (United States first, then alphabetical).\n\n",
    "Peak week (left): each row is one forecast date (black tick on the row); shading is the probability that each\n",
    "week of the FluSight window is the season's peak week. Below it: NHSN weekly admissions so far\n",
    "(black) and in earlier seasons since 2022/23, on this season's calendar (grey).\n\n",
    "Peak size (right): forecast peak weekly admissions by forecast date: median (line), 50% (dark) and 95% (light)\n",
    "intervals, on a log scale. Black: NHSN weekly admissions so far on the same axes.\n\n",
    "Data: NHSN release archived ", format(data_date, "%b %d %Y"),
    " (earlier forecasts used the data available on their own forecast dates).")) +
  xlim(0, 1) + ylim(0, 1)
print(cover)
for (loc in locs) print(location_page(loc))
invisible(dev.off())
cat("wrote", out_pdf, "\n")
