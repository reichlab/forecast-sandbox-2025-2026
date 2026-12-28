# Historical dataset of NHSN flu admission revisions and hospital reporting completeness, by location and week.
# Run from the repository root (needs DELPHI_EPIDATA_KEY in ~/.Renviron and epidatr >= 1.4.0):
#   Rscript analysis/data-revisions/build_revision_dataset.R
# Raw downloads are cached in analysis/data-revisions/data/raw/ (delete a file to refetch it).
#
# Source: the Delphi Epidata v5 API archive (epidatr::epidata_archive()), which records every change to a value with
# the date it was published, for both the preliminary Wednesday and the Friday NHSN releases, from 2024-11-19 on.
# Signals: confirmed_admissions_flu_ew (admissions), hosprep_confirmed_admissions_flu_ew (number of hospitals reporting
# flu admissions), hosprep_pct_confirmed_admissions_flu_ew (percent of the jurisdiction's hospitals reporting), and
# NSSP pct_ed_visits_influenza.
#
# Both outputs keep only in-season weeks: weeks ending October 1 through May 31 (FluSight's forecast season, plus
# October). The real-time baseline for hospitals reporting (hosp_typical) is computed before this filter, so early
# October weeks still have one.
#
# Outputs (analysis/data-revisions/data/):
#   revision_panel.parquet — one row per location x week x release, for lags 0-12:
#     location, abbreviation, week_end (Saturday ending the week), release_date, release_type ("wednesday": the
#     week's Wednesday release, or the nearest weekday's in holiday weeks, which FluSight uses; "friday": the last release of the week, Fri-Sun),
#     reference_date (Saturday ending the release's week, the hub's reference date), lag (weeks between week_end and
#     reference_date - 7; lag 0 = the most recent week in a Wednesday release), admissions, hosp_reporting,
#     pct_reporting (0-100), nssp_pct_ed (NSSP % ED visits for flu as of the release date).
#   revision_dataset.parquet — one row per location x week:
#     first-published (lag-0 Wednesday) values, the Friday values of the same week, lag-1 values, final values (the
#     latest release), and derived columns:
#       rev_pct          100 * (final / first - 1), on counts + 1 to keep zeros defined
#       rev_abs          final - first (admissions); no minimum size is applied, so filter on it as needed
#       rev_pct_friday   the same for the Friday release
#       hosp_typical     median hosp_reporting at lags 2-4 in the same Wednesday release (a real-time baseline)
#       completeness     hosp_reporting_first / hosp_typical
#       settled          TRUE if the week is at least 12 weeks older than the latest release (final is reliable)
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(arrow)
  library(epidatr)
})
stopifnot(packageVersion("epidatr") >= "1.4.0")
out_dir <- "analysis/data-revisions/data"
raw_dir <- file.path(out_dir, "raw")
dir.create(raw_dir, recursive = TRUE, showWarnings = FALSE)
MAX_LAG <- 12
SETTLED_WEEKS <- 12
in_season <- function(week_end) as.integer(format(week_end, "%m")) %in% c(10:12, 1:5)
locations <- readr::read_csv("auxiliary-data/locations.csv", show_col_types = FALSE) |>
  select(abbreviation, location, location_name)
saturday_of <- function(d) d + (6 - as.integer(format(d, "%w")))
cached <- function(path, expr) {
  if (file.exists(path)) return(read_parquet(path))
  x <- expr
  write_parquet(x, path)
  x
}

## Delphi v5 archive ------------------------------------------------------------------------------------------------
nhsn_signals <- c(admissions = "confirmed_admissions_flu_ew", hosp_reporting = "hosprep_confirmed_admissions_flu_ew",
                  pct_reporting = "hosprep_pct_confirmed_admissions_flu_ew")
nhsn_raw <- cached(file.path(raw_dir, "nhsn_v5_archive.parquet"), {
  bind_rows(epidata_archive("nhsn", unname(nhsn_signals), "state"),
            epidata_archive("nhsn", unname(nhsn_signals), "nation")) |>
    filter(fill_method == "source") |>
    transmute(signal, abbreviation = toupper(geo_value), week_end = as.Date(reference_time),
              report_date = as.Date(report_time), value)
})
nssp_raw <- cached(file.path(raw_dir, "nssp_v5_archive.parquet"), {
  bind_rows(epidata_archive("nssp", "pct_ed_visits_influenza", "state"),
            epidata_archive("nssp", "pct_ed_visits_influenza", "nation")) |>
    filter(fill_method == "source") |>
    transmute(abbreviation = toupper(geo_value), week_end = as.Date(reference_time),
              report_date = as.Date(report_time), value)
})
nhsn_raw <- nhsn_raw |>
  mutate(abbreviation = ifelse(abbreviation == "US", "US", abbreviation),
         var = names(nhsn_signals)[match(signal, nhsn_signals)])
# The percent reporting is stored sometimes as a fraction (0-1) and sometimes as a percent (0-100): new weeks were
# published as fractions until 2025-05 and as percents since, and older weeks kept their fraction values until they
# were republished (2026-01). Decide each value's scale from the hospital count published with it: the scale whose
# implied number of hospitals (count / percent) is closer to the location's usual total.
pct <- nhsn_raw |> filter(var == "pct_reporting") |> select(abbreviation, week_end, report_date, value)
hosp <- nhsn_raw |> filter(var == "hosp_reporting") |> select(abbreviation, week_end, hosp_date = report_date, hosp = value)
pct <- pct |> left_join(hosp, by = join_by(abbreviation, week_end, closest(report_date >= hosp_date)))
usual_total <- pct |> filter(value > 1.5, hosp > 0) |> group_by(abbreviation) |>
  summarise(total = median(100 * hosp / value))
pct <- pct |> left_join(usual_total, by = "abbreviation") |>
  mutate(as_fraction = 100 * hosp / (100 * value), as_percent = 100 * hosp / value,
         scale = case_when(value > 1.0001 ~ 1,
                           value == 0 | is.na(hosp) | hosp == 0 ~ 1,
                           abs(as_fraction - total) <= abs(as_percent - total) ~ 100,
                           TRUE ~ 1))
message(sum(pct$scale == 100), " of ", nrow(pct), " percent-reporting values were stored as fractions")
nhsn_raw <- nhsn_raw |>
  left_join(pct |> transmute(abbreviation, week_end, report_date, var = "pct_reporting", scale),
            by = c("abbreviation", "week_end", "report_date", "var")) |>
  mutate(value = value * coalesce(scale, 1)) |> select(-scale)

# releases: every distinct report date, grouped by epiweek (Sunday-Saturday). The Wednesday release is the week's
# Wednesday release if there is one, otherwise its Thursday (holiday weeks), Tuesday, Monday or Sunday release, in
# that order; some weeks also have an extra release on another weekday. The Friday release is the Friday release,
# otherwise the Saturday one. The archive records only changes, so a release that republished unchanged data does not
# appear: in the week of 2025-01-19 there was no Mon-Thu release with new data, and the week ending 2025-01-18 has no
# lag-0 Wednesday value (it was first published on Friday 2025-01-24).
classify_releases <- function(dates) {
  priority <- c(Wed = 1, Thu = 2, Tue = 3, Mon = 4, Sun = 5, Fri = 1, Sat = 2)
  tibble(release_date = sort(unique(dates))) |>
    mutate(reference_date = saturday_of(release_date), wday = format(release_date, "%a"),
           kind = ifelse(wday %in% c("Fri", "Sat"), "friday", "wednesday"), rank = priority[wday]) |>
    group_by(reference_date, kind) |>
    slice_min(rank, n = 1, with_ties = FALSE) |>
    ungroup() |> transmute(release_date, release_type = kind, reference_date)
}
nhsn_releases <- classify_releases(nhsn_raw$report_date)

# value of each signal as of each release: the latest change published on or before the release date
# (raw: abbreviation, var, week_end, report_date, value)
as_of <- function(raw, releases) {
  releases |> tidyr::crossing(lag = 0:MAX_LAG) |>
    mutate(week_end = reference_date - 7 - 7 * lag) |>
    tidyr::crossing(distinct(raw, abbreviation, var)) |>
    left_join(raw, by = join_by(abbreviation, var, week_end, closest(release_date >= report_date))) |>
    select(-report_date)
}
nhsn_panel <- as_of(bind_rows(nhsn_raw |> select(abbreviation, var, week_end, report_date, value),
                              nssp_raw |> mutate(var = "nssp_pct_ed")), nhsn_releases) |>
  pivot_wider(names_from = var, values_from = value) |>
  # a week is in the panel only if it had been published by that release
  filter(!is.na(admissions))
final_nhsn <- nhsn_raw |> group_by(abbreviation, var, week_end) |> slice_max(report_date, n = 1, with_ties = FALSE) |>
  ungroup() |> select(abbreviation, var, week_end, value) |> pivot_wider(names_from = var, values_from = value)
final_nssp <- nssp_raw |> group_by(abbreviation, week_end) |> slice_max(report_date, n = 1, with_ties = FALSE) |>
  ungroup() |> select(abbreviation, week_end, nssp_pct_ed = value)

## Combine -------------------------------------------------------------------------------------------------------------
panel <- nhsn_panel |>
  inner_join(locations, by = "abbreviation") |>
  select(location, abbreviation, week_end, release_date, release_type, reference_date, lag,
         admissions, hosp_reporting, pct_reporting, nssp_pct_ed) |>
  arrange(location, week_end, release_date)

finals <- final_nhsn |> left_join(final_nssp, by = c("abbreviation", "week_end")) |>
  rename_with(\(x) paste0(x, "_final"), c(admissions, hosp_reporting, pct_reporting, nssp_pct_ed))
pick <- function(type, l, suffix) {
  panel |> filter(release_type == type, lag == l) |>
    select(location, week_end, release_date, admissions, hosp_reporting, pct_reporting, nssp_pct_ed) |>
    rename_with(\(x) paste0(x, suffix), -c(location, week_end))
}
typical <- panel |> filter(release_type == "wednesday", lag %in% 2:4) |>
  group_by(location, reference_date) |>
  summarise(hosp_typical = median(hosp_reporting), pct_typical = median(pct_reporting), .groups = "drop") |>
  mutate(week_end = reference_date - 7) |> select(-reference_date)
latest_release <- max(panel$release_date)
dataset <- pick("wednesday", 0, "_first") |>
  left_join(pick("friday", 0, "_friday"), by = c("location", "week_end")) |>
  left_join(pick("wednesday", 1, "_lag1"), by = c("location", "week_end")) |>
  left_join(typical, by = c("location", "week_end")) |>
  left_join(finals |> inner_join(locations, by = "abbreviation") |> select(-abbreviation, -location_name),
            by = c("location", "week_end")) |>
  left_join(locations, by = "location") |>
  mutate(rev_pct = 100 * ((admissions_final + 1) / (admissions_first + 1) - 1),
         rev_pct_friday = 100 * ((admissions_final + 1) / (admissions_friday + 1) - 1),
         rev_abs = admissions_final - admissions_first,
         completeness = hosp_reporting_first / hosp_typical,
         settled = week_end <= latest_release - 7 * SETTLED_WEEKS) |>
  relocate(location, abbreviation, location_name, week_end) |>
  arrange(location, week_end) |>
  filter(in_season(week_end))
panel <- filter(panel, in_season(week_end))
write_parquet(panel, file.path(out_dir, "revision_panel.parquet"))
write_parquet(dataset, file.path(out_dir, "revision_dataset.parquet"))

## Summary -------------------------------------------------------------------------------------------------------------
message("panel: ", nrow(panel), " rows; dataset: ", nrow(dataset), " location-weeks")
print(dataset |>
        summarise(location_weeks = n(), locations = n_distinct(location), first_week = min(week_end),
                  last_week = max(week_end), settled = sum(settled), with_hosp = sum(!is.na(hosp_reporting_first)),
                  with_pct = sum(!is.na(pct_reporting_first)), with_nssp = sum(!is.na(nssp_pct_ed_first)),
                  rev_10pct = sum(settled & abs(rev_pct) >= 10, na.rm = TRUE),
                  rev_50pct = sum(settled & abs(rev_pct) >= 50, na.rm = TRUE)),
      width = Inf)
