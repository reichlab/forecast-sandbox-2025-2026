# One page per location: the last 6 months of weekly flu admissions in the latest preliminary (Wednesday) NHSN release,
# and the number of hospitals reporting flu admissions for each week. Run from the repository root:
#   Rscript analysis/data-revisions/plot_latest_nhsn.R
# Writes analysis/data-revisions/nhsn-latest-<release date>.pdf
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(scales)
})
theme_set(theme_minimal(base_size = 12) +
            theme(panel.grid.minor = element_blank(), plot.title.position = "plot",
                  plot.title = element_text(face = "bold")))

# CDC's preliminary NHSN Hospital Respiratory Data, the release FluSight uses
meta <- jsonlite::fromJSON("https://data.cdc.gov/api/views/mpgq-jmmr.json")
release <- as.Date(as.POSIXct(meta$rowsUpdatedAt, origin = "1970-01-01"))
start <- Sys.Date() - 183
url <- paste0("https://data.cdc.gov/resource/mpgq-jmmr.csv?$select=jurisdiction,weekendingdate,totalconfflunewadm,",
              "totalconfflunewadmhosprep,totalconfflunewadmperchosprep&$where=weekendingdate>='", start, "'&$limit=50000")
d <- readr::read_csv(URLencode(url), show_col_types = FALSE) |>
  transmute(abbreviation = ifelse(jurisdiction == "USA", "US", jurisdiction), date = as.Date(weekendingdate),
            admissions = totalconfflunewadm, hosp = totalconfflunewadmhosprep,
            pct = totalconfflunewadmperchosprep / 100,
            # the number of hospitals in the jurisdiction, implied by the count and percent reporting
            hosp_total = ifelse(pct > 0, hosp / pct, NA))
locations <- readr::read_csv("auxiliary-data/locations.csv", show_col_types = FALSE) |>
  select(abbreviation, location, location_name)
d <- inner_join(d, locations, by = "abbreviation")
# US first, then states alphabetically
loc_order <- c(d$location_name[d$abbreviation == "US"][1], sort(unique(d$location_name[d$abbreviation != "US"])))

plot_location <- function(name) {
  x <- d |> filter(location_name == name) |> arrange(date)
  last <- slice_tail(x, n = 1)
  xs <- scale_x_date(date_labels = "%b %d", date_breaks = "1 month", limits = range(d$date) + c(-3, 10))
  p1 <- ggplot(x, aes(date, admissions)) +
    geom_line(color = "#2a78d6", linewidth = 0.8) + geom_point(color = "#2a78d6", size = 1.8) +
    geom_text(data = last, aes(label = comma(admissions)), hjust = -0.3, size = 3.5) +
    scale_y_continuous(labels = comma, limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) + xs +
    labs(x = NULL, y = "flu admissions")
  p2 <- ggplot(x, aes(date)) +
    geom_line(aes(y = hosp_total), color = "grey60", linetype = "22") +
    geom_line(aes(y = hosp), color = "grey20", linewidth = 0.8) + geom_point(aes(y = hosp), color = "grey20", size = 1.8) +
    geom_text(data = last, aes(y = hosp, label = percent(pct, 1)), hjust = -0.3, size = 3.5) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) + xs +
    labs(x = "week ending", y = "hospitals reporting",
         caption = "solid: hospitals reporting flu admissions for the week (label: percent of the jurisdiction's hospitals, latest week)\ndashed: number of hospitals in the jurisdiction, implied by the count and percent reporting")
  p1 / p2 + plot_layout(heights = c(2, 1)) +
    plot_annotation(title = name,
                    subtitle = paste0("NHSN preliminary release of ", format(release, "%b %d %Y"),
                                      "; latest week ending ", format(last$date, "%b %d %Y")))
}

out <- file.path("analysis/data-revisions", paste0("nhsn-latest-", release, ".pdf"))
pdf(out, width = 11, height = 8.5)
for (name in loc_order) print(plot_location(name))
invisible(dev.off())
message("wrote ", out, " (", length(loc_order), " pages)")
