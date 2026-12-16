# Make the UMass-flusion submission file from this pipeline's combined output, dropping chosen location/signal pairs
# (for example, a location whose newest data look like a reporting problem). Adapted from
# reichlab/operational-models flu_flusion/X_subset.R, which drops a location from every target.
# Reads  ../../model-output/UMass-gbqr_3src_spatial_ar6xm1_nssp/<ref_date>-UMass-gbqr_3src_spatial_ar6xm1_nssp.csv
# Writes final-output/model-output/UMass-flusion/<ref_date>-UMass-flusion.csv (the pipeline's output is not changed)
# Usage (from this directory): Rscript drop_locations.R <ref_date> [signal:abbreviation ...]
#   signal is nhsn (wk inc flu hosp) or nssp (wk inc flu prop ed visits); abbreviation is as in the hub's
#   locations.csv (e.g. UT, US). With no pairs, the file is copied unchanged.
#   Example: Rscript drop_locations.R 2026-12-12 nhsn:UT nhsn:ID

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("usage: Rscript drop_locations.R <ref_date> [signal:abbreviation ...]")
ref_date <- as.Date(args[1])
pairs <- args[-1]

signal_targets <- c(nhsn = "wk inc flu hosp", nssp = "wk inc flu prop ed visits")
locations <- read.csv(
  "../../../FluSight-forecast-hub/auxiliary-data/locations.csv",
  colClasses = c(location = "character")
)

input_model <- "UMass-gbqr_3src_spatial_ar6xm1_nssp"
forecasts <- read.csv(
  file.path("../../model-output", input_model, paste0(ref_date, "-", input_model, ".csv")),
  colClasses = c(location = "character")
)

for (pair in pairs) {
  parts <- strsplit(pair, ":", fixed = TRUE)[[1]]
  if (length(parts) != 2) stop("expected signal:abbreviation, got '", pair, "'")
  signal <- tolower(parts[1])
  abbreviation <- toupper(parts[2])
  if (!signal %in% names(signal_targets)) stop("unknown signal '", parts[1], "' (use nhsn or nssp)")
  if (!abbreviation %in% locations$abbreviation) stop("unknown location abbreviation '", parts[2], "'")
  target <- signal_targets[[signal]]
  location <- locations$location[locations$abbreviation == abbreviation]
  drop <- forecasts$target == target & forecasts$location == location
  if (!any(drop)) {
    warning(pair, ": no ", target, " forecasts for ", abbreviation, " (", location, ") to drop")
  }
  message(pair, ": dropping ", sum(drop), " rows (", target, ", ", abbreviation, ")")
  forecasts <- forecasts[!drop, ]
}

output_dir <- "final-output/model-output/UMass-flusion"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_path <- file.path(output_dir, paste0(ref_date, "-UMass-flusion.csv"))
utils::write.csv(forecasts, file = output_path, row.names = FALSE)
message("Saved ", output_path, " (", nrow(forecasts), " rows)")
