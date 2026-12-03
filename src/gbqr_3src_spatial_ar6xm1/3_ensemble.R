library(dplyr)
library(hubData)
library(hubEnsembles)


args <- commandArgs(trailingOnly = TRUE)
ref_date <- as.Date(args[1])

hub_con <- hubData::connect_model_output(
  "intermediate-output/model-output",
  schema = arrow::schema(location = arrow::utf8())
)

collect_models <- function(model_ids) {
  hub_con |>
    filter(reference_date == ref_date, model_id %in% model_ids, horizon >= 0) |>
    collect_hub()
}

write_output <- function(dat, model_id) {
  output_dir <- file.path("../../model-output", model_id)
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }
  utils::write.csv(
    dat,
    file = file.path(output_dir, paste0(ref_date, "-", model_id, ".csv")),
    row.names = FALSE
  )
}

# --- wk inc flu hosp: gbqr_3src_spatial (gbqr_3src for US) + AR ---
# gbqr_3src_spatial has no US-level forecasts (its directional wave features
# are state-level only), so the US blend uses the plain (non-spatial)
# gbqr_3src instead, as in gbqr_3src_spatial_wisar.
hosp_ar <- "UMass-AR6_fP_tP_cal_xm1_slsp_shared"
hosp_dat <- bind_rows(
  collect_models(c("UMass-gbqr_3src_spatial", hosp_ar)) |> filter(location != "US"),
  collect_models(c("UMass-gbqr_3src", hosp_ar)) |> filter(location == "US")
)

# every location must have a forecast from both of its components, as in
# src/gbqr_ar_ensembles/ensemble_pair.R (which built this model's backfill)
n_models <- hosp_dat |> distinct(location, model_id) |> count(location)
if (any(n_models$n != 2)) {
  stop(ref_date, ": hosp locations without both components: ",
       paste(n_models$location[n_models$n != 2], collapse = ", "))
}

hosp_ens <- hosp_dat |>
  simple_ensemble(model_id = "UMass-gbqr_3src_spatial_ar6xm1") |>
  dplyr::select(-model_id)
write_output(hosp_ens, "UMass-gbqr_3src_spatial_ar6xm1")

# --- wk inc flu prop ed visits: gbqr_4src_nssp alone ---
# gbqr_4src_nssp is an independent model (not ensembled; the AR model's NSSP
# version goes far above the hub's 0.25 cap on this target, see README.md).
# When it has run for this reference date, row-bind its forecast onto the hosp
# ensemble into one combined submission file; otherwise publish the hosp
# ensemble alone under the combined name.
nssp_dat <- collect_models("UMass-gbqr_4src_nssp")

# gbqr_4src_nssp can produce NA for a location it has no current data for
# (e.g. a state with a live NSSP reporting gap); a submission file should
# simply omit that location rather than include null values.
na_locations <- sort(unique(nssp_dat$location[is.na(nssp_dat$value)]))
if (length(na_locations) > 0) {
  message(ref_date, ": dropping ED-visit location(s) with NA values: ", paste(na_locations, collapse = ", "))
  nssp_dat <- nssp_dat |> filter(!location %in% na_locations)
}

if (nrow(nssp_dat) > 0) {
  combined <- bind_rows(hosp_ens, nssp_dat |> dplyr::select(-model_id))
} else {
  message(ref_date, ": no UMass-gbqr_4src_nssp output found, publishing hosp-only")
  combined <- hosp_ens
}

write_output(combined, "UMass-gbqr_3src_spatial_ar6xm1_nssp")
