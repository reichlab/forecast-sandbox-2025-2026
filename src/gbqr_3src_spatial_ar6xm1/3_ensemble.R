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

# --- wk inc flu prop ed visits: gbqr_4src_nssp + AR (NSSP) ---
ed_models <- c("UMass-gbqr_4src_nssp", "UMass-AR6_fP_tP_cal_xm1_slsp_nssp")
ed_dat <- collect_models(ed_models)

# gbqr_4src_nssp can produce NA for a location it has no current data for
# (e.g. a state with a live NSSP reporting gap); a submission file should
# simply omit that location rather than include null values.
na_locations <- sort(unique(ed_dat$location[is.na(ed_dat$value)]))
if (length(na_locations) > 0) {
  message(ref_date, ": dropping ED-visit location(s) with NA values: ", paste(na_locations, collapse = ", "))
  ed_dat <- ed_dat |> filter(!location %in% na_locations)
}

# Unlike hosp, a location missing from one ED-visit component is dropped
# rather than stopping the run: NSSP coverage changes week to week, and the
# hosp forecasts should still be submitted.
ed_locations <- ed_dat |> distinct(location, model_id) |> count(location)
one_model <- sort(ed_locations$location[ed_locations$n != 2])
if (length(one_model) > 0) {
  message(ref_date, ": dropping ED-visit location(s) without both components: ", paste(one_model, collapse = ", "))
  ed_dat <- ed_dat |> filter(!location %in% one_model)
}

if (nrow(ed_dat) > 0) {
  ed_ens <- ed_dat |>
    simple_ensemble(model_id = "UMass-gbqr_4src_ar6xm1_nssp") |>
    dplyr::select(-model_id)
  write_output(ed_ens, "UMass-gbqr_4src_ar6xm1_nssp")
  combined <- bind_rows(hosp_ens, ed_ens)
} else {
  message(ref_date, ": no ED-visit forecasts from both of ", paste(ed_models, collapse = " and "),
          ", publishing hosp-only")
  combined <- hosp_ens
}

write_output(combined, "UMass-gbqr_3src_spatial_ar6xm1_nssp")
