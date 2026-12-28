# Compare current vs candidate operational GBQR ensembles and make PDF booklets
# of the reference dates / locations where the forecasts and the scores differ.
#
# NHSN (wk inc flu hosp):       current UMass-gbqr_3src_spatial_wisar
#                               candidates UMass-gbqr_3src_spatial_ar6xm1, UMass-gbqr_4src_ar6xm1
# NSSP (wk inc flu prop ed visits): current UMass-gbqr_4src_nssp
#                               candidate UMass-gbqr_4src_ar6xm1_nssp
#
# Usage: Rscript compare_models.R <hub_dir> <out_dir>
#   hub_dir holds model-output/ and target-data/oracle-output.csv (e.g. a
#   `git archive origin/main` extract); out_dir gets the PDFs and CSVs.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
hub_dir <- if (length(args) >= 1) args[1] else "."
out_dir <- if (length(args) >= 2) args[2] else "analysis/model-switch-comparison"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
loc_file <- "auxiliary-data/locations.csv"
if (!file.exists(loc_file)) loc_file <- file.path(hub_dir, "auxiliary-data/locations.csv")
locs <- fread(loc_file, colClasses = c(location = "character"))[, .(location, abbreviation, location_name)]

COL <- list(current = "#666666", cand1 = "#257de0", cand2 = "#f47230")

season_of <- function(d) {
  d <- as.IDate(d)
  y <- year(d) - (month(d) < 8)
  paste0(y, "/", substr(y + 1, 3, 4))
}

read_model <- function(model) {
  files <- list.files(file.path(hub_dir, "model-output", model), full.names = TRUE, pattern = "csv$")
  dt <- rbindlist(lapply(files, fread, colClasses = c(location = "character", output_type_id = "character")))
  dt <- dt[output_type == "quantile" & horizon >= 0]
  dt[, `:=`(model = model, q = as.numeric(output_type_id),
            reference_date = as.IDate(reference_date), target_end_date = as.IDate(target_end_date))]
  dt[, .(model, location, reference_date, horizon, target_end_date, target, q, value)]
}

oracle <- fread(file.path(hub_dir, "target-data/oracle-output.csv"),
                colClasses = c(location = "character", output_type_id = "character"))
oracle <- unique(oracle[target %in% c("wk inc flu hosp", "wk inc flu prop ed visits"),
                        .(target, location, target_end_date = as.IDate(target_end_date), obs = oracle_value)])
oracle_asof <- fread(file.path(hub_dir, "target-data/oracle-output.csv"), nrows = 1)$as_of

# --------------------------------------------------------------------------
run_source <- function(src_label, target_name, current, candidates, short, y_lab,
                       y_mult, scale_floor, k_per_cell, pdf_file) {
  models <- c(current, candidates)
  roles <- setNames(c("current", paste0("cand", seq_along(candidates))), models)
  fc <- rbindlist(lapply(models, read_model))[target == target_name]
  # restrict to (ref_date, location) units every model has
  have <- fc[, .(n = uniqueN(model)), by = .(reference_date, location)][n == length(models)]
  fc <- fc[have, on = .(reference_date, location), nomatch = 0]
  fc <- merge(fc, oracle[target == target_name, .(location, target_end_date, obs)],
              by = c("location", "target_end_date"), all.x = TRUE)
  fc[, season := season_of(reference_date)]

  # WIS = (2 / K) * sum of pinball losses over the K = 23 quantile levels
  fc[, pin := fifelse(obs >= value, q * (obs - value), (1 - q) * (value - obs))]
  wis_h <- fc[!is.na(obs), .(wis = 2 * mean(pin), med = value[abs(q - 0.5) < 1e-9]),
              by = .(model, season, reference_date, location, horizon)]
  # unit = (reference_date, location), summed over horizons 0-3
  unit <- wis_h[, .(wis = sum(wis), nh = .N), by = .(model, season, reference_date, location)]
  unit <- unit[nh == 4]

  # forecast difference: mean |q_cand - q_current| over quantiles & horizons,
  # relative to the location-season forecast level (mean of the two models' medians
  # over all of that location's reference dates in the season), so low-count weeks
  # and small states do not dominate
  wide_q <- dcast(fc, season + reference_date + location + horizon + q ~ model, value.var = "value")
  comps <- rbindlist(lapply(candidates, function(cand) {
    d <- wide_q[, .(season, reference_date, location, horizon, q,
                    a = get(current), b = get(cand))]
    fd <- d[, .(abs_diff = mean(abs(b - a)),
                level = mean(c(a[abs(q - 0.5) < 1e-9], b[abs(q - 0.5) < 1e-9]))),
            by = .(season, reference_date, location)]
    fd[, level_ls := mean(level), by = .(season, location)]
    fd[, rel_fc_diff := abs_diff / pmax(level_ls, scale_floor)]
    w <- dcast(unit[model %in% c(current, cand)], season + reference_date + location ~ model, value.var = "wis")
    setnames(w, c(current, cand), c("wis_cur", "wis_cand"))
    w[, `:=`(d_wis = wis_cand - wis_cur,
             wis_ls = mean((wis_cand + wis_cur) / 2)), by = .(season, location)]
    w[, rel_wis_diff := d_wis / pmax(wis_ls, 1e-12)]
    out <- merge(fd, w, by = c("season", "reference_date", "location"))
    out[, `:=`(candidate = cand, comparison = paste(short[cand], "vs", short[current]))]
    out
  }), use.names = TRUE)
  comps <- merge(comps, locs, by = "location", all.x = TRUE)

  # ---- select examples ------------------------------------------------------
  # Eligible: forecasts differ (rel_fc_diff in the comparison's top quartile) AND
  # scores differ (|rel WIS diff| in its top quartile). Rank by the product of the
  # two; keep at most one example per location in each (comparison, season,
  # direction) cell and the top k_per_cell of each cell.
  comps[, `:=`(fc_thr = quantile(rel_fc_diff, 0.75), sc_thr = quantile(abs(rel_wis_diff), 0.75)),
        by = comparison]
  comps[, eligible := rel_fc_diff >= fc_thr & abs(rel_wis_diff) >= sc_thr]
  comps[, direction := fifelse(d_wis < 0, "candidate better", "current better")]
  comps[, rank_score := rel_fc_diff * abs(rel_wis_diff)]
  sel <- comps[eligible == TRUE][order(-rank_score)]
  sel <- sel[, .SD[1], by = .(comparison, season, direction, location)]
  sel <- sel[, head(.SD, k_per_cell), by = .(comparison, season, direction)]
  sel[, selected_for := paste0(comparison, ": ", direction)]
  ex <- sel[, .(why = paste(unique(sprintf("%s (WIS diff = %+.0f%% of loc-season mean WIS)", selected_for, 100 * rel_wis_diff)), collapse = "\n"),
                rank_score = max(rank_score)),
            by = .(season, reference_date, location, abbreviation, location_name)]
  setorder(ex, season, reference_date, location)
  comps[, selected := FALSE]
  comps[sel, selected := TRUE, on = .(comparison, reference_date, location)]
  fwrite(comps[, .(comparison, season, reference_date, location = abbreviation, wis_cur, wis_cand,
                   d_wis, rel_wis_diff, rel_fc_diff, eligible, selected)],
         file.path(out_dir, paste0(src_label, "_unit_comparison.csv")))

  # ---- summary tables ---------------------------------------------------------
  summ <- unit[, .(mean_wis = mean(wis) * y_mult), by = .(model, season)]
  summ_all <- unit[, .(mean_wis = mean(wis) * y_mult, season = "all"), by = model]
  summ <- rbind(summ, summ_all, use.names = TRUE)
  summ[, rel := mean_wis / mean_wis[model == current], by = season]
  win <- comps[, .(pct_cand_better = 100 * mean(d_wis < 0),
                   pct_differ = 100 * mean(eligible), n_units = .N), by = .(comparison, season)]
  win <- rbind(win, use.names = TRUE, comps[, .(pct_cand_better = 100 * mean(d_wis < 0), pct_differ = 100 * mean(eligible),
                              n_units = .N, season = "all"), by = comparison])

  # ---- plotting helpers -------------------------------------------------------
  model_lab <- setNames(short[models], models)
  model_cols <- setNames(unlist(COL[roles]), short[models])
  th <- theme_minimal(base_size = 10) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold"),
          plot.title.position = "plot", legend.position = "bottom")

  text_page <- function(lines, title) {
    ggplot() + annotate("text", x = 0, y = 1, label = paste(lines, collapse = "\n"), hjust = 0, vjust = 1,
                        size = 3.3, family = "mono", lineheight = 1.05) +
      xlim(0, 1) + ylim(0, 1) + theme_void() + labs(title = title) +
      theme(plot.title = element_text(face = "bold", size = 15), plot.margin = margin(20, 20, 20, 20))
  }

  fmt_tab <- function(d) {
    d <- copy(d)
    d <- d[, lapply(.SD, function(x) if (is.numeric(x) && all(x == round(x))) as.character(x) else if (is.numeric(x)) formatC(signif(x, 3), digits = 3, format = "fg") else x)]
    w <- pmax(nchar(names(d)), sapply(d, function(x) max(nchar(x))))
    hdr <- paste(mapply(formatC, names(d), width = w), collapse = "  ")
    rows <- apply(d, 1, function(r) paste(mapply(formatC, r, width = w), collapse = "  "))
    c(hdr, strrep("-", nchar(hdr)), rows)
  }

  summ_print <- dcast(summ, season ~ model, value.var = "rel")
  setnames(summ_print, models, short[models])
  wis_print <- dcast(summ, season ~ model, value.var = "mean_wis")
  setnames(wis_print, models, short[models])

  intro <- c(
    sprintf("Target: %s (%s). Truth: oracle-output.csv as of %s.", target_name, src_label, oracle_asof),
    sprintf("Current model:     %s  (\"%s\")", current, short[current]),
    paste0(sprintf("Candidate model:   %s  (\"%s\")", candidates, short[candidates])),
    sprintf("Units: one (reference_date, location) pair; %d units shared by all models.", nrow(have)),
    "",
    "Scores: WIS summed over horizons 0-3 for each unit (lower is better).",
    "Forecast difference: mean |candidate quantile - current quantile| over the 23 quantile",
    "  levels and 4 horizons, divided by the location-season level: the mean of the two",
    sprintf("  models' medians over all that location's dates in the season (floor %s).", format(scale_floor)),
    "Score difference: (WIS_cand - WIS_cur) / the location-season mean WIS of the two models;",
    "  negative = candidate better. Both measures are on each location-season's own scale, so a",
    "  difference in a low-count week counts less than the same relative difference at the peak.",
    "",
    "Example selection, per comparison: a unit is eligible when BOTH its forecast difference",
    "and |score difference| are in that comparison's top quartile. Eligible units are ranked by",
    sprintf("forecast diff x |score diff|; the top %d per (season x direction) are kept, at most one", k_per_cell),
    "per location in each cell, so examples spread across states. Examples from all comparisons",
    "are pooled; each example page shows every model.",
    "",
    paste0("Mean WIS (sum over h0-3, in units of: ", y_lab, ") by season:"), fmt_tab(wis_print), "",
    "Mean WIS relative to current model:", fmt_tab(summ_print), "",
    "Per comparison: % units candidate better, % units eligible (both differ):",
    fmt_tab(win[, .(comparison, season, n_units, pct_cand_better, pct_differ)]), "",
    sprintf("%d example units follow the summary pages.", nrow(ex))
  )

  # heatmaps: location x reference_date, relative WIS difference, per comparison & season
  loc_order <- locs[location %in% comps$location][order(location == "US", location_name)]$abbreviation
  heat_pages <- lapply(split(comps, by = c("comparison", "season"), sorted = TRUE), function(d) {
    d[, abbreviation := factor(abbreviation, levels = rev(loc_order))]
    ggplot(d, aes(factor(reference_date), abbreviation, fill = pmax(pmin(rel_wis_diff, 1), -1))) +
      geom_tile(color = "white", linewidth = 0.3) +
      geom_tile(data = d[eligible == TRUE], fill = NA, color = "#191919", linewidth = 0.25) +
      geom_point(data = d[selected == TRUE], shape = 8, size = 1.3, color = "#191919") +
      scale_fill_gradient2(low = "#2370cd", mid = "#efefef", high = "#e76624", midpoint = 0,
                           limits = c(-1, 1), name = "WIS diff / loc-season\nmean WIS (clipped)\nblue = candidate better") +
      labs(title = sprintf("%s, %s season: where and when the scores differ", d$comparison[1], d$season[1]),
           subtitle = "Black outline: both forecasts and scores differ (eligible). Star: shown as an example page.",
           x = "reference date", y = NULL) +
      th + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, size = 6),
                 axis.text.y = element_text(size = 6), legend.position = "right")
  })

  # weekly aggregate: mean WIS by reference date relative to current
  wk <- unit[, .(mean_wis = mean(wis)), by = .(model, season, reference_date)]
  wk[, rel := mean_wis / mean_wis[model == current], by = .(reference_date)]
  wk[, mlab := factor(short[model], levels = short[models])]
  p_week <- ggplot(wk, aes(reference_date, rel, color = mlab)) +
    geom_hline(yintercept = 1, color = "#9c9c9c") +
    geom_line(linewidth = 0.7) + geom_point(size = 1.3) +
    facet_wrap(~season, scales = "free_x", nrow = 1) +
    scale_color_manual(values = model_cols, name = NULL) +
    labs(title = "Mean WIS across locations by reference date, relative to the current model",
         subtitle = "Below 1 = better than current that week.", x = NULL, y = "relative mean WIS") + th
  p_scatter <- ggplot(comps, aes(rel_fc_diff, rel_wis_diff)) +
    geom_hline(yintercept = 0, color = "#9c9c9c") +
    geom_point(aes(color = eligible), size = 0.8, alpha = 0.5) +
    geom_point(data = comps[selected == TRUE], shape = 21, size = 2, stroke = 0.7, color = "#191919") +
    scale_color_manual(values = c(`FALSE` = "#b0b0b0", `TRUE` = "#2370cd"), name = "eligible") +
    scale_x_sqrt() + facet_wrap(~comparison) +
    labs(title = "Forecast difference vs score difference, every unit",
         subtitle = "Circled: shown as example pages. Negative y = candidate better.",
         x = "relative forecast difference (sqrt scale)", y = "relative WIS difference") + th

  # example plot: one row of panels (one per model), shared y-axis within the example
  ex_plot <- function(r) {
    win_lo <- r$reference_date - 7 * 10; win_hi <- r$reference_date + 7 * 5
    tr <- oracle[target == target_name & location == r$location & target_end_date >= win_lo & target_end_date <= win_hi]
    f <- fc[location == r$location & reference_date == r$reference_date]
    qs <- dcast(f, model + horizon + target_end_date ~ q, value.var = "value")
    setnames(qs, c("0.025", "0.25", "0.5", "0.75", "0.975"), c("lo95", "lo50", "med", "hi50", "hi95"))
    qs[, mlab := factor(short[model], levels = short[models])]
    sc <- unit[location == r$location & reference_date == r$reference_date]
    sc[, mlab := factor(short[model], levels = short[models])]
    sc[, lab := sprintf("WIS %s", formatC(signif(wis * y_mult, 3), digits = 3, format = "fg", big.mark = ","))]
    trf <- tr[rep(seq_len(.N), length(models))][, mlab := rep(factor(short[models], levels = short[models]), each = nrow(tr))]
    ymax <- max(c(tr$obs, qs$hi95), na.rm = TRUE) * y_mult
    ggplot() +
      geom_vline(xintercept = r$reference_date, linetype = "dashed", color = "#9c9c9c") +
      geom_ribbon(data = qs, aes(target_end_date, ymin = lo95 * y_mult, ymax = hi95 * y_mult, fill = mlab), alpha = 0.18) +
      geom_ribbon(data = qs, aes(target_end_date, ymin = lo50 * y_mult, ymax = hi50 * y_mult, fill = mlab), alpha = 0.35) +
      geom_line(data = qs, aes(target_end_date, med * y_mult, color = mlab), linewidth = 0.8) +
      geom_line(data = trf, aes(target_end_date, obs * y_mult), color = "#191919", linewidth = 0.5) +
      geom_point(data = trf, aes(target_end_date, obs * y_mult), color = "#191919", size = 0.9) +
      geom_label(data = sc, aes(x = win_lo, y = ymax, label = lab), hjust = 0, vjust = 1, size = 3,
                 linewidth = 0, fill = "white", alpha = 0.8) +
      facet_wrap(~mlab, nrow = 1) +
      scale_color_manual(values = model_cols, guide = "none") +
      scale_fill_manual(values = model_cols, guide = "none") +
      coord_cartesian(ylim = c(0, ymax)) +
      scale_x_date(date_labels = "%b %d") +
      labs(title = sprintf("%s  |  reference date %s  |  %s season", r$location_name, r$reference_date, r$season),
           subtitle = r$why, x = NULL, y = y_lab) +
      th + theme(strip.text = element_text(face = "bold", size = 10))
  }

  cairo_pdf(pdf_file, width = 11, height = 8.5, onefile = TRUE)
  print(text_page(intro, sprintf("%s: current vs candidate GBQR ensembles", src_label)))
  print(p_week)
  print(p_scatter)
  for (p in heat_pages) print(p)
  for (i in seq(1, nrow(ex), by = 2)) {
    p1 <- ex_plot(ex[i])
    print(if (i + 1 <= nrow(ex)) p1 / ex_plot(ex[i + 1]) else p1 / plot_spacer())
  }
  dev.off()
  fwrite(ex, file.path(out_dir, paste0(src_label, "_examples.csv")))
  message(sprintf("%s: %d examples, %d pages -> %s", src_label, nrow(ex),
                  3 + length(heat_pages) + ceiling(nrow(ex) / 2), pdf_file))
  invisible(list(summ = summ, win = win))
}

nhsn <- run_source(
  "NHSN", "wk inc flu hosp",
  current = "UMass-gbqr_3src_spatial_wisar",
  candidates = c("UMass-gbqr_3src_spatial_ar6xm1", "UMass-gbqr_4src_ar6xm1"),
  short = c(`UMass-gbqr_3src_spatial_wisar` = "3src_spatial_wisar (current)",
            `UMass-gbqr_3src_spatial_ar6xm1` = "3src_spatial_ar6xm1",
            `UMass-gbqr_4src_ar6xm1` = "4src_ar6xm1"),
  y_lab = "weekly flu hospital admissions", y_mult = 1, scale_floor = 10, k_per_cell = 5,
  pdf_file = file.path(out_dir, "NHSN_model_switch_booklet.pdf"))

nssp <- run_source(
  "NSSP", "wk inc flu prop ed visits",
  current = "UMass-gbqr_4src_nssp",
  candidates = c("UMass-gbqr_4src_ar6xm1_nssp"),
  short = c(`UMass-gbqr_4src_nssp` = "4src_nssp (current)",
            `UMass-gbqr_4src_ar6xm1_nssp` = "4src_ar6xm1_nssp"),
  y_lab = "% of ED visits for flu", y_mult = 100, scale_floor = 0.002, k_per_cell = 12,
  pdf_file = file.path(out_dir, "NSSP_model_switch_booklet.pdf"))
