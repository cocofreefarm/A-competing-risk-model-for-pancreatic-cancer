args <- commandArgs(trailingOnly = TRUE)

get_arg_value <- function(flag, default = NULL) {
  idx <- match(flag, args)
  if (is.na(idx) || idx == length(args)) {
    return(default)
  }
  args[[idx + 1]]
}

project_root_arg <- get_arg_value("--project-root", normalizePath(getwd(), winslash = "/", mustWork = TRUE))
PROJECT_ROOT <- normalizePath(project_root_arg, winslash = "/", mustWork = TRUE)

options(ranger.num.threads=1)
suppressPackageStartupMessages({
  library(data.table)
  data.table::setDTthreads(1)
  library(prodlim)
  library(riskRegression)
  library(splines)
})

RESULTS_CSV_DIR <- file.path(PROJECT_ROOT, "results", "csv")
RESULTS_TABLE_DIR <- file.path(PROJECT_ROOT, "results", "tables")
RESULTS_FIGURE_DIR <- file.path(PROJECT_ROOT, "results", "figures")
DATA_INPUT_PATH <- file.path(PROJECT_ROOT, "data", "intermediate", "model_input.csv")
COHORT_FLOW_PATH <- file.path(RESULTS_CSV_DIR, "cohort_flow.csv")
REGION_SUMMARY_PATH <- file.path(RESULTS_CSV_DIR, "region_summary.csv")
POOLED_PREDICTIONS_PATH <- file.path(RESULTS_CSV_DIR, "pooled_predictions.csv")
COEFFICIENTS_PATH <- file.path(RESULTS_CSV_DIR, "model_coefficients.csv")
SENSITIVITY_PATH <- file.path(RESULTS_CSV_DIR, "sensitivity_summary.csv")
SUBGROUP_PATH <- file.path(RESULTS_CSV_DIR, "subgroup_performance.csv")
RECALIBRATION_PATH <- file.path(RESULTS_CSV_DIR, "recalibration_summary.csv")
M1_RISK_ENRICHMENT_PATH <- file.path(RESULTS_CSV_DIR, "m1_risk_enrichment.csv")
SIMPLIFIED_RISK_ENRICHMENT_PATH <- file.path(RESULTS_CSV_DIR, "simplified_score_risk_enrichment.csv")
RANGER_RISK_ENRICHMENT_PATH <- file.path(RESULTS_CSV_DIR, "ranger_risk_enrichment.csv")
RANGER_PERFORMANCE_PATH <- file.path(RESULTS_CSV_DIR, "ranger_performance.csv")

dir.create(RESULTS_TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RESULTS_FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)

estimate_cif_at_horizon <- function(input_dt, horizon_days) {
  if (nrow(input_dt) == 0) {
    return(NA_real_)
  }
  fit <- prodlim(Hist(followup_days, event_status) ~ 1, data = as.data.frame(input_dt))
  as.numeric(predictRisk(fit, newdata = data.frame(row = 1), times = horizon_days, cause = 1))[1]
}

plot_cohort_flow <- function() {
  flow_dt <- fread(COHORT_FLOW_PATH)

  get_count <- function(step_name) {
    value <- flow_dt[flow_dt[["step"]] == step_name, n]
    if (length(value) != 1L || is.na(value)) {
      stop(paste("Missing expected cohort flow step:", step_name))
    }
    as.integer(value)
  }
  fmt_n <- function(x) format(x, big.mark = ",", scientific = FALSE)

  raw_n <- get_count("Raw rows")
  duplicate_n <- get_count("Removed duplicate participants")
  dedup_n <- get_count("Rows after deduplication")
  baseline_cancer_n <- get_count("Excluded baseline cancer")
  non_positive_followup_n <- get_count("Excluded non-positive follow-up")
  final_n <- get_count("Final primary cohort")
  post_baseline_cancer_n <- dedup_n - baseline_cancer_n

  figure_path <- file.path(RESULTS_FIGURE_DIR, "figure_cohort_flow.tiff")

  tiff(filename = figure_path, width = 2400, height = 1800, res = 300, compression = "lzw")
  par(mar = c(0.5, 0.5, 0.5, 0.5), xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))

  main_fill <- "#f8fafc"
  final_fill <- "#eef7f1"
  exclusion_fill <- "#fff7ed"
  border_col <- "#243447"
  arrow_col <- "#4b6f8c"
  text_col <- "#111827"

  draw_round_rect <- function(xmin, ymin, xmax, ymax, radius, fill, border, lwd) {
    radius <- min(radius, (xmax - xmin) / 2, (ymax - ymin) / 2)
    arc <- function(cx, cy, start, end) {
      theta <- seq(start, end, length.out = 18)
      data.frame(x = cx + radius * cos(theta), y = cy + radius * sin(theta))
    }
    points <- rbind(
      arc(xmax - radius, ymax - radius, pi / 2, 0),
      arc(xmax - radius, ymin + radius, 0, -pi / 2),
      arc(xmin + radius, ymin + radius, -pi / 2, -pi),
      arc(xmin + radius, ymax - radius, pi, pi / 2)
    )
    polygon(points$x, points$y, col = fill, border = border, lwd = lwd)
  }

  draw_box <- function(x, y, w, h, title, count_label, fill, title_cex = 1.10, count_cex = 1.05, title_font = 2) {
    draw_round_rect(x - w / 2, y - h / 2, x + w / 2, y + h / 2, 0.018, fill, border_col, 1.8)
    text(x, y + h * 0.16, title, cex = title_cex, font = title_font, col = text_col)
    text(x, y - h * 0.18, count_label, cex = count_cex, col = text_col)
  }

  main_x <- 0.32
  main_w <- 0.48
  main_h <- 0.11
  side_x <- 0.78
  side_w <- 0.30
  side_h <- 0.085
  y <- c(0.82, 0.60, 0.38, 0.16)
  branch_y <- (head(y, -1) + tail(y, -1)) / 2

  text(0.50, 0.95, "Study cohort flow", cex = 1.15, font = 2, col = text_col)

  draw_box(main_x, y[1], main_w, main_h, "Raw cohort", paste0("N = ", fmt_n(raw_n)), main_fill)
  draw_box(main_x, y[2], main_w, main_h, "Rows after deduplication", paste0("N = ", fmt_n(dedup_n)), main_fill)
  draw_box(main_x, y[3], main_w, main_h, "Rows after baseline cancer exclusion", paste0("N = ", fmt_n(post_baseline_cancer_n)), main_fill)
  draw_box(main_x, y[4], main_w, main_h, "Analytic cohort", paste0("N = ", fmt_n(final_n)), final_fill)

  draw_box(side_x, branch_y[1], side_w, side_h, "Duplicate participant rows excluded", paste0("n = ", fmt_n(duplicate_n)), exclusion_fill, 0.82, 0.80, 1)
  draw_box(side_x, branch_y[2], side_w, side_h, "Baseline cancer excluded", paste0("n = ", fmt_n(baseline_cancer_n)), exclusion_fill, 0.88, 0.84, 1)
  draw_box(side_x, branch_y[3], side_w, side_h, "Non-positive follow-up excluded", paste0("n = ", fmt_n(non_positive_followup_n)), exclusion_fill, 0.86, 0.84, 1)

  for (i in seq_len(length(y) - 1L)) {
    arrows(main_x, y[i] - main_h / 2, main_x, y[i + 1L] + main_h / 2, length = 0.07, lwd = 2.0, col = arrow_col)
    arrows(main_x, branch_y[i], side_x - side_w / 2, branch_y[i], length = 0.05, lwd = 1.5, col = arrow_col)
  }
  dev.off()
}

plot_region_distribution <- function() {
  region_dt <- fread(REGION_SUMMARY_PATH)[order(as.integer(region_index))]
  figure_path <- file.path(RESULTS_FIGURE_DIR, "figure_region_distribution.tiff")

  tiff(filename = figure_path, width = 2400, height = 1600, res = 300, compression = "lzw")
  par(mar = c(6, 5, 3, 5))
  mids <- barplot(
    height = region_dt$participants,
    names.arg = region_dt$region_index,
    col = "#a8dadc",
    border = "#457b9d",
    ylim = c(0, max(region_dt$participants) * 1.15),
    xlab = "Region index",
    ylab = "Participants",
    main = "Participants and pancreatic cancer events by region"
  )
  par(new = TRUE)
  plot(
    mids,
    region_dt$c25_events,
    type = "b",
    pch = 19,
    lwd = 2,
    col = "#bc4749",
    axes = FALSE,
    xlab = "",
    ylab = "",
    ylim = c(0, max(region_dt$c25_events) * 1.3)
  )
  axis(4, col.axis = "#bc4749", col = "#bc4749")
  mtext("Incident pancreatic cancer events", side = 4, line = 3, col = "#bc4749")
  dev.off()
}

plot_m1_spline_effects <- function() {
  input_dt <- fread(DATA_INPUT_PATH)
  coef_dt <- fread(COEFFICIENTS_PATH)[model == "M1"]
  coef_map <- setNames(as.numeric(coef_dt$coefficient), coef_dt$term)

  bmi_median <- median(input_dt$bmi_calc, na.rm = TRUE)
  age_basis <- ns(input_dt$age_years, df = 3)
  bmi_basis <- ns(fifelse(is.na(input_dt$bmi_calc), bmi_median, input_dt$bmi_calc), df = 3)

  age_knots <- attr(age_basis, "knots")
  age_boundary <- attr(age_basis, "Boundary.knots")
  bmi_knots <- attr(bmi_basis, "knots")
  bmi_boundary <- attr(bmi_basis, "Boundary.knots")

  age_grid <- seq(35, 80, by = 1)
  age_ns <- ns(age_grid, knots = age_knots, Boundary.knots = age_boundary)
  age_lp <- age_ns[, 1] * coef_map["age_ns1"] + age_ns[, 2] * coef_map["age_ns2"] + age_ns[, 3] * coef_map["age_ns3"]
  age_ref_ns <- ns(50, knots = age_knots, Boundary.knots = age_boundary)
  age_ref_lp <- age_ref_ns[, 1] * coef_map["age_ns1"] + age_ref_ns[, 2] * coef_map["age_ns2"] + age_ref_ns[, 3] * coef_map["age_ns3"]
  age_hr <- exp(age_lp - age_ref_lp)

  bmi_grid <- seq(17, 35, by = 0.5)
  bmi_ns_grid <- ns(bmi_grid, knots = bmi_knots, Boundary.knots = bmi_boundary)
  bmi_lp <- bmi_ns_grid[, 1] * coef_map["bmi_ns1"] + bmi_ns_grid[, 2] * coef_map["bmi_ns2"] + bmi_ns_grid[, 3] * coef_map["bmi_ns3"]
  bmi_ref_ns <- ns(22, knots = bmi_knots, Boundary.knots = bmi_boundary)
  bmi_ref_lp <- bmi_ref_ns[, 1] * coef_map["bmi_ns1"] + bmi_ref_ns[, 2] * coef_map["bmi_ns2"] + bmi_ref_ns[, 3] * coef_map["bmi_ns3"]
  bmi_hr <- exp(bmi_lp - bmi_ref_lp)

  figure_path <- file.path(RESULTS_FIGURE_DIR, "figure_m1_spline_effects.tiff")
  tiff(filename = figure_path, width = 2400, height = 1200, res = 300, compression = "lzw")
  par(mfrow = c(1, 2), mar = c(5, 5, 3, 2))
  plot(age_grid, age_hr, type = "l", lwd = 3, col = "#1d3557", xlab = "Age (years)", ylab = "Relative hazard ratio", main = "Age spline effect")
  abline(h = 1, lty = 2, col = "grey50")
  plot(bmi_grid, bmi_hr, type = "l", lwd = 3, col = "#2a9d8f", xlab = "BMI (kg/m^2)", ylab = "Relative hazard ratio", main = "BMI spline effect")
  abline(h = 1, lty = 2, col = "grey50")
  dev.off()
}

plot_risk_stratification <- function() {
  pred_dt <- fread(POOLED_PREDICTIONS_PATH)
  pred_dt[, risk_decile := ceiling(frank(M1_10_year, ties.method = "average") / .N * 10)]
  pred_dt[risk_decile < 1, risk_decile := 1]
  pred_dt[risk_decile > 10, risk_decile := 10]
  strat_dt <- pred_dt[
    ,
    .(
      participants = .N,
      mean_predicted_risk = mean(M1_10_year),
      observed_10_year_risk = estimate_cif_at_horizon(.SD, 10 * 365.25)
    ),
    by = risk_decile
  ][order(risk_decile)]

  figure_path <- file.path(RESULTS_FIGURE_DIR, "figure_risk_stratification_10_year.tiff")
  tiff(filename = figure_path, width = 2200, height = 1600, res = 300, compression = "lzw")
  par(mar = c(5, 5, 3, 5))
  mids <- barplot(
    height = strat_dt$observed_10_year_risk,
    names.arg = strat_dt$risk_decile,
    col = "#bc4749",
    border = "#8d2b2b",
    ylim = c(0, max(strat_dt$observed_10_year_risk) * 1.25),
    xlab = "Predicted risk decile",
    ylab = "Observed 10-year cumulative incidence",
    main = "Observed 10-year risk across M1 deciles"
  )
  par(new = TRUE)
  plot(
    mids,
    strat_dt$mean_predicted_risk,
    type = "b",
    pch = 19,
    lwd = 2,
    col = "#1d3557",
    axes = FALSE,
    xlab = "",
    ylab = "",
    ylim = c(0, max(strat_dt$mean_predicted_risk) * 1.25)
  )
  axis(4, col.axis = "#1d3557", col = "#1d3557")
  mtext("Mean predicted 10-year risk", side = 4, line = 3, col = "#1d3557")
  dev.off()
}

plot_risk_enrichment_comparison <- function() {
  m1_dt <- fread(M1_RISK_ENRICHMENT_PATH)[horizon == "10_year", .(model, threshold, enrichment_vs_overall)]
  simp_dt <- fread(SIMPLIFIED_RISK_ENRICHMENT_PATH)[horizon == "10_year", .(model, threshold, enrichment_vs_overall)]
  ranger_dt <- fread(RANGER_RISK_ENRICHMENT_PATH)[horizon == "10_year", .(model, threshold, enrichment_vs_overall)]
  compare_dt <- rbindlist(list(m1_dt, simp_dt, ranger_dt), use.names = TRUE)
  compare_dt[, threshold_label := factor(
    paste0("Top ", threshold * 100, "%"),
    levels = c("Top 1%", "Top 5%", "Top 10%")
  )]
  compare_dt[, model_label := factor(
    fifelse(model == "M1", "M1",
      fifelse(model == "simplified_score", "Simplified score", "Ranger survival forest")
    ),
    levels = c("M1", "Simplified score", "Ranger survival forest")
  )]

  figure_path <- file.path(RESULTS_FIGURE_DIR, "figure_risk_enrichment_comparison_10_year.tiff")
  tiff(filename = figure_path, width = 2400, height = 1600, res = 300, compression = "lzw")
  par(mar = c(5, 5, 3, 1))
  centers <- barplot(
    height = matrix(compare_dt$enrichment_vs_overall, nrow = 3, byrow = FALSE),
    beside = TRUE,
    names.arg = levels(compare_dt$threshold_label),
    col = c("#1d3557", "#2a9d8f", "#bc4749"),
    ylim = c(0, max(compare_dt$enrichment_vs_overall) * 1.2),
    ylab = "Enrichment versus overall incidence",
    main = "10-year high-risk enrichment comparison"
  )
  legend(
    "topright",
    legend = levels(compare_dt$model_label),
    fill = c("#1d3557", "#2a9d8f", "#bc4749"),
    bty = "n"
  )
  dev.off()
}

write_supporting_tables <- function() {
  fwrite(fread(SENSITIVITY_PATH), file.path(RESULTS_TABLE_DIR, "table_sensitivity_summary.csv"))
  fwrite(fread(SUBGROUP_PATH), file.path(RESULTS_TABLE_DIR, "table_subgroup_performance.csv"))
  fwrite(fread(RECALIBRATION_PATH), file.path(RESULTS_TABLE_DIR, "table_recalibration_summary.csv"))
  fwrite(fread(M1_RISK_ENRICHMENT_PATH), file.path(RESULTS_TABLE_DIR, "table_m1_risk_enrichment.csv"))
  fwrite(fread(SIMPLIFIED_RISK_ENRICHMENT_PATH), file.path(RESULTS_TABLE_DIR, "table_simplified_score_risk_enrichment.csv"))
  fwrite(fread(RANGER_RISK_ENRICHMENT_PATH), file.path(RESULTS_TABLE_DIR, "table_ranger_risk_enrichment.csv"))
  fwrite(fread(RANGER_PERFORMANCE_PATH), file.path(RESULTS_TABLE_DIR, "table_ranger_performance.csv"))
}

main <- function() {
  plot_cohort_flow()
  plot_region_distribution()
  plot_m1_spline_effects()
  plot_risk_stratification()
  plot_risk_enrichment_comparison()
  write_supporting_tables()
}

main()

suppressPackageStartupMessages({library(data.table);library(splines)})
root <- PROJECT_ROOT
out <- file.path(root,"results","csv")
d <- fread(file.path(root,"data/intermediate/model_input.csv"), select=c("age_years","bmi_calc"))
b <- fread(file.path(root,"results/csv/model_coefficients.csv"))[model=="M1"]
coef <- setNames(b$coefficient,b$term)
age_base <- ns(d$age_years,df=3)
bmi_base <- ns(fifelse(is.na(d$bmi_calc),median(d$bmi_calc,na.rm=TRUE),d$bmi_calc),df=3)
make_curve <- function(basis, grid, ref, prefix) {
  x <- ns(grid,knots=attr(basis,"knots"),Boundary.knots=attr(basis,"Boundary.knots"))
  r <- ns(ref,knots=attr(basis,"knots"),Boundary.knots=attr(basis,"Boundary.knots"))
  beta <- coef[paste0(prefix,1:3)]
  data.table(x=grid,relative_hazard=exp(as.numeric(x %*% beta)-as.numeric(r %*% beta)))
}
fwrite(make_curve(age_base,seq(35,80,1),50,"age_ns"),file.path(out,"age_spline.csv"))
fwrite(make_curve(bmi_base,seq(17,35,.5),22,"bmi_ns"),file.path(out,"bmi_spline.csv"))
cat("Exported the original spline transformations and existing coefficients; no model refit.\n")
