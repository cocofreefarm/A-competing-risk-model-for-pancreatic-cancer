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
  library(survival)
})

set.seed(20260325)

PREDICTION_PATH <- file.path(PROJECT_ROOT, "results", "csv", "pooled_predictions.csv")
CALIBRATION_PATH <- file.path(PROJECT_ROOT, "results", "csv", "m1_calibration.csv")
MODEL_COMPARISON_PATH <- file.path(PROJECT_ROOT, "results", "csv", "model_comparison.csv")
RESULTS_CSV_DIR <- file.path(PROJECT_ROOT, "results", "csv")
RESULTS_TABLE_DIR <- file.path(PROJECT_ROOT, "results", "tables")
RESULTS_FIGURE_DIR <- file.path(PROJECT_ROOT, "results", "figures")
LOG_DIR <- file.path(PROJECT_ROOT, "results", "logs")
PROGRESS_PATH <- file.path(LOG_DIR, "recalibration_progress.csv")

dir.create(RESULTS_CSV_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RESULTS_TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RESULTS_FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

HORIZONS <- c(`5_year` = 5 * 365.25, `10_year` = 10 * 365.25)

write_progress <- function(status, note) {
  progress_dt <- data.table(
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    status = status,
    note = note
  )
  fwrite(progress_dt, PROGRESS_PATH)
}

estimate_cif_at_horizon <- function(input_dt, horizon_days) {
  if (nrow(input_dt) == 0) {
    return(NA_real_)
  }
  fit <- prodlim(Hist(followup_days, event_status) ~ 1, data = as.data.frame(input_dt))
  as.numeric(predictRisk(fit, newdata = data.frame(row = 1), times = horizon_days, cause = 1))[1]
}

make_calibration_table <- function(prediction_dt, risk_column, horizon_name, model_name) {
  horizon_days <- HORIZONS[[horizon_name]]
  work_dt <- copy(prediction_dt)
  work_dt[, calibration_decile := ceiling(frank(get(risk_column), ties.method = "average") / .N * 10)]
  work_dt[calibration_decile < 1, calibration_decile := 1]
  work_dt[calibration_decile > 10, calibration_decile := 10]
  calibration_dt <- work_dt[
    ,
    .(
      participants = .N,
      predicted_mean = mean(get(risk_column)),
      observed_risk = estimate_cif_at_horizon(.SD, horizon_days)
    ),
    by = calibration_decile
  ]
  calibration_dt[, `:=`(model = model_name, horizon = horizon_name)]
  calibration_dt[]
}

make_risk_enrichment_table <- function(prediction_dt, risk_5_col, risk_10_col, model_name) {
  thresholds <- c(0.01, 0.05, 0.10)
  results <- list()
  horizon_map <- list(`5_year` = risk_5_col, `10_year` = risk_10_col)
  for (horizon_name in names(horizon_map)) {
    risk_column <- horizon_map[[horizon_name]]
    overall_risk <- estimate_cif_at_horizon(prediction_dt, HORIZONS[[horizon_name]])
    for (threshold in thresholds) {
      selected_n <- ceiling(nrow(prediction_dt) * threshold)
      selected_dt <- prediction_dt[order(-get(risk_column))][seq_len(selected_n)]
      observed_risk <- estimate_cif_at_horizon(selected_dt, HORIZONS[[horizon_name]])
      results[[length(results) + 1]] <- data.table(
        model = model_name,
        horizon = horizon_name,
        threshold = threshold,
        selected_n = selected_n,
        mean_predicted_risk = mean(selected_dt[[risk_column]]),
        observed_risk = observed_risk,
        enrichment_vs_overall = observed_risk / overall_risk
      )
    }
  }
  rbindlist(results)
}

score_single_model <- function(evaluation_dt, prediction_matrix, model_name) {
  colnames(prediction_matrix) <- as.character(unname(HORIZONS))
  score_object <- Score(
    object = list(temp_model = prediction_matrix),
    formula = Hist(followup_days, event_status) ~ 1,
    data = as.data.frame(evaluation_dt),
    cause = 1,
    times = unname(HORIZONS),
    metrics = c("auc", "brier"),
    conf.int = FALSE
  )

  auc_dt <- as.data.table(score_object$AUC$score)
  setnames(auc_dt, "AUC", "value")
  auc_dt[, metric := "AUC"]
  brier_dt <- as.data.table(score_object$Brier$score)
  brier_dt <- brier_dt[model != "Null model"]
  setnames(brier_dt, "Brier", "value")
  brier_dt[, metric := "Brier"]

  result_dt <- rbindlist(list(
    auc_dt[, .(times, metric, value)],
    brier_dt[, .(times, metric, value)]
  ))
  result_dt[, `:=`(
    model = model_name,
    horizon = fifelse(abs(times - HORIZONS[["5_year"]]) < 1e-8, "5_year", "10_year")
  )]
  result_dt[]
}

fit_isotonic_map <- function(calibration_dt) {
  fit <- isoreg(calibration_dt$predicted_mean, calibration_dt$observed_risk)
  x_unique <- fit$x
  y_fitted <- pmin(pmax(fit$yf, 0), 1)
  approxfun(x = x_unique, y = y_fitted, method = "linear", rule = 2, ties = "ordered")
}

plot_recalibrated_calibration <- function(original_dt, recalibrated_dt) {
  figure_path <- file.path(RESULTS_FIGURE_DIR, "figure_recalibrated_calibration_10_year.tiff")
  original_dt <- original_dt[order(calibration_decile)]
  recalibrated_dt <- recalibrated_dt[order(calibration_decile)]

  limit_max <- max(original_dt$predicted_mean, original_dt$observed_risk, recalibrated_dt$predicted_mean, recalibrated_dt$observed_risk)
  tiff(filename = figure_path, width = 2000, height = 1600, res = 300, compression = "lzw")
  par(mar = c(5, 5, 3, 2))
  plot(
    original_dt$predicted_mean,
    original_dt$observed_risk,
    type = "b",
    pch = 19,
    lwd = 2,
    col = "#bc4749",
    xlim = c(0, limit_max * 1.1),
    ylim = c(0, limit_max * 1.1),
    xlab = "Predicted risk",
    ylab = "Observed risk",
    main = "10-year calibration before and after recalibration"
  )
  lines(recalibrated_dt$predicted_mean, recalibrated_dt$observed_risk, type = "b", pch = 17, lwd = 2, col = "#0b6e4f")
  abline(0, 1, col = "#7a7a7a", lty = 2)
  legend("topleft", legend = c("Original M1", "Recalibrated M1"), col = c("#bc4749", "#0b6e4f"), lwd = 2, pch = c(19, 17), bty = "n")
  dev.off()
}

plot_final_model_comparison <- function(model_comparison_dt) {
  figure_path <- file.path(RESULTS_FIGURE_DIR, "figure_final_model_comparison_10_year.tiff")
  work_dt <- model_comparison_dt[metric == "AUC" & horizon == "10_year"]
  tiff(filename = figure_path, width = 2000, height = 1500, res = 300, compression = "lzw")
  par(mar = c(5, 10, 3, 2))
  barplot(
    height = work_dt$value,
    names.arg = work_dt$model,
    horiz = TRUE,
    las = 1,
    col = "#457b9d",
    xlab = "10-year AUC",
    main = "Final model comparison"
  )
  dev.off()
}

main <- function() {
  write_progress("running", "Recalibration started")
  prediction_dt <- fread(PREDICTION_PATH)
  original_calibration_dt <- fread(CALIBRATION_PATH)[model == "M1" & horizon == "10_year"][order(calibration_decile)]

  iso_fun <- fit_isotonic_map(original_calibration_dt)
  prediction_dt[, M1_10_year_recalibrated := pmin(pmax(iso_fun(M1_10_year), 0), 1)]

  recalibrated_calibration_dt <- make_calibration_table(
    prediction_dt,
    "M1_10_year_recalibrated",
    "10_year",
    "M1_recalibrated"
  )
  recalibrated_enrichment_dt <- make_risk_enrichment_table(
    prediction_dt,
    "M1_5_year",
    "M1_10_year_recalibrated",
    "M1_recalibrated"
  )

  recalibrated_matrix <- as.matrix(prediction_dt[, .(M1_5_year, M1_10_year_recalibrated)])
  recalibrated_performance_dt <- score_single_model(
    prediction_dt[, .(followup_days, event_status)],
    recalibrated_matrix,
    "M1_recalibrated"
  )

  highest_original <- original_calibration_dt[calibration_decile == 10]
  highest_recalibrated <- recalibrated_calibration_dt[calibration_decile == 10]
  summary_dt <- data.table(
    metric = c(
      "original_top_decile_predicted_10_year",
      "original_top_decile_observed_10_year",
      "original_top_decile_pred_obs_ratio_10_year",
      "recalibrated_top_decile_predicted_10_year",
      "recalibrated_top_decile_observed_10_year",
      "recalibrated_top_decile_pred_obs_ratio_10_year"
    ),
    value = c(
      highest_original$predicted_mean,
      highest_original$observed_risk,
      highest_original$predicted_mean / highest_original$observed_risk,
      highest_recalibrated$predicted_mean,
      highest_recalibrated$observed_risk,
      highest_recalibrated$predicted_mean / highest_recalibrated$observed_risk
    )
  )

  existing_comparison_dt <- fread(MODEL_COMPARISON_PATH)
  final_model_comparison_dt <- rbindlist(list(existing_comparison_dt, recalibrated_performance_dt[, .(model, horizon, metric, value)]), fill = TRUE)

  fwrite(summary_dt, file.path(RESULTS_CSV_DIR, "recalibration_summary.csv"))
  fwrite(recalibrated_calibration_dt, file.path(RESULTS_CSV_DIR, "m1_recalibrated_calibration.csv"))
  fwrite(recalibrated_enrichment_dt, file.path(RESULTS_CSV_DIR, "m1_recalibrated_risk_enrichment.csv"))
  fwrite(recalibrated_performance_dt, file.path(RESULTS_CSV_DIR, "m1_recalibrated_performance.csv"))
  fwrite(final_model_comparison_dt, file.path(RESULTS_CSV_DIR, "final_model_comparison.csv"))

  fwrite(summary_dt, file.path(RESULTS_TABLE_DIR, "table_recalibration_summary.csv"))
  fwrite(final_model_comparison_dt, file.path(RESULTS_TABLE_DIR, "table_final_model_comparison.csv"))

  plot_recalibrated_calibration(original_calibration_dt, recalibrated_calibration_dt)
  plot_final_model_comparison(final_model_comparison_dt)

  write_progress("completed", "Recalibration completed")
}

main()
