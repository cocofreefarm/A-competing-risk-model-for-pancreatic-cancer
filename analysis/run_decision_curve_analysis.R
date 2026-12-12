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
  library(ggplot2)
})

PREDICTION_PATH <- file.path(PROJECT_ROOT, "results", "csv", "pooled_predictions.csv")
RESULTS_CSV_DIR <- file.path(PROJECT_ROOT, "results", "csv")
RESULTS_TABLE_DIR <- file.path(PROJECT_ROOT, "results", "tables")
RESULTS_FIGURE_DIR <- file.path(PROJECT_ROOT, "results", "figures")
LOG_DIR <- file.path(PROJECT_ROOT, "results", "logs")
PROGRESS_PATH <- file.path(LOG_DIR, "decision_curve_progress.csv")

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

build_censoring_survival <- function(time, status) {
  work_dt <- data.table(time = as.numeric(time), censor_event = as.integer(status == 0))
  setorder(work_dt, time)
  time_summary <- work_dt[
    ,
    .(
      n_at_time = .N,
      censor_events = sum(censor_event)
    ),
    by = time
  ][order(time)]

  at_risk <- nrow(work_dt)
  survival <- 1
  survival_after <- numeric(nrow(time_summary))
  for (i in seq_len(nrow(time_summary))) {
    current_censor_events <- time_summary$censor_events[[i]]
    if (at_risk > 0 && current_censor_events > 0) {
      survival <- survival * (1 - current_censor_events / at_risk)
    }
    survival_after[[i]] <- survival
    at_risk <- at_risk - time_summary$n_at_time[[i]]
  }

  list(time = time_summary$time, survival_after = pmax(survival_after, 1e-6))
}

evaluate_censoring_survival <- function(censoring_survival, query_time) {
  idx <- findInterval(query_time, censoring_survival$time)
  result <- rep(1, length(query_time))
  has_value <- idx > 0
  result[has_value] <- censoring_survival$survival_after[idx[has_value]]
  pmax(result, 1e-6)
}

make_decision_curve <- function(prediction_dt, horizon_name, risk_column, thresholds) {
  horizon_days <- HORIZONS[[horizon_name]]
  censoring_survival <- build_censoring_survival(prediction_dt$followup_days, prediction_dt$event_status)

  case_indicator <- prediction_dt$event_status == 1 & prediction_dt$followup_days <= horizon_days
  control_indicator <- prediction_dt$followup_days > horizon_days |
    (prediction_dt$event_status == 2 & prediction_dt$followup_days <= horizon_days)

  case_weights <- as.numeric(case_indicator) /
    evaluate_censoring_survival(censoring_survival, prediction_dt$followup_days)
  control_survival_time <- fifelse(
    prediction_dt$followup_days > horizon_days,
    horizon_days,
    prediction_dt$followup_days
  )
  control_weights <- as.numeric(control_indicator) /
    evaluate_censoring_survival(censoring_survival, control_survival_time)

  n <- nrow(prediction_dt)
  all_true_positive_rate <- sum(case_weights) / n
  all_false_positive_rate <- sum(control_weights) / n
  risk_values <- prediction_dt[[risk_column]]

  result <- rbindlist(lapply(thresholds, function(threshold) {
    selected <- risk_values >= threshold
    threshold_weight <- threshold / (1 - threshold)
    true_positive_rate <- sum(case_weights[selected]) / n
    false_positive_rate <- sum(control_weights[selected]) / n
    data.table(
      horizon = horizon_name,
      threshold = threshold,
      threshold_percent = threshold * 100,
      strategy = c("M1", "Treat all", "Treat none"),
      selected_n = c(sum(selected), n, 0),
      net_benefit = c(
        true_positive_rate - false_positive_rate * threshold_weight,
        all_true_positive_rate - all_false_positive_rate * threshold_weight,
        0
      )
    )
  }))

  result[, net_benefit_per_100000 := net_benefit * 100000]
  result[]
}

summarize_selected_thresholds <- function(decision_curve_dt) {
  target_dt <- data.table(
    horizon = c(rep("10_year", 4), rep("5_year", 4)),
    threshold_percent = c(0.05, 0.10, 0.20, 0.25, 0.02, 0.05, 0.10, 0.15)
  )
  rbindlist(lapply(seq_len(nrow(target_dt)), function(i) {
    current_horizon <- target_dt$horizon[[i]]
    current_threshold <- target_dt$threshold_percent[[i]]
    subset_dt <- decision_curve_dt[horizon == current_horizon & strategy == "M1"]
    nearest_row <- subset_dt[which.min(abs(threshold_percent - current_threshold))]
    nearest_row[
      ,
      .(
        horizon,
        threshold_percent = current_threshold,
        selected_n,
        net_benefit,
        net_benefit_per_100000
      )
    ]
  }))
}

plot_decision_curve <- function(decision_curve_dt, horizon_name, output_path) {
  if (horizon_name == "10_year") {
    horizon_label <- "10-year"
    x_limits <- c(0.05, 0.50)
    x_breaks <- seq(0.05, 0.50, by = 0.05)
    y_limits <- c(-30, 90)
    y_breaks <- seq(-20, 80, by = 20)
    annotation_text <- "Treat-all extends below the displayed y-axis"
  } else {
    horizon_label <- "5-year"
    x_limits <- c(0.02, 0.20)
    x_breaks <- seq(0.02, 0.20, by = 0.02)
    y_limits <- c(-12, 36)
    y_breaks <- seq(-10, 35, by = 5)
    annotation_text <- "Supplementary clinical-utility assessment"
  }

  work_dt <- decision_curve_dt[horizon == horizon_name]
  work_dt[, strategy := factor(strategy, levels = c("M1", "Treat all", "Treat none"))]

  line_colors <- c("M1" = "#0b6e4f", "Treat all" = "#8a8a8a", "Treat none" = "#222222")
  line_types <- c("M1" = "solid", "Treat all" = "longdash", "Treat none" = "dotted")
  line_widths <- c("M1" = 1.15, "Treat all" = 0.75, "Treat none" = 0.65)

  plot_obj <- ggplot(work_dt, aes(x = threshold_percent, y = net_benefit_per_100000, color = strategy, linetype = strategy, linewidth = strategy)) +
    geom_line(lineend = "round") +
    scale_color_manual(values = line_colors, name = NULL) +
    scale_linetype_manual(values = line_types, name = NULL) +
    scale_linewidth_manual(values = line_widths, name = NULL) +
    scale_x_continuous(breaks = x_breaks, labels = sprintf("%.2f", x_breaks), expand = expansion(mult = c(0, 0))) +
    scale_y_continuous(breaks = y_breaks, expand = expansion(mult = c(0.02, 0.04))) +
    coord_cartesian(xlim = x_limits, ylim = y_limits, clip = "on") +
    labs(
      title = paste0(horizon_label, " decision-curve analysis for M1"),
      subtitle = "Net benefit scaled per 100,000 participants",
      x = "Risk threshold (%)",
      y = "Net benefit per 100,000 participants"
    ) +
    annotate(
      "text",
      x = x_limits[[2]],
      y = y_limits[[1]] + diff(y_limits) * 0.08,
      label = annotation_text,
      hjust = 1,
      vjust = 0,
      size = 3.2,
      color = "#5a5a5a"
    ) +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", size = 14, margin = margin(b = 3)),
      plot.subtitle = element_text(size = 10.5, color = "#555555", margin = margin(b = 12)),
      axis.title = element_text(size = 11),
      axis.text = element_text(size = 9.5, color = "#333333"),
      axis.line = element_line(color = "#333333", linewidth = 0.45),
      axis.ticks = element_line(color = "#333333", linewidth = 0.4),
      panel.grid.major.y = element_line(color = "#e6e6e6", linewidth = 0.35),
      panel.grid.major.x = element_line(color = "#eeeeee", linewidth = 0.3),
      legend.position = "bottom",
      legend.key.width = unit(1.1, "cm"),
      legend.margin = margin(t = 6),
      plot.margin = margin(14, 18, 12, 14)
    )

  ggsave(
    filename = output_path,
    plot = plot_obj,
    width = 7.2,
    height = 5.2,
    dpi = 300,
    units = "in",
    device = "tiff",
    compression = "lzw"
  )
}

main <- function() {
  write_progress("running", "Decision-curve analysis started")
  prediction_dt <- fread(PREDICTION_PATH)
  prediction_dt[, `:=`(
    followup_days = as.numeric(followup_days),
    event_status = as.integer(event_status),
    M1_5_year = as.numeric(M1_5_year),
    M1_10_year = as.numeric(M1_10_year)
  )]

  threshold_10_year <- seq(0.0005, 0.0050, by = 0.000025)
  threshold_5_year <- seq(0.0002, 0.0020, by = 0.00001)

  decision_curve_dt <- rbindlist(list(
    make_decision_curve(prediction_dt, "10_year", "M1_10_year", threshold_10_year),
    make_decision_curve(prediction_dt, "5_year", "M1_5_year", threshold_5_year)
  ))
  summary_dt <- summarize_selected_thresholds(decision_curve_dt)

  fwrite(decision_curve_dt, file.path(RESULTS_CSV_DIR, "decision_curve_analysis.csv"))
  fwrite(summary_dt, file.path(RESULTS_CSV_DIR, "decision_curve_summary.csv"))
  fwrite(summary_dt, file.path(RESULTS_TABLE_DIR, "table_decision_curve_summary.csv"))

  plot_decision_curve(
    decision_curve_dt,
    "10_year",
    file.path(RESULTS_FIGURE_DIR, "figure_decision_curve_10_year.tiff")
  )
  plot_decision_curve(
    decision_curve_dt,
    "5_year",
    file.path(RESULTS_FIGURE_DIR, "figure_decision_curve_5_year.tiff")
  )

  write_progress("completed", "Decision-curve analysis completed")
}

main()
