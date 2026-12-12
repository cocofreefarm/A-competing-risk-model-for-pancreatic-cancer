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
  library(fastcmprsk)
  library(prodlim)
  library(riskRegression)
  library(splines)
  library(survival)
})

set.seed(20260324)

INPUT_PATH <- file.path(PROJECT_ROOT, "data", "intermediate", "model_input.csv")
RESULTS_CSV_DIR <- file.path(PROJECT_ROOT, "results", "csv")
RESULTS_TABLE_DIR <- file.path(PROJECT_ROOT, "results", "tables")
RESULTS_FIGURE_DIR <- file.path(PROJECT_ROOT, "results", "figures")
LOG_DIR <- file.path(PROJECT_ROOT, "results", "logs")
PROGRESS_PATH <- file.path(LOG_DIR, "primary_models_progress.csv")

dir.create(RESULTS_CSV_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RESULTS_TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(RESULTS_FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

HORIZONS <- c(`5_year` = 5 * 365.25, `10_year` = 10 * 365.25)
GLOBAL_LEVELS <- list(
  smoking_category = c("1", "2", "3", "4"),
  diabetes_phenotype = c("0", "1", "2", "3"),
  family_cancer_any = c("0", "1", "missing")
)

MODEL_SPECS <- data.table(
  model = c("C0", "M1", "C1", "C2"),
  report_role = c(
    "strict main-text benchmark",
    "primary model",
    "supplementary benchmark",
    "supplementary benchmark"
  ),
  model_family = c("Fine-Gray", "Fine-Gray", "Fine-Gray", "Cause-specific Cox"),
  description = c(
    "Age spline plus sex baseline comparator",
    "Primary Fine-Gray model with smoking, BMI, diabetes phenotype, gallbladder disease, and family cancer history",
    "Core risk-factor Fine-Gray comparator without gallbladder disease or family cancer history",
    "Cause-specific Cox comparator using the primary model covariates with competing deaths treated as censoring"
  )
)

FORMULA_C0 <- ~ age_ns1 + age_ns2 + age_ns3 + sex_female
FORMULA_C1 <- ~ age_ns1 + age_ns2 + age_ns3 + sex_female + smoking_category_f + bmi_ns1 + bmi_ns2 + bmi_ns3 + diabetes_phenotype_f
FORMULA_M1 <- ~ age_ns1 + age_ns2 + age_ns3 + sex_female + smoking_category_f + bmi_ns1 + bmi_ns2 + bmi_ns3 + diabetes_phenotype_f + gall_diag + family_cancer_any_f

write_progress <- function(completed_folds, total_folds, current_region, status, note = "") {
  progress_dt <- data.table(
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    completed_folds = completed_folds,
    total_folds = total_folds,
    current_region = current_region,
    status = status,
    note = note
  )
  fwrite(progress_dt, PROGRESS_PATH)
}

read_input_data <- function(path) {
  dt <- fread(path)
  dt[, `:=`(
    csid = as.character(csid),
    region_index = as.integer(region_index),
    region_code = as.integer(region_code),
    region_name = as.character(region_name),
    sex_female = as.integer(sex_female),
    smoking_category = as.integer(smoking_category),
    bmi_calc = as.numeric(bmi_calc),
    diabetes_phenotype = as.integer(diabetes_phenotype),
    gall_diag = as.integer(gall_diag),
    family_cancer_any = as.character(family_cancer_any),
    followup_days = as.numeric(followup_days),
    event_status = as.integer(event_status),
    c25_event = as.integer(c25_event),
    event_within_5y = as.integer(event_within_5y),
    event_within_10y = as.integer(event_within_10y)
  )]
  dt[is.na(family_cancer_any) | family_cancer_any == "", family_cancer_any := "missing"]
  dt[]
}

fit_preprocessor <- function(train_dt) {
  bmi_median <- median(train_dt$bmi_calc, na.rm = TRUE)
  age_basis <- ns(train_dt$age_years, df = 3)
  bmi_basis <- ns(fifelse(is.na(train_dt$bmi_calc), bmi_median, train_dt$bmi_calc), df = 3)
  list(
    bmi_median = bmi_median,
    age_knots = attr(age_basis, "knots"),
    age_boundary = attr(age_basis, "Boundary.knots"),
    bmi_knots = attr(bmi_basis, "knots"),
    bmi_boundary = attr(bmi_basis, "Boundary.knots")
  )
}

apply_preprocessor <- function(dt, preprocessor) {
  work_dt <- copy(dt)
  work_dt[, bmi_imputed := fifelse(is.na(bmi_calc), preprocessor$bmi_median, bmi_calc)]

  age_basis <- ns(
    work_dt$age_years,
    knots = preprocessor$age_knots,
    Boundary.knots = preprocessor$age_boundary
  )
  bmi_basis <- ns(
    work_dt$bmi_imputed,
    knots = preprocessor$bmi_knots,
    Boundary.knots = preprocessor$bmi_boundary
  )

  age_dt <- as.data.table(unclass(age_basis))
  setnames(age_dt, paste0("age_ns", seq_len(ncol(age_dt))))
  bmi_dt <- as.data.table(unclass(bmi_basis))
  setnames(bmi_dt, paste0("bmi_ns", seq_len(ncol(bmi_dt))))

  work_dt <- cbind(work_dt, age_dt, bmi_dt)
  work_dt[, smoking_category_f := factor(as.character(smoking_category), levels = GLOBAL_LEVELS$smoking_category)]
  work_dt[, diabetes_phenotype_f := factor(as.character(diabetes_phenotype), levels = GLOBAL_LEVELS$diabetes_phenotype)]
  work_dt[, family_cancer_any_f := factor(as.character(family_cancer_any), levels = GLOBAL_LEVELS$family_cancer_any)]
  work_dt[]
}

make_model_matrix <- function(formula_obj, data_frame) {
  mm <- model.matrix(formula_obj, data = data_frame)
  if ("(Intercept)" %in% colnames(mm)) {
    mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  }
  colnames(mm) <- make.names(colnames(mm), unique = TRUE)
  mm
}

build_design_matrices <- function(transformed_dt) {
  data_frame <- as.data.frame(transformed_dt)
  list(
    C0 = make_model_matrix(FORMULA_C0, data_frame),
    C1 = make_model_matrix(FORMULA_C1, data_frame),
    M1 = make_model_matrix(FORMULA_M1, data_frame)
  )
}

fit_fastcrr_model <- function(time, status, x_matrix) {
  fit <- fastCrr(
    Crisk(time, status) ~ x_matrix,
    max.iter = 5000,
    getBreslowJumps = TRUE,
    standardize = FALSE,
    variance = FALSE,
    returnDataFrame = FALSE
  )
  fit$coef_names <- colnames(x_matrix)
  fit
}

predict_fastcrr_risk <- function(fit, x_matrix, horizons) {
  baseline_jump <- fit$breslowJump
  cumulative_baseline <- cumsum(baseline_jump$jump)
  horizon_baseline <- vapply(
    horizons,
    function(current_horizon) {
      idx <- findInterval(current_horizon, baseline_jump$time)
      if (idx <= 0) {
        return(0)
      }
      cumulative_baseline[[idx]]
    },
    numeric(1)
  )
  linear_predictor <- as.numeric(x_matrix %*% fit$coef)
  prediction_matrix <- sapply(
    horizon_baseline,
    function(base_value) 1 - exp(-exp(linear_predictor) * base_value)
  )
  if (is.null(dim(prediction_matrix))) {
    prediction_matrix <- matrix(prediction_matrix, ncol = length(horizons))
  }
  colnames(prediction_matrix) <- names(horizons)
  prediction_matrix
}

make_c2_training_frame <- function(transformed_dt, x_matrix) {
  data.frame(
    followup_days = transformed_dt$followup_days,
    event_interest = as.integer(transformed_dt$event_status == 1),
    as.data.frame(x_matrix)
  )
}

fit_c2_model <- function(train_frame) {
  predictor_names <- setdiff(colnames(train_frame), c("followup_days", "event_interest"))
  cox_formula <- as.formula(
    paste("Surv(followup_days, event_interest) ~", paste(predictor_names, collapse = " + "))
  )
  fit <- coxph(cox_formula, data = train_frame, ties = "breslow", x = FALSE, y = FALSE, model = FALSE)
  fit$coef_names <- predictor_names
  fit
}

predict_c2_risk <- function(fit, new_frame, horizons) {
  baseline_dt <- as.data.table(basehaz(fit, centered = FALSE))
  setorder(baseline_dt, time)
  horizon_hazard <- vapply(
    horizons,
    function(current_horizon) {
      idx <- findInterval(current_horizon, baseline_dt$time)
      if (idx <= 0) {
        return(0)
      }
      baseline_dt$hazard[[idx]]
    },
    numeric(1)
  )
  predictor_names <- fit$coef_names
  linear_predictor <- as.numeric(as.matrix(new_frame[, predictor_names, drop = FALSE]) %*% stats::coef(fit))
  prediction_matrix <- sapply(
    horizon_hazard,
    function(base_value) 1 - exp(-exp(linear_predictor) * base_value)
  )
  if (is.null(dim(prediction_matrix))) {
    prediction_matrix <- matrix(prediction_matrix, ncol = length(horizons))
  }
  colnames(prediction_matrix) <- names(horizons)
  prediction_matrix
}

score_predictions <- function(evaluation_dt, prediction_list) {
  score_object <- Score(
    object = prediction_list,
    formula = Hist(followup_days, event_status) ~ 1,
    data = as.data.frame(evaluation_dt),
    cause = 1,
    times = unname(HORIZONS),
    metrics = c("auc", "brier"),
    conf.int = FALSE
  )

  auc_dt <- as.data.table(score_object$AUC$score)
  auc_dt[, metric := "AUC"]
  brier_dt <- as.data.table(score_object$Brier$score)
  brier_dt <- brier_dt[model != "Null model"]
  brier_dt[, metric := "Brier"]
  setnames(auc_dt, "AUC", "value")
  setnames(brier_dt, "Brier", "value")
  metric_dt <- rbindlist(
    list(
      auc_dt[, .(model, times, metric, value)],
      brier_dt[, .(model, times, metric, value)]
    ),
    use.names = TRUE
  )
  metric_dt[, horizon := fifelse(abs(times - HORIZONS[["5_year"]]) < 1e-8, "5_year", "10_year")]
  metric_dt[]
}

estimate_cif_at_horizon <- function(input_dt, horizon_days) {
  if (nrow(input_dt) == 0) {
    return(NA_real_)
  }
  fit <- prodlim(Hist(followup_days, event_status) ~ 1, data = as.data.frame(input_dt))
  as.numeric(predictRisk(fit, newdata = data.frame(row = 1), times = horizon_days, cause = 1))[1]
}

make_calibration_table <- function(prediction_dt, horizon_name) {
  horizon_days <- HORIZONS[[horizon_name]]
  risk_column <- paste0("M1_", horizon_name)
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
  calibration_dt[, `:=`(model = "M1", horizon = horizon_name)]
  calibration_dt[]
}

make_risk_enrichment_table <- function(prediction_dt) {
  thresholds <- c(0.01, 0.05, 0.10)
  results <- list()

  for (horizon_name in names(HORIZONS)) {
    horizon_days <- HORIZONS[[horizon_name]]
    risk_column <- paste0("M1_", horizon_name)
    overall_risk <- estimate_cif_at_horizon(prediction_dt, horizon_days)

    for (threshold in thresholds) {
      selected_n <- ceiling(nrow(prediction_dt) * threshold)
      selected_dt <- prediction_dt[order(-get(risk_column))][seq_len(selected_n)]
      observed_risk <- estimate_cif_at_horizon(selected_dt, horizon_days)
      results[[length(results) + 1]] <- data.table(
        model = "M1",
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

build_fold_predictions <- function(validation_dt, c0_pred, m1_pred, c1_pred, c2_pred) {
  data.table(
    csid = validation_dt$csid,
    region_index = validation_dt$region_index,
    region_code = validation_dt$region_code,
    region_name = validation_dt$region_name,
    followup_days = validation_dt$followup_days,
    event_status = validation_dt$event_status,
    c25_event = validation_dt$c25_event,
    event_within_5y = validation_dt$event_within_5y,
    event_within_10y = validation_dt$event_within_10y,
    C0_5_year = c0_pred[, "5_year"],
    C0_10_year = c0_pred[, "10_year"],
    M1_5_year = m1_pred[, "5_year"],
    M1_10_year = m1_pred[, "10_year"],
    C1_5_year = c1_pred[, "5_year"],
    C1_10_year = c1_pred[, "10_year"],
    C2_5_year = c2_pred[, "5_year"],
    C2_10_year = c2_pred[, "10_year"]
  )
}

export_model_coefficients <- function(full_data, transformed_dt, design_matrices) {
  coefficients_list <- list()

  full_c0 <- fit_fastcrr_model(full_data$followup_days, full_data$event_status, design_matrices$C0)
  full_m1 <- fit_fastcrr_model(full_data$followup_days, full_data$event_status, design_matrices$M1)
  full_c1 <- fit_fastcrr_model(full_data$followup_days, full_data$event_status, design_matrices$C1)
  c2_frame <- make_c2_training_frame(transformed_dt, design_matrices$M1)
  full_c2 <- fit_c2_model(c2_frame)

  coefficients_list[[1]] <- data.table(
    model = "C0",
    term = colnames(design_matrices$C0),
    coefficient = as.numeric(full_c0$coef),
    hazard_ratio = exp(as.numeric(full_c0$coef))
  )
  coefficients_list[[2]] <- data.table(
    model = "M1",
    term = colnames(design_matrices$M1),
    coefficient = as.numeric(full_m1$coef),
    hazard_ratio = exp(as.numeric(full_m1$coef))
  )
  coefficients_list[[3]] <- data.table(
    model = "C1",
    term = colnames(design_matrices$C1),
    coefficient = as.numeric(full_c1$coef),
    hazard_ratio = exp(as.numeric(full_c1$coef))
  )

  c2_summary <- as.data.table(summary(full_c2)$coefficients, keep.rownames = "term")
  setnames(c2_summary, old = c("coef", "exp(coef)", "se(coef)", "Pr(>|z|)"), new = c("coefficient", "hazard_ratio", "standard_error", "p_value"))
  c2_summary[, model := "C2"]
  coefficients_list[[4]] <- c2_summary[, .(model, term, coefficient, hazard_ratio, standard_error, p_value)]

  coefficient_dt <- rbindlist(coefficients_list, fill = TRUE)
  fwrite(coefficient_dt, file.path(RESULTS_CSV_DIR, "model_coefficients.csv"))
  fwrite(coefficient_dt, file.path(RESULTS_TABLE_DIR, "table_model_coefficients.csv"))
}

write_validation_overview <- function(prediction_dt, held_out_regions) {
  overview_dt <- data.table(
    metric = c(
      "held_out_regions",
      "held_out_folds_completed",
      "pooled_external_prediction_rows",
      "overall_observed_risk_5_year",
      "overall_observed_risk_10_year"
    ),
    value = c(
      paste(held_out_regions, collapse = ", "),
      length(held_out_regions),
      nrow(prediction_dt),
      estimate_cif_at_horizon(prediction_dt, HORIZONS[["5_year"]]),
      estimate_cif_at_horizon(prediction_dt, HORIZONS[["10_year"]])
    )
  )
  fwrite(overview_dt, file.path(RESULTS_CSV_DIR, "validation_overview.csv"))
}

plot_auc_by_region <- function(metric_dt) {
  figure_path <- file.path(RESULTS_FIGURE_DIR, "figure_region_auc_10_year.tiff")
  subset_dt <- metric_dt[horizon == "10_year" & metric == "AUC" & model %in% c("C0", "M1")]
  subset_dt <- subset_dt[order(region_index, model)]
  region_labels <- sort(unique(subset_dt$region_index))

  tiff(filename = figure_path, width = 2200, height = 1600, res = 300, compression = "lzw")
  par(mar = c(5, 6, 3, 2))
  plot(
    NA,
    xlim = range(subset_dt$value, na.rm = TRUE) + c(-0.01, 0.01),
    ylim = c(1, length(region_labels)),
    xlab = "10-year time-dependent AUC",
    ylab = "Held-out region",
    yaxt = "n",
    main = "External validation AUC by held-out region"
  )
  axis(2, at = seq_along(region_labels), labels = region_labels, las = 1)
  abline(v = pretty(subset_dt$value), col = "grey90", lty = 3)
  colors <- c(C0 = "#7a7a7a", M1 = "#0b6e4f")
  offsets <- c(C0 = -0.12, M1 = 0.12)
  for (current_model in c("C0", "M1")) {
    model_dt <- subset_dt[model == current_model]
    points(
      model_dt$value,
      match(model_dt$region_index, region_labels) + offsets[[current_model]],
      pch = 19,
      col = colors[[current_model]],
      cex = 1.2
    )
  }
  legend("bottomright", legend = c("C0", "M1"), col = colors[c("C0", "M1")], pch = 19, bty = "n")
  dev.off()
}

plot_calibration <- function(calibration_dt, horizon_name) {
  figure_path <- file.path(RESULTS_FIGURE_DIR, paste0("figure_m1_calibration_", horizon_name, ".tiff"))
  subset_dt <- calibration_dt[horizon == horizon_name][order(calibration_decile)]
  x_max <- max(subset_dt$predicted_mean, subset_dt$observed_risk, na.rm = TRUE)

  tiff(filename = figure_path, width = 1800, height = 1600, res = 300, compression = "lzw")
  par(mar = c(5, 5, 3, 2))
  plot(
    subset_dt$predicted_mean,
    subset_dt$observed_risk,
    pch = 19,
    col = "#0b6e4f",
    xlim = c(0, x_max * 1.05),
    ylim = c(0, x_max * 1.05),
    xlab = "Mean predicted risk",
    ylab = "Observed cumulative incidence",
    main = paste("M1 calibration at", gsub("_", " ", horizon_name))
  )
  abline(0, 1, col = "#7a7a7a", lty = 2)
  text(subset_dt$predicted_mean, subset_dt$observed_risk, labels = subset_dt$calibration_decile, pos = 3, cex = 0.8)
  dev.off()
}

plot_risk_enrichment <- function(enrichment_dt) {
  figure_path <- file.path(RESULTS_FIGURE_DIR, "figure_m1_risk_enrichment.tiff")
  work_dt <- copy(enrichment_dt)
  work_dt[, threshold_label := factor(
    paste0("Top ", threshold * 100, "%"),
    levels = c("Top 1%", "Top 5%", "Top 10%")
  )]
  colors <- c("5_year" = "#2a9d8f", "10_year" = "#bc4749")

  tiff(filename = figure_path, width = 2000, height = 1600, res = 300, compression = "lzw")
  par(mar = c(5, 5, 3, 2))
  plot(
    c(1, 3),
    c(0, max(work_dt$enrichment_vs_overall) * 1.15),
    type = "n",
    xaxt = "n",
    xlab = "Predicted high-risk group",
    ylab = "Observed risk enrichment vs overall",
    main = "M1 risk enrichment in pooled external validation"
  )
  axis(1, at = 1:3, labels = levels(work_dt$threshold_label))
  for (horizon_name in c("5_year", "10_year")) {
    subset_dt <- work_dt[horizon == horizon_name][match(levels(work_dt$threshold_label), threshold_label)]
    lines(1:3, subset_dt$enrichment_vs_overall, type = "b", lwd = 2, pch = 19, col = colors[[horizon_name]])
  }
  legend("topright", legend = c("5 year", "10 year"), col = colors[c("5_year", "10_year")], lwd = 2, pch = 19, bty = "n")
  dev.off()
}

main <- function() {
  input_dt <- read_input_data(INPUT_PATH)
  dir.create(file.path(PROJECT_ROOT,'results','private'),recursive=TRUE,showWarnings=FALSE)
  input_digest <- unname(tools::md5sum(INPUT_PATH))
  regions <- sort(unique(input_dt$region_code))
  pooled_predictions <- vector("list", length(regions))
  fold_metric_list <- vector("list", length(regions))
  fold_sizes <- data.table(region_index = integer(), region_code = integer(), region_name = character(), participants = integer())

  write_progress(0, length(regions), NA_integer_, "running", "Primary model validation started")

  for (i in seq_along(regions)) {
    held_out_region <- regions[[i]]
    write_progress(i - 1, length(regions), held_out_region, "running", paste("Starting region", held_out_region))

    train_dt <- input_dt[region_code != held_out_region]
    validation_dt <- input_dt[region_code == held_out_region]
    fold_sizes <- rbind(
      fold_sizes,
      data.table(
        region_index = validation_dt$region_index[[1]],
        region_code = held_out_region,
        region_name = validation_dt$region_name[[1]],
        participants = nrow(validation_dt)
      )
    )

    preprocessor <- fit_preprocessor(train_dt)
    train_transformed <- apply_preprocessor(train_dt, preprocessor)
    validation_transformed <- apply_preprocessor(validation_dt, preprocessor)

    train_design <- build_design_matrices(train_transformed)
    validation_design <- build_design_matrices(validation_transformed)

    fit_c0 <- fit_fastcrr_model(train_transformed$followup_days, train_transformed$event_status, train_design$C0)
    fit_m1 <- fit_fastcrr_model(train_transformed$followup_days, train_transformed$event_status, train_design$M1)
    saveRDS(list(hash=input_digest,region=held_out_region,pp=preprocessor,model=fit_m1[c("coef","breslowJump")]),
            file.path(PROJECT_ROOT,"results","private",paste0("m1_fit_",held_out_region,".rds")))
    fit_c1 <- fit_fastcrr_model(train_transformed$followup_days, train_transformed$event_status, train_design$C1)
    c2_train_frame <- make_c2_training_frame(train_transformed, train_design$M1)
    c2_validation_frame <- make_c2_training_frame(validation_transformed, validation_design$M1)
    fit_c2 <- fit_c2_model(c2_train_frame)

    prediction_c0 <- predict_fastcrr_risk(fit_c0, validation_design$C0, HORIZONS)
    prediction_m1 <- predict_fastcrr_risk(fit_m1, validation_design$M1, HORIZONS)
    prediction_c1 <- predict_fastcrr_risk(fit_c1, validation_design$C1, HORIZONS)
    prediction_c2 <- predict_c2_risk(fit_c2, c2_validation_frame, HORIZONS)

    fold_prediction_dt <- build_fold_predictions(validation_dt, prediction_c0, prediction_m1, prediction_c1, prediction_c2)
    pooled_predictions[[i]] <- fold_prediction_dt

    fold_score_dt <- score_predictions(
      evaluation_dt = validation_dt[, .(followup_days, event_status)],
      prediction_list = list(
        C0 = `colnames<-`(prediction_c0, as.character(unname(HORIZONS))),
        M1 = `colnames<-`(prediction_m1, as.character(unname(HORIZONS))),
        C1 = `colnames<-`(prediction_c1, as.character(unname(HORIZONS))),
        C2 = `colnames<-`(prediction_c2, as.character(unname(HORIZONS)))
      )
    )
    fold_score_dt[, `:=`(region_code = held_out_region, region_index = validation_dt$region_index[[1]], region_name = validation_dt$region_name[[1]])]
    fold_metric_list[[i]] <- fold_score_dt

    write_progress(i, length(regions), held_out_region, "running", paste("Completed region", held_out_region))
  }

  pooled_prediction_dt <- rbindlist(pooled_predictions)
  fold_metric_dt <- rbindlist(fold_metric_list)
  fold_metric_dt <- merge(
    fold_metric_dt,
    fold_sizes,
    by = c("region_code", "region_index", "region_name"),
    all.x = TRUE
  )

  pooled_c0 <- as.matrix(pooled_prediction_dt[, .(C0_5_year, C0_10_year)])
  pooled_m1 <- as.matrix(pooled_prediction_dt[, .(M1_5_year, M1_10_year)])
  pooled_c1 <- as.matrix(pooled_prediction_dt[, .(C1_5_year, C1_10_year)])
  pooled_c2 <- as.matrix(pooled_prediction_dt[, .(C2_5_year, C2_10_year)])
  colnames(pooled_c0) <- as.character(unname(HORIZONS))
  colnames(pooled_m1) <- as.character(unname(HORIZONS))
  colnames(pooled_c1) <- as.character(unname(HORIZONS))
  colnames(pooled_c2) <- as.character(unname(HORIZONS))

  pooled_score_dt <- score_predictions(
    evaluation_dt = pooled_prediction_dt[, .(followup_days, event_status)],
    prediction_list = list(C0 = pooled_c0, M1 = pooled_m1, C1 = pooled_c1, C2 = pooled_c2)
  )
  pooled_score_dt[, participants := nrow(pooled_prediction_dt)]

  performance_summary_dt <- pooled_score_dt[, .(value = value[1]), by = .(model, horizon, metric)]
  calibration_dt <- rbindlist(list(
    make_calibration_table(pooled_prediction_dt, "5_year"),
    make_calibration_table(pooled_prediction_dt, "10_year")
  ))
  enrichment_dt <- make_risk_enrichment_table(pooled_prediction_dt)
  saved_prediction_dt <- pooled_prediction_dt[, .(
    csid,
    region_index,
    region_code,
    region_name,
    followup_days,
    event_status,
    c25_event,
    event_within_5y,
    event_within_10y,
    C0_5_year,
    C0_10_year,
    M1_5_year,
    M1_10_year
  )]

  fwrite(MODEL_SPECS, file.path(RESULTS_CSV_DIR, "model_specification.csv"))
  fwrite(fold_metric_dt, file.path(RESULTS_CSV_DIR, "regional_model_metrics.csv"))
  fwrite(performance_summary_dt, file.path(RESULTS_CSV_DIR, "model_performance.csv"))
  fwrite(saved_prediction_dt, file.path(RESULTS_CSV_DIR, "pooled_predictions.csv"))
  fwrite(calibration_dt, file.path(RESULTS_CSV_DIR, "m1_calibration.csv"))
  fwrite(enrichment_dt, file.path(RESULTS_CSV_DIR, "m1_risk_enrichment.csv"))

  table_performance_dt <- dcast(performance_summary_dt, model + horizon ~ metric, value.var = "value")
  fwrite(table_performance_dt, file.path(RESULTS_TABLE_DIR, "table_primary_model_performance.csv"))
  fwrite(enrichment_dt, file.path(RESULTS_TABLE_DIR, "table_m1_risk_enrichment.csv"))

  full_preprocessor <- fit_preprocessor(input_dt)
  full_transformed <- apply_preprocessor(input_dt, full_preprocessor)
  full_design <- build_design_matrices(full_transformed)
  export_model_coefficients(input_dt, full_transformed, full_design)

  plot_auc_by_region(fold_metric_dt)
  plot_calibration(calibration_dt, "5_year")
  plot_calibration(calibration_dt, "10_year")
  plot_risk_enrichment(enrichment_dt)

  write_progress(length(regions), length(regions), NA_integer_, "completed", "Primary model validation completed")
}

main()
