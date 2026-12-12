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
THREADS <- as.integer(get_arg_value("--threads", "1"))
ANALYSIS_MODE <- get_arg_value("--analysis-mode", "full")

options(ranger.num.threads=1)
suppressPackageStartupMessages({
  library(data.table)
  data.table::setDTthreads(1)
  library(fastcmprsk)
  library(prodlim)
  library(ranger)
  library(riskRegression)
  library(splines)
  library(survival)
})

set.seed(20260324)

INPUT_PATH <- file.path(PROJECT_ROOT, "data", "intermediate", "model_input.csv")
PRIMARY_PERFORMANCE_PATH <- file.path(PROJECT_ROOT, "results", "csv", "model_performance.csv")
PRIMARY_CALIBRATION_PATH <- file.path(PROJECT_ROOT, "results", "csv", "m1_calibration.csv")
PRIMARY_PREDICTIONS_PATH <- file.path(PROJECT_ROOT, "results", "csv", "pooled_predictions.csv")
STAGE3_CSV_DIR <- file.path(PROJECT_ROOT, "results", "csv")
STAGE3_TABLE_DIR <- file.path(PROJECT_ROOT, "results", "tables")
STAGE3_FIGURE_DIR <- file.path(PROJECT_ROOT, "results", "figures")
LOG_DIR <- file.path(PROJECT_ROOT, "results", "logs")
PROGRESS_PATH <- file.path(LOG_DIR, "additional_analyses_progress.csv")

dir.create(STAGE3_CSV_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(STAGE3_TABLE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(STAGE3_FIGURE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

HORIZONS <- c(`5_year` = 5 * 365.25, `10_year` = 10 * 365.25)
GLOBAL_LEVELS <- list(
  smoking_category = c("1", "2", "3", "4"),
  diabetes_phenotype = c("0", "1", "2", "3"),
  family_cancer_any = c("0", "1", "missing"),
  age_group_score = c("<50", "50-54", "55-59", "60-64", "65-69", "70+"),
  bmi_group_score = c("18.5-23.9", "<18.5", "24.0-27.9", "28.0+")
)

FORMULA_M1 <- ~ age_ns1 + age_ns2 + age_ns3 + sex_female + smoking_category_f + bmi_ns1 + bmi_ns2 + bmi_ns3 + diabetes_phenotype_f + gall_diag + family_cancer_any_f
FORMULA_S1 <- ~ age_group_score_f + sex_female + smoking_category_f + bmi_group_score_f + diabetes_phenotype_f + gall_diag + family_cancer_any_f
RANGER_FEATURES <- c("age_years", "sex_female", "smoking_category_f", "bmi_imputed", "diabetes_phenotype_f", "gall_diag", "family_cancer_any_f")

write_progress <- function(phase, completed_units, total_units, current_label, status, note = "") {
  progress_dt <- data.table(
    timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
    phase = phase,
    completed_units = completed_units,
    total_units = total_units,
    current_label = current_label,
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
    region_is_urban = as.integer(region_is_urban),
    sex_female = as.integer(sex_female),
    smoking_category = as.integer(smoking_category),
    bmi_calc = as.numeric(bmi_calc),
    diabetes_phenotype = as.integer(diabetes_phenotype),
    random_glucose_x10 = as.numeric(random_glucose_x10),
    gall_diag = as.integer(gall_diag),
    family_cancer_any = as.character(family_cancer_any),
    followup_days = as.numeric(followup_days),
    event_status = as.integer(event_status),
    c25_event = as.integer(c25_event),
    event_within_5y = as.integer(event_within_5y),
    event_within_10y = as.integer(event_within_10y),
    age_years = as.numeric(age_years)
  )]
  dt[is.na(family_cancer_any) | family_cancer_any == "", family_cancer_any := "missing"]
  dt[]
}

fit_m1_preprocessor <- function(train_dt) {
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

apply_m1_preprocessor <- function(dt, preprocessor) {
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

build_m1_design <- function(transformed_dt) {
  mm <- model.matrix(FORMULA_M1, data = as.data.frame(transformed_dt))
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  colnames(mm) <- make.names(colnames(mm), unique = TRUE)
  mm
}

fit_score_preprocessor <- function(train_dt) {
  list(
    bmi_median = median(train_dt$bmi_calc, na.rm = TRUE)
  )
}

apply_score_preprocessor <- function(dt, preprocessor) {
  work_dt <- copy(dt)
  work_dt[, bmi_imputed := fifelse(is.na(bmi_calc), preprocessor$bmi_median, bmi_calc)]
  work_dt[, smoking_category_f := factor(as.character(smoking_category), levels = GLOBAL_LEVELS$smoking_category)]
  work_dt[, diabetes_phenotype_f := factor(as.character(diabetes_phenotype), levels = GLOBAL_LEVELS$diabetes_phenotype)]
  work_dt[, family_cancer_any_f := factor(as.character(family_cancer_any), levels = GLOBAL_LEVELS$family_cancer_any)]
  work_dt[, age_group_score_f := cut(
    age_years,
    breaks = c(-Inf, 50, 55, 60, 65, 70, Inf),
    right = FALSE,
    labels = GLOBAL_LEVELS$age_group_score
  )]
  work_dt[, bmi_group_score_f := cut(
    bmi_imputed,
    breaks = c(-Inf, 18.5, 24, 28, Inf),
    right = FALSE,
    labels = c("<18.5", "18.5-23.9", "24.0-27.9", "28.0+")
  )]
  work_dt[, bmi_group_score_f := factor(as.character(bmi_group_score_f), levels = GLOBAL_LEVELS$bmi_group_score)]
  work_dt[]
}

build_score_design <- function(transformed_dt) {
  mm <- model.matrix(FORMULA_S1, data = as.data.frame(transformed_dt))
  mm <- mm[, colnames(mm) != "(Intercept)", drop = FALSE]
  colnames(mm) <- make.names(colnames(mm), unique = TRUE)
  mm
}

prepare_ranger_frame <- function(dt, bmi_median) {
  work_dt <- copy(dt)
  work_dt[, bmi_imputed := fifelse(is.na(bmi_calc), bmi_median, bmi_calc)]
  work_dt[, smoking_category_f := factor(as.character(smoking_category), levels = GLOBAL_LEVELS$smoking_category)]
  work_dt[, diabetes_phenotype_f := factor(as.character(diabetes_phenotype), levels = GLOBAL_LEVELS$diabetes_phenotype)]
  work_dt[, family_cancer_any_f := factor(as.character(family_cancer_any), levels = GLOBAL_LEVELS$family_cancer_any)]
  work_dt[, event_interest := as.integer(event_status == 1)]
  as.data.frame(work_dt[, c("followup_days", "event_interest", RANGER_FEATURES), with = FALSE])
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
  metric_dt <- rbindlist(
    list(
      auc_dt[, .(times, metric, value)],
      brier_dt[, .(times, metric, value)]
    )
  )
  metric_dt[, `:=`(
    model = model_name,
    horizon = fifelse(abs(times - HORIZONS[["5_year"]]) < 1e-8, "5_year", "10_year")
  )]
  metric_dt[]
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
  result <- work_dt[
    ,
    .(
      participants = .N,
      predicted_mean = mean(get(risk_column)),
      observed_risk = estimate_cif_at_horizon(.SD, horizon_days)
    ),
    by = calibration_decile
  ]
  result[, `:=`(model = model_name, horizon = horizon_name)]
  result[]
}

make_risk_enrichment_table <- function(prediction_dt, risk_prefix, model_name) {
  thresholds <- c(0.01, 0.05, 0.10)
  results <- list()
  for (horizon_name in names(HORIZONS)) {
    risk_column <- paste0(risk_prefix, "_", horizon_name)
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

run_fastcrr_validation <- function(input_dt, analysis_name, pre_fit_fun, pre_apply_fun, design_fun, progress_phase, unit_start, unit_total) {
  input_digest <- unname(tools::md5sum(INPUT_PATH))
  regions <- sort(unique(input_dt$region_code))
  pooled_predictions <- vector("list", length(regions))
  fold_metrics <- vector("list", length(regions))

  for (i in seq_along(regions)) {
    held_out_region <- regions[[i]]
    write_progress(progress_phase, unit_start + i - 1, unit_total, held_out_region, "running", paste("Starting", analysis_name, "region", held_out_region))
    train_dt <- input_dt[region_code != held_out_region]
    valid_dt <- input_dt[region_code == held_out_region]

    preprocessor <- pre_fit_fun(train_dt)
    train_transformed <- pre_apply_fun(train_dt, preprocessor)
    valid_transformed <- pre_apply_fun(valid_dt, preprocessor)

    train_design <- design_fun(train_transformed)
    valid_design <- design_fun(valid_transformed)

    fit <- fit_fastcrr_model(train_transformed$followup_days, train_transformed$event_status, train_design)
    if (analysis_name=="simplified_score") {
      location <- file.path(PROJECT_ROOT,"results","private")
      dir.create(location,recursive=TRUE,showWarnings=FALSE)
      saveRDS(list(hash=input_digest,region=held_out_region,model=fit[c("coef","breslowJump")]),
              file.path(location,paste0("grouped_fit_",held_out_region,".rds")))
    }
    prediction_matrix <- predict_fastcrr_risk(fit, valid_design, HORIZONS)

    pred_dt <- data.table(
      csid = valid_dt$csid,
      region_code = valid_dt$region_code,
      followup_days = valid_dt$followup_days,
      event_status = valid_dt$event_status,
      age_years = valid_dt$age_years,
      sex_female = valid_dt$sex_female,
      region_is_urban = valid_dt$region_is_urban,
      diabetes_phenotype = valid_dt$diabetes_phenotype,
      risk_5_year = prediction_matrix[, "5_year"],
      risk_10_year = prediction_matrix[, "10_year"]
    )
    pooled_predictions[[i]] <- pred_dt
    fold_score <- score_single_model(valid_dt[, .(followup_days, event_status)], prediction_matrix, analysis_name)
    fold_score[, region_code := held_out_region]
    fold_metrics[[i]] <- fold_score
    write_progress(progress_phase, unit_start + i, unit_total, held_out_region, "running", paste("Completed", analysis_name, "region", held_out_region))
  }

  pooled_prediction_dt <- rbindlist(pooled_predictions)
  pooled_matrix <- as.matrix(pooled_prediction_dt[, .(risk_5_year, risk_10_year)])
  colnames(pooled_matrix) <- as.character(unname(HORIZONS))
  performance_dt <- score_single_model(pooled_prediction_dt[, .(followup_days, event_status)], pooled_matrix, analysis_name)
  calibration_dt <- make_calibration_table(pooled_prediction_dt, "risk_10_year", "10_year", analysis_name)
  enrichment_dt <- make_risk_enrichment_table(
    copy(pooled_prediction_dt)[, `:=`(tmp_5_year = risk_5_year, tmp_10_year = risk_10_year)],
    "tmp",
    analysis_name
  )

  list(
    performance = performance_dt,
    fold_metrics = rbindlist(fold_metrics),
    pooled_predictions = pooled_prediction_dt,
    calibration_10y = calibration_dt,
    enrichment = enrichment_dt
  )
}

run_ranger_validation <- function(input_dt, analysis_name, progress_phase, unit_start, unit_total) {
  regions <- sort(unique(input_dt$region_code))
  pooled_predictions <- vector("list", length(regions))
  fold_metrics <- vector("list", length(regions))

  folds_dir <- file.path(PROJECT_ROOT,"results","private","forest_folds")
  dir.create(folds_dir,recursive=TRUE,showWarnings=FALSE)
  fingerprint <- digest::digest(list(input=unname(tools::md5sum(INPUT_PATH)),
    implementation=body(run_ranger_validation),preparation=body(prepare_ranger_frame),
    features=RANGER_FEATURES,levels=GLOBAL_LEVELS,horizons=HORIZONS,threads=THREADS,
    versions=c(as.character(getRversion()),sapply(c("ranger","riskRegression","survival","data.table"),function(p)as.character(packageVersion(p))))),
    algo="sha256")
  for (i in seq_along(regions)) {
    held_out_region <- regions[[i]]
    write_progress(progress_phase, unit_start + i - 1, unit_total, held_out_region, "running", paste("Starting", analysis_name, "region", held_out_region))
    train_dt <- input_dt[region_code != held_out_region]
    valid_dt <- input_dt[region_code == held_out_region]

    cache_path <- file.path(folds_dir,paste0(fingerprint,"_",held_out_region,".rds"))
    if (file.exists(cache_path) && Sys.getenv("CKB_FRESH_FOREST")!="1") {
      pred_dt <- readRDS(cache_path)
      stopifnot(identical(pred_dt$csid,valid_dt$csid),all(pred_dt$region_code==held_out_region),
                identical(pred_dt$event_status,valid_dt$event_status),identical(pred_dt$followup_days,valid_dt$followup_days))
      prediction_matrix <- as.matrix(pred_dt[,.(risk_5_year,risk_10_year)])
      colnames(prediction_matrix) <- names(HORIZONS)
      message("Reused verified forest predictions in region ",held_out_region)
    } else {
      bmi_median <- median(train_dt$bmi_calc, na.rm = TRUE)
      train_frame <- prepare_ranger_frame(train_dt, bmi_median)
      valid_frame <- prepare_ranger_frame(valid_dt, bmi_median)

      ranger_fit <- ranger(
        formula = Surv(followup_days, event_interest) ~ .,
        data = train_frame,
        num.trees = 100,
        mtry = 3,
        min.node.size = 200,
        seed = 20260324 + i,
        num.threads = THREADS,
        importance = "none",
        respect.unordered.factors = "order",
        oob.error = FALSE,
        save.memory = TRUE
      )

      blocks <- split(seq_len(nrow(valid_frame)), ceiling(seq_len(nrow(valid_frame)) / 2048))
      prediction_matrix <- do.call(rbind, lapply(blocks, function(idx) {
        predictRisk(ranger_fit, newdata=valid_frame[idx,,drop=FALSE], times=unname(HORIZONS), num.threads=THREADS)
      }))
      colnames(prediction_matrix) <- names(HORIZONS)

      pred_dt <- data.table(
        csid = valid_dt$csid,
        region_code = valid_dt$region_code,
        followup_days = valid_dt$followup_days,
        event_status = valid_dt$event_status,
        risk_5_year = prediction_matrix[, "5_year"],
        risk_10_year = prediction_matrix[, "10_year"]
      )
      temp_path <- tempfile(tmpdir=folds_dir)
      saveRDS(pred_dt,temp_path,compress=FALSE)
      if (file.exists(cache_path)) file.remove(cache_path)
      stopifnot(file.rename(temp_path,cache_path))
      rm(ranger_fit,train_frame,valid_frame,blocks)
      invisible(gc())
    }
    pooled_predictions[[i]] <- pred_dt
    fold_score <- score_single_model(valid_dt[, .(followup_days, event_status)], prediction_matrix, analysis_name)
    fold_score[, region_code := held_out_region]
    fold_metrics[[i]] <- fold_score
    write_progress(progress_phase, unit_start + i, unit_total, held_out_region, "running", paste("Completed", analysis_name, "region", held_out_region))
  }

  pooled_prediction_dt <- rbindlist(pooled_predictions)
  pooled_matrix <- as.matrix(pooled_prediction_dt[, .(risk_5_year, risk_10_year)])
  colnames(pooled_matrix) <- as.character(unname(HORIZONS))
  performance_dt <- score_single_model(pooled_prediction_dt[, .(followup_days, event_status)], pooled_matrix, analysis_name)
  enrichment_dt <- make_risk_enrichment_table(
    copy(pooled_prediction_dt)[, `:=`(tmp_5_year = risk_5_year, tmp_10_year = risk_10_year)],
    "tmp",
    analysis_name
  )

  list(
    performance = performance_dt,
    fold_metrics = rbindlist(fold_metrics),
    pooled_predictions = pooled_prediction_dt,
    enrichment = enrichment_dt
  )
}

build_primary_sensitivity_row <- function(input_dt) {
  primary_performance <- fread(PRIMARY_PERFORMANCE_PATH)
  primary_calibration <- fread(PRIMARY_CALIBRATION_PATH)
  primary_decile10 <- primary_calibration[horizon == "10_year" & calibration_decile == 10]
  data.table(
    analysis = "primary",
    n = nrow(input_dt),
    c25_events = sum(input_dt$event_status == 1),
    auc_5_year = primary_performance[model == "M1" & horizon == "5_year" & metric == "AUC", value],
    auc_10_year = primary_performance[model == "M1" & horizon == "10_year" & metric == "AUC", value],
    brier_5_year = primary_performance[model == "M1" & horizon == "5_year" & metric == "Brier", value],
    brier_10_year = primary_performance[model == "M1" & horizon == "10_year" & metric == "Brier", value],
    top_decile_pred_10_year = primary_decile10$predicted_mean,
    top_decile_obs_10_year = primary_decile10$observed_risk,
    top_decile_pred_obs_ratio = primary_decile10$predicted_mean / primary_decile10$observed_risk
  )
}

make_sensitivity_summary_row <- function(analysis_name, input_dt, validation_result) {
  performance <- validation_result$performance
  decile10 <- validation_result$calibration_10y[calibration_decile == 10]
  data.table(
    analysis = analysis_name,
    n = nrow(input_dt),
    c25_events = sum(input_dt$event_status == 1),
    auc_5_year = performance[horizon == "5_year" & metric == "AUC", value],
    auc_10_year = performance[horizon == "10_year" & metric == "AUC", value],
    brier_5_year = performance[horizon == "5_year" & metric == "Brier", value],
    brier_10_year = performance[horizon == "10_year" & metric == "Brier", value],
    top_decile_pred_10_year = decile10$predicted_mean,
    top_decile_obs_10_year = decile10$observed_risk,
    top_decile_pred_obs_ratio = decile10$predicted_mean / decile10$observed_risk
  )
}

build_subgroup_summary <- function(input_dt, primary_predictions_dt) {
  prediction_subset_dt <- copy(primary_predictions_dt)[, .(
    csid,
    followup_days,
    event_status,
    risk_5_year = M1_5_year,
    risk_10_year = M1_10_year
  )]

  merged_dt <- merge(
    prediction_subset_dt,
    input_dt[, .(csid, age_years, sex_female, region_is_urban, diabetes_phenotype, random_glucose_x10)],
    by = "csid"
  )
  merged_dt[, age_group := fifelse(age_years >= 65, "age_ge_65", "age_lt_65")]
  merged_dt[, sex_group := fifelse(sex_female == 1, "female", "male")]
  merged_dt[, residence_group := fifelse(region_is_urban == 1, "urban", "rural")]
  merged_dt[, diabetes_group := fifelse(diabetes_phenotype == 0, "no_diabetes_or_hyperglycemia", "any_diabetes_or_hyperglycemia")]
  merged_dt[, baseline_glucose_group := fifelse(
    is.na(random_glucose_x10),
    NA_character_,
    fifelse(
      random_glucose_x10 < 78,
      "random_glucose_lt_7.8_mmol_L",
      fifelse(random_glucose_x10 < 111, "random_glucose_7.8_to_11.0_mmol_L", "random_glucose_ge_11.1_mmol_L")
    )
  )]

  subgroup_specs <- list(
    list(name = "age_group", column = "age_group"),
    list(name = "sex_group", column = "sex_group"),
    list(name = "residence_group", column = "residence_group"),
    list(name = "diabetes_group", column = "diabetes_group"),
    list(name = "baseline_glucose_group", column = "baseline_glucose_group")
  )

  results <- list()
  for (spec in subgroup_specs) {
    levels_vec <- unique(merged_dt[[spec$column]])
    levels_vec <- levels_vec[!is.na(levels_vec)]
    for (level_value in sort(levels_vec)) {
      subgroup_dt <- merged_dt[get(spec$column) == level_value]
      pred_matrix <- as.matrix(subgroup_dt[, .(risk_5_year, risk_10_year)])
      colnames(pred_matrix) <- as.character(unname(HORIZONS))
      score_dt <- score_single_model(subgroup_dt[, .(followup_days, event_status)], pred_matrix, "M1_subgroup")
      subgroup_overall_risk <- estimate_cif_at_horizon(subgroup_dt, HORIZONS[["10_year"]])
      selected_n <- max(1, ceiling(nrow(subgroup_dt) * 0.10))
      top_dt <- subgroup_dt[order(-risk_10_year)][seq_len(selected_n)]
      top_risk <- estimate_cif_at_horizon(top_dt, HORIZONS[["10_year"]])
      results[[length(results) + 1]] <- data.table(
        subgroup = spec$name,
        level = level_value,
        n = nrow(subgroup_dt),
        c25_events = sum(subgroup_dt$event_status == 1),
        auc_5_year = score_dt[horizon == "5_year" & metric == "AUC", value],
        auc_10_year = score_dt[horizon == "10_year" & metric == "AUC", value],
        overall_risk_10_year = subgroup_overall_risk,
        top10_observed_risk_10_year = top_risk,
        top10_enrichment_10_year = top_risk / subgroup_overall_risk
      )
    }
  }
  rbindlist(results)
}

build_simplified_points_table <- function(input_dt,fit=NULL) {
  preprocessor <- fit_score_preprocessor(input_dt)
  transformed_dt <- apply_score_preprocessor(input_dt, preprocessor)
  if (is.null(fit)) {
    design_matrix <- build_score_design(transformed_dt)
    fit <- fit_fastcrr_model(transformed_dt$followup_days, transformed_dt$event_status, design_matrix)
  }

  prototype <- data.table(
    age_group_score_f = factor("<50", levels = GLOBAL_LEVELS$age_group_score),
    sex_female = 0L,
    smoking_category_f = factor("1", levels = GLOBAL_LEVELS$smoking_category),
    bmi_group_score_f = factor("18.5-23.9", levels = GLOBAL_LEVELS$bmi_group_score),
    diabetes_phenotype_f = factor("0", levels = GLOBAL_LEVELS$diabetes_phenotype),
    gall_diag = 0L,
    family_cancer_any_f = factor("0", levels = GLOBAL_LEVELS$family_cancer_any)
  )
  baseline_design <- build_score_design(prototype)
  baseline_lp <- as.numeric(baseline_design %*% fit$coef)

  variable_levels <- list(
    age_group_score_f = GLOBAL_LEVELS$age_group_score,
    sex_female = c(0, 1),
    smoking_category_f = GLOBAL_LEVELS$smoking_category,
    bmi_group_score_f = GLOBAL_LEVELS$bmi_group_score,
    diabetes_phenotype_f = GLOBAL_LEVELS$diabetes_phenotype,
    gall_diag = c(0, 1),
    family_cancer_any_f = GLOBAL_LEVELS$family_cancer_any
  )

  rows <- list()
  for (variable_name in names(variable_levels)) {
    levels_vec <- variable_levels[[variable_name]]
    for (level_value in levels_vec) {
      candidate <- copy(prototype)
      if (variable_name %in% c("sex_female", "gall_diag")) {
        candidate[[variable_name]] <- as.integer(level_value)
      } else {
        candidate[[variable_name]] <- factor(as.character(level_value), levels = levels(candidate[[variable_name]]))
      }
      candidate_design <- build_score_design(candidate)
      lp_value <- as.numeric(candidate_design %*% fit$coef)
      rows[[length(rows) + 1]] <- data.table(
        variable = variable_name,
        level = as.character(level_value),
        coefficient_delta = lp_value - baseline_lp
      )
    }
  }
  points_dt <- rbindlist(rows)
  points_dt[, shifted_delta := coefficient_delta - min(coefficient_delta), by = variable]
  positive_min <- points_dt[shifted_delta > 0, min(shifted_delta)]
  if (!is.finite(positive_min)) {
    positive_min <- 1
  }
  points_dt[, points := round(shifted_delta / positive_min)]
  points_dt[]
}

plot_sensitivity_top_decile <- function(sensitivity_dt) {
  figure_path <- file.path(STAGE3_FIGURE_DIR, "figure_sensitivity_top_decile_10_year.tiff")
  work_dt <- copy(sensitivity_dt)
  y_max <- max(work_dt$top_decile_pred_10_year, work_dt$top_decile_obs_10_year, na.rm = TRUE)

  tiff(filename = figure_path, width = 2200, height = 1600, res = 300, compression = "lzw")
  par(mar = c(5, 6, 3, 2))
  mids <- barplot(
    rbind(work_dt$top_decile_pred_10_year, work_dt$top_decile_obs_10_year),
    beside = TRUE,
    col = c("#bc4749", "#0b6e4f"),
    ylim = c(0, y_max * 1.15),
    names.arg = work_dt$analysis,
    ylab = "10-year risk in highest decile",
    main = "Predicted vs observed 10-year risk in highest M1 decile"
  )
  legend("topright", legend = c("Predicted", "Observed"), fill = c("#bc4749", "#0b6e4f"), bty = "n")
  dev.off()
}

plot_stage3_model_comparison <- function(model_comparison_dt) {
  figure_path <- file.path(STAGE3_FIGURE_DIR, "figure_model_comparison_10_year.tiff")
  work_dt <- model_comparison_dt[metric == "AUC" & horizon == "10_year"]
  tiff(filename = figure_path, width = 1800, height = 1500, res = 300, compression = "lzw")
  par(mar = c(5, 8, 3, 2))
  barplot(
    height = work_dt$value,
    names.arg = work_dt$model,
    horiz = TRUE,
    las = 1,
    col = "#457b9d",
    xlab = "10-year AUC",
    main = "Stage 3 model comparison"
  )
  dev.off()
}

main <- function() {
  input_dt <- read_input_data(INPUT_PATH)
  primary_predictions_dt <- fread(PRIMARY_PREDICTIONS_PATH)

  if (ANALYSIS_MODE == "subgroup_only") {
    subgroup_dt <- build_subgroup_summary(input_dt, primary_predictions_dt)
    fwrite(subgroup_dt, file.path(STAGE3_CSV_DIR, "subgroup_performance.csv"))
    fwrite(subgroup_dt, file.path(STAGE3_TABLE_DIR, "table_subgroup_performance.csv"))
    write_progress("subgroup", 1, 1, "", "completed", "Subgroup-only analysis completed")
    return(invisible(NULL))
  }

  total_units <- 41
  write_progress("additional_analyses", 0, total_units, "", "running", "Additional analyses started")

  primary_row <- build_primary_sensitivity_row(input_dt)

  exclude_1y_dt <- input_dt[!(event_status == 1 & followup_days <= 365.25)]
  sensitivity_1y <- run_fastcrr_validation(
    exclude_1y_dt,
    "exclude_1_year",
    fit_m1_preprocessor,
    apply_m1_preprocessor,
    build_m1_design,
    "sensitivity_1y",
    0,
    total_units
  )

  exclude_3y_dt <- input_dt[!(event_status == 1 & followup_days <= 3 * 365.25)]
  sensitivity_3y <- run_fastcrr_validation(
    exclude_3y_dt,
    "exclude_3_year",
    fit_m1_preprocessor,
    apply_m1_preprocessor,
    build_m1_design,
    "sensitivity_3y",
    10,
    total_units
  )

  sensitivity_summary_dt <- rbindlist(list(
    primary_row,
    make_sensitivity_summary_row("exclude_1_year", exclude_1y_dt, sensitivity_1y),
    make_sensitivity_summary_row("exclude_3_year", exclude_3y_dt, sensitivity_3y)
  ), fill = TRUE)
  sensitivity_top_decile_dt <- rbindlist(list(
    sensitivity_1y$calibration_10y[, analysis := "exclude_1_year"],
    sensitivity_3y$calibration_10y[, analysis := "exclude_3_year"]
  ))

  fwrite(sensitivity_summary_dt, file.path(STAGE3_CSV_DIR, "sensitivity_summary.csv"))
  fwrite(sensitivity_top_decile_dt, file.path(STAGE3_CSV_DIR, "sensitivity_calibration.csv"))
  fwrite(sensitivity_summary_dt, file.path(STAGE3_TABLE_DIR, "table_sensitivity_summary.csv"))
  write_progress("subgroup", 20, total_units, "", "running", "Sensitivity outputs written")

  subgroup_dt <- build_subgroup_summary(input_dt, primary_predictions_dt)
  fwrite(subgroup_dt, file.path(STAGE3_CSV_DIR, "subgroup_performance.csv"))
  fwrite(subgroup_dt, file.path(STAGE3_TABLE_DIR, "table_subgroup_performance.csv"))
  write_progress("simplified_score", 21, total_units, "", "running", "Subgroup outputs written")

  simplified_result <- run_fastcrr_validation(
    input_dt,
    "simplified_score",
    fit_score_preprocessor,
    apply_score_preprocessor,
    build_score_design,
    "simplified_score",
    21,
    total_units
  )
  points_dt <- build_simplified_points_table(input_dt)
  simplified_enrichment_dt <- simplified_result$enrichment
  fwrite(simplified_result$performance, file.path(STAGE3_CSV_DIR, "simplified_score_performance.csv"))
  fwrite(points_dt, file.path(STAGE3_CSV_DIR, "simplified_score_points.csv"))
  fwrite(simplified_enrichment_dt, file.path(STAGE3_CSV_DIR, "simplified_score_risk_enrichment.csv"))
  fwrite(points_dt, file.path(STAGE3_TABLE_DIR, "table_simplified_score_points.csv"))
  write_progress("ranger_ml", 31, total_units, "", "running", "Simplified score outputs written")

  ranger_result <- run_ranger_validation(
    input_dt,
    "ranger_survival_forest",
    "ranger_ml",
    31,
    total_units
  )
  fwrite(ranger_result$pooled_predictions, file.path(STAGE3_CSV_DIR, "forest_predictions.csv"))
  ranger_result$pooled_predictions <- NULL
  ml_enrichment_dt <- ranger_result$enrichment
  fwrite(ranger_result$performance, file.path(STAGE3_CSV_DIR, "ranger_performance.csv"))
  fwrite(ml_enrichment_dt, file.path(STAGE3_CSV_DIR, "ranger_risk_enrichment.csv"))

  model_comparison_dt <- rbindlist(list(
    fread(PRIMARY_PERFORMANCE_PATH)[model == "M1"][, .(model = "M1_primary", horizon, metric, value)],
    simplified_result$performance[, .(model = "simplified_score", horizon, metric, value)],
    ranger_result$performance[, .(model = "ranger_survival_forest", horizon, metric, value)]
  ))
  fwrite(model_comparison_dt, file.path(STAGE3_CSV_DIR, "model_comparison.csv"))
  fwrite(model_comparison_dt, file.path(STAGE3_TABLE_DIR, "table_model_comparison.csv"))

  plot_sensitivity_top_decile(sensitivity_summary_dt)
  plot_stage3_model_comparison(model_comparison_dt)

  write_progress("additional_analyses", total_units, total_units, "", "completed", "Additional analyses completed")
}

main()
