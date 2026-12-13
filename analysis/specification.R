here <- dirname(normalizePath(Sys.getenv("CKB_ANALYSIS_SCRIPT")))
source(file.path(here, "predict_m1.R"))
expressions <- parse(file.path(here, "run_primary_models.R"))
stopifnot(identical(expressions[[length(expressions)]], quote(main())))
p <- new.env(parent = globalenv())
for (expr in head(expressions, -1)) eval(expr, p)
d <- p$read_input_data(p$INPUT_PATH)
pre <- p$fit_preprocessor(d)
x <- p$make_model_matrix(p$FORMULA_M1, as.data.frame(p$apply_preprocessor(d, pre)))
fit <- p$fit_fastcrr_model(d$followup_days, d$event_status, x)
coef <- fread(file.path(p$RESULTS_CSV_DIR, "model_coefficients.csv"))
stopifnot(identical(colnames(x), coef[model == "M1", term]),
          max(abs(coef[model == "M1", coefficient] - fit$coef)) < 1e-8)
coef[, component := "coefficient"]
jump <- fit$breslowJump
h <- cumsum(jump$jump)[findInterval(p$HORIZONS, jump$time)]
par <- data.table(model = "M1", component = "prediction_parameter",
                  term = c("age_knot1", "age_knot2", "age_min", "age_max",
                           "bmi_knot1", "bmi_knot2", "bmi_min", "bmi_max",
                           "bmi_median", "H0_5_year", "H0_10_year"),
                  value = c(pre$age_knots, pre$age_boundary, pre$bmi_knots,
                            pre$bmi_boundary, pre$bmi_median, h))
data <- rbindlist(list(coef, par), fill = TRUE, use.names = TRUE)
setcolorder(data, c("model", "component", "term", "coefficient", "value"))
folder <- file.path("results", "revision", "supporting")
dir.create(folder, recursive = TRUE, showWarnings = FALSE)
target <- file.path(folder, "S3_Table.csv")
fwrite(data, target)
expected <- p$predict_fastcrr_risk(fit, x, p$HORIZONS)
actual <- as.matrix(predict_m1(as.data.frame(d), target))
err <- max(abs(expected - actual))
message("Full-cohort predictions checked at two horizons, n = ", nrow(d), ", max error = ", err)
stopifnot(identical(dim(expected), dim(actual)), err < 1e-10)
