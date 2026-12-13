predict_m1 <- function(data, specification) {
  s <- if (is.character(specification)) read.csv(specification) else specification
  beta <- with(s[s$model == "M1" & s$component == "coefficient", ], setNames(coefficient, term))
  z <- with(s[s$component == "prediction_parameter", ], setNames(value, term))
  stopifnot(length(beta) == 16L, length(z) == 11L, all(is.finite(c(beta, z))))
  basis <- function(x, key) {
    b <- splines::ns(x, knots = z[paste0(key, c("_knot1", "_knot2"))],
                      Boundary.knots = z[paste0(key, c("_min", "_max"))])
    colnames(b) <- paste0(key, "_ns", 1:3)
    b
  }
  d <- data
  d$bmi_calc[is.na(d$bmi_calc)] <- z[["bmi_median"]]
  family <- as.character(d$family_cancer_any)
  family[is.na(family) | family == ""] <- "missing"
  stopifnot(all(d$smoking_category %in% 1:4), all(d$sex_female %in% 0:1),
            all(d$diabetes_phenotype %in% 0:3), all(d$gall_diag %in% 0:1),
            all(family %in% c("0", "1", "missing")), all(is.finite(d$age_years)),
            all(is.finite(d$bmi_calc)))
  x <- cbind(basis(d$age_years, "age"), basis(d$bmi_calc, "bmi"),
             sex_female = as.numeric(as.character(d$sex_female)),
             smoking_category_f2 = d$smoking_category == 2,
             smoking_category_f3 = d$smoking_category == 3,
             smoking_category_f4 = d$smoking_category == 4,
             diabetes_phenotype_f1 = d$diabetes_phenotype == 1,
             diabetes_phenotype_f2 = d$diabetes_phenotype == 2,
             diabetes_phenotype_f3 = d$diabetes_phenotype == 3,
             gall_diag = as.numeric(as.character(d$gall_diag)),
             family_cancer_any_f1 = family == "1", family_cancer_any_fmissing = family == "missing")
  lp <- drop(x[, names(beta), drop = FALSE] %*% beta)
  data.frame(risk_5_year = -expm1(-z[["H0_5_year"]] * exp(lp)),
             risk_10_year = -expm1(-z[["H0_10_year"]] * exp(lp)))
}
