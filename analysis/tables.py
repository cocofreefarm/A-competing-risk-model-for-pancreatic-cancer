from pathlib import Path
import sys
from importlib.metadata import version
import numpy as np
import pandas as pd

RESULT = Path("results")
OUT = RESULT / "revision"
TABLES = OUT / "tables"
TABLES.mkdir(exist_ok=True)
performance = pd.read_csv(OUT / "performance.csv")
pooled = performance.query("scope=='pooled'")
archive = pd.read_csv(RESULT / "csv/model_performance.csv")
comparators = archive.query("model in ['C1','C2']").copy()
comparators["years"] = comparators.horizon.str.split("_").str[0].astype(int)
pd.concat(
    [pooled[pooled.model.isin(["C0", "M1", "M1-C0", "Null"])], comparators], ignore_index=True
).to_csv(TABLES / "Table2_PrimaryModels.csv", index=False)
pooled[pooled.model.isin(["C0", "M1", "integer", "Forest", "M1-Forest", "M1-integer"])].assign(
    prediction_target=lambda d: np.where(
        d.model.eq("Forest"),
        "Survival forest treating competing deaths as censored",
        np.where(
            d.model.str.startswith("M1-"),
            "Paired difference in held-out discrimination",
            "Competing-risk probability",
        ),
    )
).to_csv(TABLES / "Table3_GeographicValidation.csv", index=False)
for inp, name in [
    ("integer_points", "Table4_IntegerPoints"),
    ("integer_risk_lookup", "Table4_TotalToRisk"),
    ("apparent_update", "Table5_ModelUpdate"),
    ("enrichment_display", "S4_RiskGroups"),
    ("early_case_sensitivity", "S7_EarlyCases"),
    ("older_region_support", "S8_OlderSupport"),
    ("regional_meta", "RegionalRandomEffects"),
    ("decision_selected_thresholds", "NetBenefitThresholds"),
]:
    pd.read_csv(OUT / (inp + ".csv")).to_csv(TABLES / (name + ".csv"), index=False)
performance.query("scope=='age'").to_csv(TABLES / "S8_OlderValidation.csv", index=False)
performance.query("scope=='region'").to_csv(TABLES / "RegionalValidation.csv", index=False)
risk = pd.read_csv(OUT / "enrichment.csv")
keys = ["scope", "group", "years", "fraction"]
m1 = risk.query("model=='M1'")
c0 = risk.query("model=='C0'")
pairs = m1.merge(c0, on=keys, suffixes=("_M1", "_C0"), validate="one_to_one")
for measure in ("cases", "case_capture", "observed", "enrichment", "number_to_assess"):
    pairs["difference_" + measure] = pairs[measure + "_M1"] - pairs[measure + "_C0"]
pairs[
    keys
    + [
        "selected_n_M1",
        "cases_M1",
        "cases_C0",
        "difference_cases",
        "difference_case_capture",
        "difference_observed",
        "difference_enrichment",
        "difference_number_to_assess",
    ]
].to_csv(OUT / "risk_group_differences.csv", index=False)
legacy = pd.read_csv(RESULT / "csv/simplified_score_performance.csv")
legacy["years"] = legacy.horizon.str.split("_").str[0].astype(int)
integer = pooled.query("model=='integer' and metric in ['AUC','Brier']")
comparison = integer.merge(
    legacy, on=["years", "metric"], suffixes=("_integer", "_grouped"), validate="one_to_one"
)
comparison["difference"] = comparison.value_integer - comparison.value_grouped
comparison[
    ["years", "metric", "value_grouped", "value_integer", "lower", "upper", "difference"]
].to_csv(OUT / "integer_vs_grouped_coefficients.csv", index=False)
protocol = [
    ("validation", "One held-out study region per participant; training in the other nine"),
    (
        "confidence_intervals",
        "999 paired participant bootstrap resamples within region at fixed held-out predictions; percentile endpoints; marginal censoring distribution re-estimated",
    ),
    (
        "calibration_slope",
        "IPCW complementary log-log regression with intercept at each horizon; first-order one-step bootstrap interval",
    ),
    (
        "AUC_controls",
        "Alive and event-free beyond the horizon or competing death before or at the horizon",
    ),
    ("Brier", "Marginal IPCW. Scaled Brier = 1 - Brier / intercept-only Aalen-Johansen Brier"),
    ("O_E", "Observed Aalen-Johansen cumulative incidence / mean predicted probability"),
    (
        "NRI_and_IDI",
        "Continuous NRI and discrimination-slope change with horizon-specific IPCW. Ties count as zero",
    ),
    ("P_values", "Two-sided centered paired bootstrap tests; minimum attainable p = 0.001"),
    (
        "high_risk",
        "Exact ceiling of n times fraction. Outcome-independent seeded order resolves ties for the integer score. Case capture is the proportion of recorded horizon cases; separate CIF-adjusted capture is also supplied",
    ),
    (
        "number_to_assess",
        "1 / observed group cumulative incidence; future cases covered in a risk-stratification scenario",
    ),
    (
        "DCA",
        "First-stage assessment scenario. Net benefit = IPCW true positives/n - IPCW false positives/n times threshold odds; bands are pointwise",
    ),
    (
        "forest",
        "Original ranger cause-specific survival forest; 100 trees; mtry 3; terminal node minimum 200; seed 20260324 plus fold index",
    ),
    (
        "older_group",
        "Original and exploratory models evaluated only in held-out participants aged at least 65; updating and refitting use nine training regions",
    ),
    (
        "region_meta",
        "REML; logit AUC, log O/E, raw calibration slope and paired AUC difference. t-based intervals with k-1 and k-2 degrees of freedom for summary and prediction",
    ),
    (
        "update",
        "All-population 10-year isotonic recalibration uses the same data for fitting and assessment; original M1 supplies geographic validation",
    ),
    (
        "wald",
        "Full-cohort Fine-Gray model; participant sandwich with censoring-distribution influence. All coefficients for the five additional predictors are tested jointly",
    ),
    (
        "historical_intervals",
        "Archived model scripts use conf.int=FALSE. Turning on the installed riskRegression analytic intervals does not recover the four published intervals. The archived calculation remains unidentified; revised intervals use paired resampling of held-out predictions",
    ),
    (
        "endpoint",
        "First recorded pancreatic cancer flag supplied in the CKB extract, C25_oinc, and its endpoint date C25_oinc_data; underlying source records and pathology are outside this extract",
    ),
]
pd.DataFrame(protocol, columns=["item", "method"]).to_csv(OUT / "methods.csv", index=False)
pd.DataFrame(
    [("Python", sys.version.split()[0])]
    + [(p, version(p)) for p in ("pandas", "numpy", "scipy", "matplotlib", "Pillow", "numba")],
    columns=["package", "installed"],
).to_csv(RESULT / "control/python_versions.csv", index=False)
