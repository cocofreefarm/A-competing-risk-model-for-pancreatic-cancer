from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path

import numpy as np
import pandas as pd


RAW_COLUMNS = [
    "csid",
    "study_date",
    "age_at_study_date_x100",
    "is_female",
    "region_code",
    "region_is_urban",
    "open_access_censoring_date",
    "open_access_censoring_reason",
    "highest_education",
    "household_income",
    "alcohol_category",
    "smoking_category",
    "bmi_calc",
    "waist_hip_ratio",
    "has_diabetes",
    "diabetes_diag",
    "diabetes_diag_age",
    "random_glucose_x10",
    "gall_diag",
    "mother_cancer",
    "father_cancer",
    "siblings_cancer",
    "children_cancer",
    "met",
    "diet_freq_fresh_fruit",
    "hypertension_diag",
    "cirrhosis_hep_diag",
    "peptic_ulcer_diag",
    "kidney_dis_diag",
    "cancer_diag",
    "cancer_now",
    "cancer_site",
    "C25_oinc",
    "C25_oinc_data",
]

CONTINUOUS_VARS = [
    "age_years",
    "bmi_calc",
    "waist_hip_ratio",
    "met",
    "random_glucose_x10",
    "followup_days",
]

CATEGORICAL_REVIEW_VARS = [
    "smoking_category",
    "alcohol_category",
    "diabetes_phenotype",
    "highest_education",
    "household_income",
    "diet_freq_fresh_fruit",
    "family_cancer_any",
    "gall_diag",
    "hypertension_diag",
    "cirrhosis_hep_diag",
    "peptic_ulcer_diag",
    "kidney_dis_diag",
]

BASELINE_TABLE_VARS = [
    "age_years",
    "sex_female",
    "region_is_urban",
    "smoking_category",
    "alcohol_category",
    "bmi_calc",
    "waist_hip_ratio",
    "diabetes_phenotype",
    "random_glucose_x10",
    "gall_diag",
    "family_cancer_any",
    "highest_education",
    "household_income",
    "met",
    "diet_freq_fresh_fruit",
    "hypertension_diag",
    "cirrhosis_hep_diag",
    "peptic_ulcer_diag",
    "kidney_dis_diag",
]

TABLE1_SPECS = [
    {"variable": "age_years", "label": "Age, years", "type": "continuous"},
    {
        "variable": "sex_female",
        "label": "Sex",
        "type": "categorical",
        "levels": [0, 1],
        "level_labels": {0: "Male", 1: "Female"},
    },
    {
        "variable": "region_is_urban",
        "label": "Residence",
        "type": "categorical",
        "levels": [0, 1],
        "level_labels": {0: "Rural", 1: "Urban"},
    },
    {
        "variable": "smoking_category",
        "label": "Smoking status",
        "type": "categorical",
        "levels": [1, 2, 3, 4],
        "level_labels": {
            1: "Never smoker",
            2: "Occasional smoker",
            3: "Former regular smoker",
            4: "Current smoker",
        },
    },
    {"variable": "bmi_calc", "label": "Body mass index, kg/m^2", "type": "continuous"},
    {
        "variable": "diabetes_phenotype",
        "label": "Diabetes phenotype",
        "type": "categorical",
        "levels": [0, 1, 2, 3],
        "level_labels": {
            0: "No diabetes or hyperglycemia",
            1: "Biochemical hyperglycemia without diagnosis",
            2: "Diagnosed diabetes <5 years",
            3: "Diagnosed diabetes >=5 years or unknown duration",
        },
    },
    {
        "variable": "random_glucose_x10",
        "label": "Random blood glucose, mmol/L",
        "type": "continuous",
        "transform": lambda s: s / 10.0,
    },
    {
        "variable": "gall_diag",
        "label": "Gallbladder disease history",
        "type": "categorical",
        "levels": [0, 1],
        "level_labels": {0: "No", 1: "Yes"},
    },
    {
        "variable": "family_cancer_any",
        "label": "First-degree family history of cancer",
        "type": "categorical",
        "levels": [0, 1, "missing"],
        "level_labels": {0: "No", 1: "Yes", "missing": "Missing"},
    },
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Build analysis cohort datasets and audit outputs.")
    parser.add_argument(
        "--project-root",
        type=Path,
        default=Path(__file__).resolve().parents[2],
        help="Project root directory.",
    )
    return parser.parse_args()


def ensure_directories(project_root: Path) -> dict[str, Path]:
    paths = {
        "raw": Path(os.environ.get("CKB_RAW_DIR", project_root / "data" / "raw")),
        "clean": project_root / "data" / "clean",
        "intermediate": project_root / "data" / "intermediate",
        "results_csv": project_root / "results" / "csv",
        "results_tables": project_root / "results" / "tables",
        "results_figures": project_root / "results" / "figures",

    }
    for path in paths.values():
        path.mkdir(parents=True, exist_ok=True)
    return paths


def load_region_lookup(value_definitions_path: Path) -> pd.DataFrame:
    rows: list[dict[str, str | int]] = []
    with value_definitions_path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        for row in reader:
            if row["value_type"] != "region_code":
                continue
            rows.append(
                {
                    "region_code": int(row["value"]),
                    "region_name": row["definition"],
                }
            )

    region_lookup = pd.DataFrame(rows).sort_values("region_code").reset_index(drop=True)
    region_lookup["region_index"] = np.arange(1, len(region_lookup) + 1)
    return region_lookup.loc[:, ["region_index", "region_code", "region_name"]]


def load_raw_dataset(raw_path: Path) -> pd.DataFrame:
    return pd.read_csv(raw_path, usecols=RAW_COLUMNS, low_memory=False)


def remove_duplicate_participants(df: pd.DataFrame) -> tuple[pd.DataFrame, int]:
    duplicate_count = int(df["csid"].duplicated(keep="first").sum())
    deduped = df.drop_duplicates(subset=["csid"], keep="first").copy()
    return deduped, duplicate_count


def derive_family_cancer_any(df: pd.DataFrame) -> pd.Series:
    relatives = df[["mother_cancer", "father_cancer", "siblings_cancer", "children_cancer"]]
    any_positive = relatives.fillna(0).gt(0).any(axis=1)
    fully_observed_zero = relatives.notna().all(axis=1) & relatives.fillna(0).eq(0).all(axis=1)
    result = pd.Series(pd.NA, index=df.index, dtype="Int64")
    result.loc[any_positive] = 1
    result.loc[fully_observed_zero] = 0
    return result


def derive_diabetes_phenotype(df: pd.DataFrame) -> pd.Series:
    age_years = df["age_at_study_date_x100"] / 100.0
    diabetes_duration = age_years - df["diabetes_diag_age"]
    phenotype = pd.Series(0, index=df.index, dtype="Int64")

    biochemical_hyperglycemia = df["diabetes_diag"].eq(0) & df["has_diabetes"].eq(1)
    phenotype.loc[biochemical_hyperglycemia] = 1

    diagnosed_diabetes = df["diabetes_diag"].eq(1)
    phenotype.loc[diagnosed_diabetes & diabetes_duration.lt(5)] = 2
    phenotype.loc[diagnosed_diabetes & ~diabetes_duration.lt(5)] = 3
    return phenotype


def derive_analysis_cohort(
    df: pd.DataFrame,
    region_lookup: pd.DataFrame,
) -> tuple[pd.DataFrame, dict[str, int | float]]:
    df = df.copy()

    for column in ["study_date", "open_access_censoring_date", "C25_oinc_data"]:
        df[column] = pd.to_datetime(df[column], utc=True)

    baseline_cancer = (
        df["cancer_diag"].fillna(0).eq(1)
        | df["cancer_now"].fillna(0).eq(1)
        | df["cancer_site"].notna()
    )
    excluded_baseline_cancer = int(baseline_cancer.sum())
    df = df.loc[~baseline_cancer].copy()

    df["age_years"] = df["age_at_study_date_x100"] / 100.0
    df["sex_female"] = df["is_female"].astype("Int64")
    df["followup_end_date"] = df["C25_oinc_data"]
    df["followup_days"] = (df["followup_end_date"] - df["study_date"]).dt.total_seconds() / 86400.0
    excluded_non_positive_followup = int(df["followup_days"].le(0).sum())
    df = df.loc[df["followup_days"] > 0].copy()

    df["c25_event"] = df["C25_oinc"].astype("Int64")
    df["event_status"] = 0
    df.loc[df["c25_event"].eq(1), "event_status"] = 1
    df.loc[df["c25_event"].eq(0) & df["open_access_censoring_reason"].eq("Dead"), "event_status"] = 2
    df["event_status"] = df["event_status"].astype("Int64")

    df["event_within_5y"] = (
        df["c25_event"].eq(1) & df["followup_days"].le(5 * 365.25)
    ).astype("Int64")
    df["event_within_10y"] = (
        df["c25_event"].eq(1) & df["followup_days"].le(10 * 365.25)
    ).astype("Int64")

    df["family_cancer_any"] = derive_family_cancer_any(df)
    df["diabetes_phenotype"] = derive_diabetes_phenotype(df)
    df = df.merge(region_lookup, on="region_code", how="left", validate="many_to_one")

    analysis_columns = [
        "csid",
        "study_date",
        "followup_end_date",
        "followup_days",
        "event_status",
        "c25_event",
        "event_within_5y",
        "event_within_10y",
        "open_access_censoring_reason",
        "age_years",
        "sex_female",
        "region_index",
        "region_code",
        "region_name",
        "region_is_urban",
        "smoking_category",
        "alcohol_category",
        "bmi_calc",
        "waist_hip_ratio",
        "has_diabetes",
        "diabetes_diag",
        "diabetes_diag_age",
        "random_glucose_x10",
        "diabetes_phenotype",
        "gall_diag",
        "mother_cancer",
        "father_cancer",
        "siblings_cancer",
        "children_cancer",
        "family_cancer_any",
        "highest_education",
        "household_income",
        "met",
        "diet_freq_fresh_fruit",
        "hypertension_diag",
        "cirrhosis_hep_diag",
        "peptic_ulcer_diag",
        "kidney_dis_diag",
    ]
    analysis = df.loc[:, analysis_columns].copy()
    analysis = analysis.sort_values("csid").reset_index(drop=True)

    metrics = {
        "excluded_baseline_cancer": excluded_baseline_cancer,
        "excluded_non_positive_followup": excluded_non_positive_followup,
    }
    return analysis, metrics


def make_overview(raw_n: int, duplicate_n: int, cohort: pd.DataFrame, metrics: dict[str, int | float]) -> pd.DataFrame:
    age65 = cohort.loc[cohort["age_years"] >= 65].copy()
    overview = pd.DataFrame(
        {
            "metric": [
                "raw_rows",
                "removed_duplicate_participants",
                "rows_after_deduplication",
                "excluded_baseline_cancer",
                "excluded_non_positive_followup",
                "final_primary_cohort",
                "final_primary_c25_events",
                "final_primary_competing_deaths",
                "final_primary_censored",
                "final_age_ge_65",
                "final_age_ge_65_c25_events",
                "median_followup_days_primary",
                "median_followup_days_age_ge_65",
            ],
            "value": [
                raw_n,
                duplicate_n,
                raw_n - duplicate_n,
                metrics["excluded_baseline_cancer"],
                metrics["excluded_non_positive_followup"],
                len(cohort),
                int(cohort["event_status"].eq(1).sum()),
                int(cohort["event_status"].eq(2).sum()),
                int(cohort["event_status"].eq(0).sum()),
                len(age65),
                int(age65["event_status"].eq(1).sum()),
                cohort["followup_days"].median(),
                age65["followup_days"].median(),
            ],
        }
    )
    return overview


def make_flow(raw_n: int, duplicate_n: int, cohort: pd.DataFrame, metrics: dict[str, int | float]) -> pd.DataFrame:
    rows_after_dedup = raw_n - duplicate_n
    final_n = len(cohort)
    return pd.DataFrame(
        {
            "step": [
                "Raw rows",
                "Removed duplicate participants",
                "Rows after deduplication",
                "Excluded baseline cancer",
                "Excluded non-positive follow-up",
                "Final primary cohort",
            ],
            "n": [
                raw_n,
                duplicate_n,
                rows_after_dedup,
                metrics["excluded_baseline_cancer"],
                metrics["excluded_non_positive_followup"],
                final_n,
            ],
        }
    )


def make_followup_summary(cohort: pd.DataFrame) -> pd.DataFrame:
    age65 = cohort.loc[cohort["age_years"] >= 65]
    summaries = []
    for cohort_name, frame in [("primary", cohort), ("age_ge_65", age65)]:
        summaries.append(
            {
                "cohort": cohort_name,
                "n": len(frame),
                "median_days": frame["followup_days"].median(),
                "q1_days": frame["followup_days"].quantile(0.25),
                "q3_days": frame["followup_days"].quantile(0.75),
                "max_days": frame["followup_days"].max(),
                "c25_events_5y": int(frame["event_within_5y"].sum()),
                "c25_events_10y": int(frame["event_within_10y"].sum()),
                "all_c25_events": int(frame["event_status"].eq(1).sum()),
            }
        )
    return pd.DataFrame(summaries)


def make_region_summary(cohort: pd.DataFrame) -> pd.DataFrame:
    summary = (
        cohort.groupby(["region_index", "region_code", "region_name"], dropna=False)
        .agg(
            participants=("csid", "size"),
            c25_events=("event_status", lambda s: int((s == 1).sum())),
            competing_deaths=("event_status", lambda s: int((s == 2).sum())),
            censored=("event_status", lambda s: int((s == 0).sum())),
            median_followup_days=("followup_days", "median"),
        )
        .reset_index()
        .sort_values("region_index")
    )
    return summary


def make_missingness_summary(cohort: pd.DataFrame) -> pd.DataFrame:
    records = []
    for column in cohort.columns:
        records.append(
            {
                "variable": column,
                "n_missing": int(cohort[column].isna().sum()),
                "pct_missing": float(cohort[column].isna().mean() * 100.0),
            }
        )
    return pd.DataFrame(records).sort_values(["pct_missing", "variable"], ascending=[False, True])


def make_category_review(cohort: pd.DataFrame) -> pd.DataFrame:
    parts = []
    for variable in CATEGORICAL_REVIEW_VARS:
        frame = cohort[[variable, "c25_event"]].copy()
        frame[variable] = frame[variable].astype("string").fillna("missing")
        summary = (
            frame.groupby(variable, dropna=False)
            .agg(
                participants=("c25_event", "size"),
                c25_events=("c25_event", "sum"),
            )
            .reset_index()
            .rename(columns={variable: "level"})
        )
        summary["variable"] = variable
        summary["event_rate_pct"] = summary["c25_events"] / summary["participants"] * 100.0
        parts.append(summary)
    return (
        pd.concat(parts, ignore_index=True)
        .loc[:, ["variable", "level", "participants", "c25_events", "event_rate_pct"]]
        .sort_values(["variable", "level"])
        .reset_index(drop=True)
    )


def summarize_continuous(series: pd.Series) -> str:
    clean = series.dropna()
    if clean.empty:
        return "NA"
    median = clean.median()
    q1 = clean.quantile(0.25)
    q3 = clean.quantile(0.75)
    return f"{median:.2f} [{q1:.2f}, {q3:.2f}]"


def summarize_categorical(series: pd.Series) -> dict[str, str]:
    frame = series.astype("string").fillna("missing")
    counts = frame.value_counts(dropna=False).sort_index()
    total = len(frame)
    return {level: f"{count} ({count / total * 100.0:.2f}%)" for level, count in counts.items()}


def make_baseline_table(cohort: pd.DataFrame) -> pd.DataFrame:
    event = cohort["c25_event"].eq(1)
    non_event = cohort["c25_event"].eq(0)
    rows: list[dict[str, str]] = []

    for spec in TABLE1_SPECS:
        variable = spec["variable"]
        label = spec["label"]
        transform = spec.get("transform", lambda s: s)
        overall_series = transform(cohort[variable])
        non_event_series = transform(cohort.loc[non_event, variable])
        event_series = transform(cohort.loc[event, variable])

        if spec["type"] == "continuous":
            rows.append(
                {
                    "characteristic": label,
                    "level": "",
                    "overall": summarize_continuous(overall_series),
                    "without_pancreatic_cancer": summarize_continuous(non_event_series),
                    "incident_pancreatic_cancer": summarize_continuous(event_series),
                }
            )
        else:
            overall_summary = summarize_categorical(overall_series)
            non_event_summary = summarize_categorical(non_event_series)
            event_summary = summarize_categorical(event_series)
            for level in spec["levels"]:
                level_key = str(level)
                rows.append(
                    {
                        "characteristic": label,
                        "level": spec["level_labels"][level],
                        "overall": overall_summary.get(level_key, "0 (0.00%)"),
                        "without_pancreatic_cancer": non_event_summary.get(level_key, "0 (0.00%)"),
                        "incident_pancreatic_cancer": event_summary.get(level_key, "0 (0.00%)"),
                    }
                )
    return pd.DataFrame(rows)


def make_candidate_variable_summary(cohort: pd.DataFrame) -> pd.DataFrame:
    records = []
    for variable in BASELINE_TABLE_VARS:
        records.append(
            {
                "variable": variable,
                "n_non_missing": int(cohort[variable].notna().sum()),
                "n_missing": int(cohort[variable].isna().sum()),
                "pct_missing": float(cohort[variable].isna().mean() * 100.0),
                "n_unique_non_missing": int(cohort[variable].nunique(dropna=True)),
            }
        )
    return pd.DataFrame(records).sort_values("variable").reset_index(drop=True)


def format_dates_for_export(df: pd.DataFrame) -> pd.DataFrame:
    exported = df.copy()
    for column in ["study_date", "followup_end_date"]:
        exported[column] = pd.to_datetime(exported[column], utc=True).dt.strftime("%Y-%m-%d")
    return exported


def main() -> None:
    args = parse_args()
    paths = ensure_directories(args.project_root)

    region_lookup = load_region_lookup(paths["raw"] / "value_definitions.csv")
    raw_df = load_raw_dataset(paths["raw"] / "merged_dataset.csv")
    raw_n = len(raw_df)
    deduped_df, duplicate_n = remove_duplicate_participants(raw_df)
    cohort, metrics = derive_analysis_cohort(deduped_df, region_lookup)
    cohort_export = format_dates_for_export(cohort)

    model_input_columns = [
        "csid",
        "followup_days",
        "event_status",
        "c25_event",
        "event_within_5y",
        "event_within_10y",
        "age_years",
        "sex_female",
        "region_index",
        "region_code",
        "region_name",
        "region_is_urban",
        "smoking_category",
        "alcohol_category",
        "bmi_calc",
        "waist_hip_ratio",
        "diabetes_phenotype",
        "random_glucose_x10",
        "gall_diag",
        "family_cancer_any",
        "highest_education",
        "household_income",
        "met",
        "diet_freq_fresh_fruit",
        "hypertension_diag",
        "cirrhosis_hep_diag",
        "peptic_ulcer_diag",
        "kidney_dis_diag",
    ]

    cohort_export.to_csv(paths["clean"] / "analysis_cohort.csv", index=False)
    cohort.loc[:, model_input_columns].to_csv(paths["intermediate"] / "model_input.csv", index=False)

    make_overview(raw_n, duplicate_n, cohort, metrics).to_csv(
        paths["results_csv"] / "cohort_overview.csv",
        index=False,
    )
    make_flow(raw_n, duplicate_n, cohort, metrics).to_csv(
        paths["results_csv"] / "cohort_flow.csv",
        index=False,
    )
    make_followup_summary(cohort).to_csv(
        paths["results_csv"] / "followup_summary.csv",
        index=False,
    )
    make_region_summary(cohort).to_csv(
        paths["results_csv"] / "region_summary.csv",
        index=False,
    )
    region_lookup.to_csv(
        paths["results_csv"] / "region_lookup.csv",
        index=False,
    )
    region_lookup.to_csv(
        paths["results_tables"] / "table_region_lookup.csv",
        index=False,
    )
    make_missingness_summary(cohort).to_csv(
        paths["results_csv"] / "missingness_summary.csv",
        index=False,
    )
    make_category_review(cohort).to_csv(
        paths["results_csv"] / "category_review.csv",
        index=False,
    )
    make_candidate_variable_summary(cohort).to_csv(
        paths["results_csv"] / "candidate_variable_summary.csv",
        index=False,
    )
    make_baseline_table(cohort).to_csv(
        paths["results_tables"] / "table_baseline_characteristics.csv",
        index=False,
    )


if __name__ == "__main__":
    main()
