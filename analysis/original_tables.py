from pathlib import Path
import pandas as pd

FIELDS = [
    "candidate_predictor",
    "domain",
    "pct_missing",
    "planned_role",
    "selection_decision",
    "selection_rationale",
]
ROWS = [
    (
        "age_years",
        "Age, years",
        "Demographics",
        "Primary model",
        "Retained in M1",
        "Strong prior evidence, complete data, core determinant of baseline risk",
    ),
    (
        "sex_female",
        "Sex",
        "Demographics",
        "Primary model",
        "Retained in M1",
        "Strong prior evidence, complete data, core determinant of baseline risk",
    ),
    (
        "smoking_category",
        "Smoking status",
        "Lifestyle",
        "Primary model",
        "Retained in M1",
        "Strong prior evidence, low-cost ascertainment, transportable across settings",
    ),
    (
        "alcohol_category",
        "Alcohol use",
        "Lifestyle",
        "Extended candidate",
        "Reserved for supplementary analyses",
        "Plausible relevance but lower priority for parsimonious implementation",
    ),
    (
        "bmi_calc",
        "Body mass index",
        "Anthropometry",
        "Primary model",
        "Retained in M1",
        "Strong prior evidence, near-complete data, low-cost measurement",
    ),
    (
        "waist_hip_ratio",
        "Waist-to-hip ratio",
        "Anthropometry",
        "Extended candidate",
        "Reserved for supplementary analyses",
        "Plausible relevance but lower priority than BMI for the parsimonious model",
    ),
    (
        "diabetes_phenotype",
        "Diabetes phenotype",
        "Metabolic",
        "Primary model",
        "Retained in M1",
        "Strong prior evidence and direct relevance to pancreatic cancer risk",
    ),
    (
        "random_glucose_x10",
        "Random blood glucose",
        "Metabolic",
        "Subgroup / supplementary candidate",
        "Reserved for subgroup analyses",
        "Biochemical measure intentionally excluded from M1 to preserve parsimony and avoid overlap with "
        "diabetes phenotype",
    ),
    (
        "gall_diag",
        "Gallbladder disease history",
        "Medical history",
        "Primary model",
        "Retained in M1",
        "Clinically relevant and low-cost baseline history variable",
    ),
    (
        "family_cancer_any",
        "First-degree family history of cancer",
        "Family history",
        "Primary model",
        "Retained in M1",
        "Clinically relevant, manageable missingness preserved explicitly",
    ),
    (
        "highest_education",
        "Highest education",
        "Socioeconomic",
        "Extended candidate",
        "Reserved for supplementary analyses",
        "Useful contextual information but lower priority for a transportable screening-oriented core model",
    ),
    (
        "household_income",
        "Household income",
        "Socioeconomic",
        "Extended candidate",
        "Reserved for supplementary analyses",
        "Useful contextual information but lower priority for a transportable screening-oriented core model",
    ),
    (
        "region_is_urban",
        "Urban residence",
        "Contextual",
        "Contextual candidate",
        "Reserved for subgroup analyses",
        "Used to characterize transportability and subgroup performance rather than as a core predictor",
    ),
    (
        "met",
        "Physical activity",
        "Lifestyle",
        "Extended candidate",
        "Reserved for supplementary analyses",
        "Potentially relevant but lower priority for the parsimonious primary model",
    ),
    (
        "diet_freq_fresh_fruit",
        "Fresh fruit intake",
        "Diet",
        "Extended candidate",
        "Reserved for supplementary analyses",
        "Potentially relevant but lower priority for the parsimonious primary model",
    ),
    (
        "hypertension_diag",
        "Hypertension history",
        "Medical history",
        "Extended candidate",
        "Reserved for supplementary analyses",
        "Potentially relevant comorbidity but not retained in the transportable core model",
    ),
    (
        "cirrhosis_hep_diag",
        "Cirrhosis or hepatitis history",
        "Medical history",
        "Extended candidate",
        "Not retained in M1",
        "Outside the seven predictors selected before full-cohort outcomes were examined",
    ),
    (
        "peptic_ulcer_diag",
        "Peptic ulcer history",
        "Medical history",
        "Extended candidate",
        "Reserved for supplementary analyses",
        "Potentially relevant history variable but lower priority for the parsimonious primary model",
    ),
    (
        "kidney_dis_diag",
        "Kidney disease history",
        "Medical history",
        "Extended candidate",
        "Not retained in M1",
        "Outside the seven predictors selected before full-cohort outcomes were examined",
    ),
]
root = Path.cwd() / "results"
missing = pd.read_csv(root / "csv/candidate_variable_summary.csv").set_index("variable").pct_missing
records = [
    [label, domain, round(missing[key], 4), role, choice, rationale]
    for key, label, domain, role, choice, rationale in ROWS
]
pd.DataFrame(records, columns=FIELDS).to_csv(
    root / "tables/table_candidate_predictor_selection.csv", index=False
)
