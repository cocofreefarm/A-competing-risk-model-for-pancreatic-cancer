# Pancreatic cancer risk prediction in the China Kadoorie Biobank

Analysis code for *Development and geographic internal-external validation of a competing-risk model for pancreatic cancer in 0.5 million Chinese adults* (PONE-D-26-55866).

## Reproduce the analysis

Use Python 3.12.7 for data preparation, evaluation and all manuscript figures. Use R 4.4.3 with data.table 1.18.0, fastcmprsk 1.26.1, riskRegression 2026.03.11, ranger 0.18.0, prodlim 2026.03.11, survival 3.8-3, ggplot2 3.5.2 and splines 4.4.3. Put Rscript on PATH or pass `--rscript`.

Obtain authorized data through the [CKB Data Access System](https://www.ckbiobank.org/data-access). Place `merged_dataset.csv` and `value_definitions.csv` in a private input directory. Required columns are defined in `analysis/cohort.py`. Use a separate empty work directory. Keep both outside this repository.

```sh
python -m pip install -r requirements.txt
python run.py --raw "/path/to/input" --work "/path/to/work"
```

In the work directory, `results/revision/` contains the validation results, final figures, tables and supporting files. See `results/control/` for versions and logs. Use `python run.py --help` for individual stages.

## Calculate risk from the full-cohort model

Use the paper’s S3 Table with `analysis/predict_m1.R`. This step requires only base R and splines. The function returns 5- and 10-year probabilities for the original M1.

```r
source("analysis/predict_m1.R")
example <- data.frame(age_years = 55, sex_female = 1, smoking_category = 1,
                      bmi_calc = 23, diabetes_phenotype = 0, gall_diag = 0,
                      family_cancer_any = 0)
predict_m1(example, "S3_Table.csv")
```

Use age in years and BMI in kg/m². Code female sex and gallbladder disease as 1 for yes and 0 for no. Smoking codes 1–4 denote never, occasional, former regular and current smokers. Diabetes codes 0–3 denote neither diabetes nor hyperglycemia, biochemical hyperglycemia only, diagnosed diabetes for less than five years, and diagnosed diabetes for at least five years or unknown duration. Code first-degree family history of cancer as 0, 1 or NA. Missing BMI uses the full-cohort median.
