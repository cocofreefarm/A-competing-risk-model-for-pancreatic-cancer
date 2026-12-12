import os
from pathlib import Path
import pandas as pd
import numpy as np
from wald import main as joint_test

OUT = Path("results/revision")


def verify_endpoints():
    raw = Path(os.getenv("CKB_RAW_DIR") or "data/raw") / "merged_dataset.csv"
    clean = pd.read_csv(
        "data/clean/analysis_cohort.csv",
        dtype={"csid": str},
        usecols=[
            "csid",
            "event_status",
            "c25_event",
            "event_within_5y",
            "event_within_10y",
            "followup_end_date",
            "open_access_censoring_reason",
        ],
    )
    cols = [
        "csid",
        "C25_oinc",
        "C25_oinc_data",
        "open_access_censoring_date",
        "open_access_censoring_reason",
    ]
    set_ids = set(clean.csid)
    raw_subset = pd.concat(
        [
            p.loc[p.csid.isin(set_ids)]
            for p in pd.read_csv(raw, usecols=cols, dtype={"csid": str}, chunksize=60000)
        ]
    )
    raw_subset = raw_subset.drop_duplicates("csid", keep="first")
    clean = clean.merge(
        raw_subset, on=["csid", "open_access_censoring_reason"], validate="one_to_one"
    )
    if len(clean) != len(set_ids):
        raise ValueError("Analytic IDs and raw outcome data differ")
    date = pd.to_datetime(clean.C25_oinc_data, utc=True).dt.normalize()
    censor = pd.to_datetime(clean.open_access_censoring_date, utc=True).dt.normalize()
    end = pd.to_datetime(clean.followup_end_date, utc=True)
    expected = np.where(
        clean.C25_oinc == 1, 1, np.where(clean.open_access_censoring_reason == "Dead", 2, 0)
    )
    metrics = {
        "participants": len(clean),
        "C25_indicator_status_disagreement": int((expected != clean.event_status).sum()),
        "endpoint_date_disagreement": int((date != end).sum()),
        "noncase_end_date_differs_from_access_censor_date": int(
            ((date != censor) & (clean.event_status != 1)).sum()
        ),
        "case_date_after_access_censor_date": int(
            ((date > censor) & (clean.event_status == 1)).sum()
        ),
        "five_year_C25": int(clean.event_within_5y.sum()),
        "ten_year_C25": int(clean.event_within_10y.sum()),
    }
    pd.DataFrame(metrics.items(), columns=["measure", "value"]).to_csv(
        OUT / "endpoint_checks.csv", index=False
    )
    clean.assign(censor_date=censor.dt.strftime("%Y-%m-%d")).groupby(
        ["event_status", "open_access_censoring_reason"], dropna=False
    ).agg(
        n=("csid", "size"),
        first_access_censor_date=("censor_date", "min"),
        last_access_censor_date=("censor_date", "max"),
    ).reset_index().to_csv(
        OUT / "followup_counts.csv", index=False
    )
    if metrics["C25_indicator_status_disagreement"] or metrics["endpoint_date_disagreement"]:
        raise ValueError("Endpoint definition changed")
    old = pd.read_csv("results/csv/recalibration_summary.csv")
    old.insert(0, "evaluation", "Apparent performance of the same-data monotone update")
    old.to_csv(OUT / "apparent_update.csv", index=False)
    sens = pd.read_csv("results/csv/sensitivity_summary.csv")
    sens.to_csv(OUT / "early_case_sensitivity.csv", index=False)
    age = pd.read_csv("results/csv/age_spline.csv")
    age.query("x>=65").to_csv(OUT / "older_age_spline.csv", index=False)
    archived = pd.read_csv("results/csv/model_performance.csv").query("model in ['C0','M1']")
    new = pd.read_csv(OUT / "performance.csv").query(
        "scope=='pooled' and model in ['C0','M1'] and metric in ['AUC','Brier']"
    )
    new["horizon"] = new.years.astype(str) + "_year"
    d = new.merge(
        archived,
        on=["model", "horizon", "metric"],
        suffixes=("_revised", "_submitted"),
        validate="one_to_one",
    )
    d["difference"] = d.value_revised - d.value_submitted
    if len(d) != 8 or np.max(np.abs(d.difference)) > 5e-7:
        raise ValueError("Held-out predictions do not reproduce original AUC or Brier score")
    d[["model", "horizon", "metric", "value_revised", "value_submitted", "difference"]].to_csv(
        OUT / "metric_crosscheck.csv", index=False
    )
    selected = pd.read_csv(OUT / "enrichment.csv")
    baseline = pd.read_csv("results/csv/m1_risk_enrichment.csv")
    subset = selected.query("scope=='pooled' and model=='M1'").copy()
    subset["horizon"] = subset.years.astype(str) + "_year"
    comp = subset.merge(
        baseline,
        left_on=["horizon", "fraction"],
        right_on=["horizon", "threshold"],
        suffixes=("_new", "_old"),
    )
    if len(comp) != 6 or not np.allclose(comp.observed, comp.observed_risk, atol=1e-9):
        raise ValueError("M1 enrichment mismatch")
    old_card = pd.read_csv("results/csv/simplified_score_points.csv")
    new_card = pd.read_csv(OUT / "integer_points.csv")
    if not old_card[["variable", "level", "points"]].equals(
        new_card[["variable", "level", "points"]]
    ):
        raise ValueError("Point allocations changed")
    decision = pd.read_csv(OUT / "decision_curves.csv")
    anchors = decision[
        decision.apply(
            lambda r: any(
                np.isclose(r.threshold, x)
                for x in (
                    [0.0005, 0.001, 0.002, 0.0025]
                    if r.years == 10
                    else [0.0002, 0.0005, 0.001, 0.0015]
                )
            ),
            axis=1,
        )
    ]
    anchors.to_csv(OUT / "decision_selected_thresholds.csv", index=False)
    display = pd.read_csv(OUT / "performance.csv")
    for metric in ("AUC", "delta_AUC", "scaled_Brier", "slope", "O_E", "NRI", "IDI"):
        subset = display.metric == metric
        if metric == "IDI":
            continue
        for col in ("value", "lower", "upper"):
            display.loc[subset, col] = display.loc[subset, col].round(3)
    display.to_csv(OUT / "performance_display.csv", index=False)
    show = selected.copy()
    for col in ("observed", "predicted", "overall_CIF"):
        show[col] = show[col].map(lambda v: format(100 * v, ".2g") + "%")
    show.to_csv(OUT / "enrichment_display.csv", index=False)


if __name__ == "__main__":
    verify_endpoints()
    joint_test()
