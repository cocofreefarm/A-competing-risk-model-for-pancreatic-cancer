from pathlib import Path

import numpy as np
import pandas as pd

from evaluate import cohort_predictions
from metrics import Outcomes, concordance

root = Path("results")
revised = root / "revision"
output = revised / "supporting"
output.mkdir(parents=True, exist_ok=True)


def read(name):
    return pd.read_csv(revised / (name + ".csv"))


def save(frame, number):
    frame.to_csv(output / f"S{number}_Table.csv", index=False, encoding="utf-8-sig")


perf = read("performance")
groups = read("enrichment")
meta = read("regional_meta")
regional = pd.read_csv(root / "csv/region_summary.csv").sort_values("region_index")
frame, older = cohort_predictions()
frame = frame.sort_values(["region_code", "csid"], kind="stable").reset_index(drop=True)
rows = []
columns = [
    ("C0", "AUC", "C0 AUC", 3),
    ("M1", "AUC", "M1 AUC", 3),
    ("M1-C0", "delta_AUC", "AUC difference (M1 minus C0)", 4),
    ("C0", "O_E", "C0 observed/expected risk", 2),
    ("M1", "O_E", "M1 observed/expected risk", 2),
    ("C0", "slope", "C0 calibration slope", 2),
    ("M1", "slope", "M1 calibration slope", 2),
]


def interval(row, digits, value="value"):
    result = f"{row[value]:.{digits}f} ({row.lower:.{digits}f} to {row.upper:.{digits}f})"
    return result.replace("-", "−")


inputs = pd.read_csv("data/intermediate/model_input.csv", usecols=[
    "region_code", "age_years", "sex_female", "smoking_category", "bmi_calc",
    "diabetes_phenotype", "gall_diag", "family_cancer_any", "event_within_5y", "event_within_10y"])
assert len(inputs) == len(frame)


def describe(data):
    return {
        "Median age (years)": data.age_years.median(),
        "Female (%)": 100 * data.sex_female.mean(),
        "Current smoker (%)": 100 * data.smoking_category.eq(4).mean(),
        "Median BMI (kg/m2)": data.bmi_calc.median(),
        "Diabetes or hyperglycemia (%)": 100 * data.diabetes_phenotype.gt(0).mean(),
        "Gallbladder disease (%)": 100 * data.gall_diag.eq(1).mean(),
        "Family cancer history (% of nonmissing)": 100 * data.family_cancer_any.mean(),
    }


descriptions = {}
for reg in regional.itertuples():
    mask = inputs.region_code == reg.region_code
    train, held = inputs.loc[~mask], inputs.loc[mask]
    assert len(held) == reg.participants
    left, right = describe(train), describe(held)
    for y in (5, 10):
        details = {"Training participants": str(len(train)),
                   "Training cases by horizon": str(int(train[f"event_within_{y}y"].sum()))}
        for label, value in left.items():
            details[f"{label}, training vs held-out"] = f"{value:.2f} vs {right[label]:.2f}"
        descriptions[reg.region_code, y] = details


def regional_row(d, years, name, index="", code="", total=""):
    first = d.iloc[0]
    result = {"Study region or summary": name, "Study index": index, "CKB region code": code,
              "Horizon (years)": years, "Participants": first.n, "Cases over full follow-up": total,
              "Cases by horizon": first.cases}
    for model, metric, label, digits in columns:
        item = d[(d.model == model) & (d.metric == metric)].iloc[0]
        result[label] = interval(item, digits)
        if code == "" and metric == "delta_AUC":
            result[label] += f" (paired P = {item.p:.3f})"
    if code != "":
        result.update(descriptions[code, years])
    rows.append(result)


for y in (10, 5):
    for reg in regional.itertuples():
        d = perf[(perf.scope == "region") & (perf.group == reg.region_name) & (perf.years == y)]
        regional_row(d, y, reg.region_name, reg.region_index, reg.region_code, reg.c25_events)
for y in (10, 5):
    d = perf.query("scope=='pooled' and years==@y")
    regional_row(d, y, "Pooled participant predictions (95% CI)", total=int(regional.c25_events.sum()))
for y in (10, 5):
    for index, title in enumerate(("Random-effects mean (95% CI)", "95% prediction interval",
                                   "Between-region heterogeneity (I², %)")):
        result = {"Study region or summary": title, "Horizon (years)": y}
        for model, metric, label, digits in columns:
            item = meta.query("years==@y and model==@model and metric==@metric").iloc[0]
            result[label] = [interval(item, digits, "pooled"),
                             f"{item.prediction_lower:.{digits}f} to {item.prediction_upper:.{digits}f}".replace("-", "−"),
                             f"{100 * item.I2:.1f}"][index]
        rows.append(result)
regions = pd.DataFrame(rows)
for field in ("Participants", "Cases over full follow-up", "Cases by horizon"):
    regions[field] = regions[field].astype("Int64")
save(regions, 1)
save(pd.read_csv(root / "tables/table_candidate_predictor_selection.csv"), 2)


def local_selection(data, m, y, n):
    indexed = data.groupby("region_code", sort=True).indices
    allocations = np.array([len(i) for i in indexed.values()], dtype=np.int64) * n / len(data)
    size = np.floor(allocations).astype(int)
    size[np.argsort(size - allocations, kind="stable")[:n - size.sum()]] += 1
    risk = data[f"{m}_{y}_year"].to_numpy()
    selected = np.concatenate([idx[np.argsort(-risk[idx], kind="stable")[:k]]
                               for idx, k in zip(indexed.values(), size)])
    assert len(selected) == n
    return int(data.iloc[selected][f"event_within_{y}y"].sum())


labels = {"M1": "Primary model (M1)", "C0": "Age and sex (C0)", "integer": "Integer score",
          "Forest": "Random survival forest"}
for number, names in [(4, ["M1", "C0"]), (5, ["integer"]), (6, ["Forest"])]:
    rows = []
    for y in (10, 5):
        d = groups.query("scope=='pooled' and years==@y")
        for f in (0.01, 0.05, 0.10):
            for m in names:
                g = d[(d.model == m) & (d.fraction == f)].iloc[0]
                item = {"Model": labels[m], "Horizon (years)": y, "Top risk group (%)": int(100*f),
                        "Participants in group": int(g.selected_n), "Cases in group by horizon": int(g.cases),
                        "Cases in cohort by horizon": int(frame[f"event_within_{y}y"].sum()),
                        "Mean predicted risk (%)": f"{g.predicted * 100:.4g}",
                        "Observed group risk (%)": f"{g.observed * 100:.4g}",
                        "Observed cohort risk (%)": f"{g.overall_CIF * 100:.4g}",
                        "Enrichment relative to cohort (fold)": f"{g.enrichment:.4f}",
                        "Cases captured (% of cohort cases)": f"{g.case_capture * 100:.1f}",
                        "Estimated people assessed per future case": f"{g.number_to_assess:.0f}"}
                if number == 4:
                    selected = frame.nlargest(int(g.selected_n), f"{m}_{y}_year")
                    assert selected[f"event_within_{y}y"].sum() == g.cases
                    item["Regions represented in pooled selection"] = selected.region_code.nunique()
                    item["Cases with proportional within-region selection (exploratory)"] = local_selection(
                        frame, m, y, int(g.selected_n))
                rows.append(item)
    save(pd.DataFrame(rows), number)

rows = []
for (y, threshold), group in read("decision_curves").groupby(["years", "threshold"], sort=False):
    d = group.set_index("model")
    item = {"Horizon (years)": y, "Risk threshold (%)": f"{threshold * 100:.6g}"}
    for m in ("M1", "C0"):
        item[f"{m} selected (n)"] = int(d.loc[m, "selected_n"])
        item[f"{m} selected (%)"] = f"{d.loc[m, 'selected_fraction'] * 100:.3f}"
    for m in ("M1", "C0", "Assess all", "Assess none"):
        item[m.replace(" ", "-") + " net benefit per 100000"] = f"{d.loc[m, 'net_per_100000']:.4f}"
    item["M1 minus C0 net benefit per 100000"] = f"{d.loc['M1-C0', 'net_per_100000']:.4f}"
    for bound in ("lower", "upper"):
        item[f"Paired difference: pointwise 95% CI {bound} per 100000"] = f"{d.loc['M1-C0', bound + '_per_100000']:.4f}"
    rows.append(item)
save(pd.DataFrame(rows), 7)
early = pd.read_csv(root / "csv/sensitivity_summary.csv", dtype=str)
for field in ("auc_5_year", "auc_10_year"):
    early[field] = early[field].astype(float).map("{:.3f}".format)
save(early, 8)


def within_region_auc(data, model):
    outcome = Outcomes(data.followup_days.to_numpy(), data.event_status.to_numpy(), 3652.5)
    case, control = outcome.weights(np.ones(len(data)))
    risk = data[model + "_10_year"].to_numpy()
    numerator = denominator = 0.0
    for ix in data.groupby("region_code").indices.values():
        w = case[ix].sum() * control[ix].sum()
        if w:
            numerator += w * concordance(np.argsort(risk[ix]), risk[ix], case[ix], control[ix])
            denominator += w
    return numerator / denominator


subgroups = pd.read_csv(root / "csv/subgroup_performance.csv")
subgroups["model"] = "M1"
subgroups["analysis"] = "Prespecified subgroup"
records = []
for model in ("M1", "updated", "refit"):
    item = subgroups.loc[subgroups.level == "age_ge_65"].iloc[0].copy()
    item["model"] = {"M1": "M1", "updated": "M1 recalibrated at age 65+", "refit": "M1 refitted at age 65+"}[model]
    item["analysis"] = "Prespecified subgroup" if model == "M1" else "Exploratory"
    for y in (5, 10):
        d = perf.query("scope=='age' and model==@model and years==@y").set_index("metric")
        item[f"auc_{y}_year"] = d.loc["AUC", "value"]
        if y == 10:
            g = groups.query("scope=='age' and model==@model and years==10 and fraction==0.1").iloc[0]
            item["cases_10_year"] = int(d.loc["AUC", "cases"])
            item["top10_observed_risk_10_year"] = g.observed
            item["top10_enrichment_10_year"] = g.enrichment
            item["top10_cases_10_year"] = int(g.cases)
            for metric, digits in [("AUC", 3), ("O_E", 2), ("slope", 2)]:
                item[metric + "_10_year_95CI"] = interval(d.loc[metric], digits)
            item["exploratory_same_region_pairs_auc_10_year"] = f"{within_region_auc(older, model):.3f}"
    records.append(item)
expanded = pd.concat([pd.DataFrame(records[:1]), subgroups.iloc[1:], pd.DataFrame(records[1:])],
               ignore_index=True)
for field in ("cases_10_year", "top10_cases_10_year"):
    expanded[field] = expanded[field].astype("Int64")
for field in ("auc_5_year", "auc_10_year"):
    expanded[field] = expanded[field].map("{:.3f}".format)
for field in ("overall_risk_10_year", "top10_observed_risk_10_year"):
    expanded[field] = expanded[field].map("{:.5g}".format)
expanded["top10_enrichment_10_year"] = expanded.top10_enrichment_10_year.map("{:.2f}".format)
save(expanded, 9)
score = read("integer_risk_lookup")
save(pd.DataFrame({"Total points": score.total, **{
    f"{y}-year risk (%)": (score[f"risk_{y}_year"] * 100).map("{:.8f}".format)
    for y in (5, 10)}}), 10)
