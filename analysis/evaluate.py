from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.special import expit, logit
from scipy.stats import rankdata, t
from metrics import (
    Outcomes,
    REPLICATES,
    SEED,
    calibration_terms,
    concordance,
    group_indices,
    interval,
)

RESULT = Path("results")
OUT = RESULT / "revision"


def cohort_predictions():
    base = pd.read_csv(RESULT / "csv/pooled_predictions.csv", dtype={"csid": str})
    inputs = pd.read_csv(
        "data/intermediate/model_input.csv",
        dtype={"csid": str},
        usecols=["csid", "region_code", "age_years"],
    )

    def attach(left, right, keys, how="left"):
        if len(left) != len(right):
            raise ValueError("Participant counts differ between the cohort and held-out predictions")
        merged = left.merge(right, on=keys, how=how, validate="one_to_one", indicator=True)
        if how == "left" and not np.all(merged._merge == "both"):
            raise ValueError("Participant or validation region mismatch")
        return merged.drop(columns="_merge")

    keys = ["csid", "region_code"]
    frame = attach(inputs, base, keys)
    forest = pd.read_csv(RESULT / "csv/forest_predictions.csv", dtype={"csid": str})
    forest = forest.rename(columns={f"risk_{y}_year": f"Forest_{y}_year" for y in (5, 10)})
    frame = attach(frame, forest, keys + ["followup_days", "event_status"])

    def folds(pattern):
        return pd.concat(
            [
                pd.read_csv(f, dtype={"csid": str})
                for f in sorted((RESULT / "private").glob(pattern))
            ],
            ignore_index=True,
        )

    frame = attach(frame, folds("integer_*.csv"), keys)
    old = attach(frame.loc[frame.age_years >= 65], folds("older_*.csv"), keys)
    for y in (5, 10):
        if not np.allclose(old[f"original_{y}_year"], old[f"M1_{y}_year"], rtol=1e-7, atol=1e-10):
            raise ValueError("Older-group validation risks do not match original M1")
    return frame, old


def analyse(frame, names, scope, label, years, curves=False):
    frame = frame.sort_values(["region_code", "csid"], kind="stable").reset_index(drop=True)
    risks = {m: frame[f"{m}_{years}_year"].to_numpy() for m in names}
    if any(not np.all(np.isfinite(r) & (r >= 0) & (r <= 1)) for r in risks.values()):
        raise ValueError("Invalid held-out probability")
    n = len(frame)
    region = group_indices(frame.region_code.to_numpy())
    outcomes = Outcomes(
        frame.followup_days.to_numpy(), frame.event_status.to_numpy(), 365.25 * years
    )
    observed = int(outcomes.case.sum())
    f0 = np.ones(n)
    a, b = outcomes.weights(f0)
    cif = outcomes.incidence()
    if abs(cif - a.sum() / n) > 1e-9:
        raise ValueError("AJ and marginal censoring weights disagree")
    orders = {m: np.argsort(v, kind="stable") for m, v in risks.items()}
    sl = {
        m: calibration_terms(v, a, b) for m, v in risks.items() if m != "Forest" and observed >= 2
    }
    diff = risks["M1"] - risks["C0"]
    sign = np.sign(diff)
    squared = {m: (r * r, (1 - r) ** 2) for m, r in risks.items()}
    grid = np.arange(181) * (0.000025 if years == 10 else 0.00001) + (
        0.0005 if years == 10 else 0.0002
    )
    if curves:
        bins = {m: np.searchsorted(grid, risks[m], side="right") for m in ("M1", "C0")}
        counts = {
            m: np.bincount(v, minlength=len(grid) + 1)[1:][::-1].cumsum()[::-1]
            for m, v in bins.items()
        }

    def calc(freq):
        case, control = outcomes.weights(freq)
        ca, co = case.sum(), control.sum()
        incidence = ca / n
        null = (ca * (1 - incidence) ** 2 + co * incidence**2) / n
        z = {}
        for m, r in risks.items():
            z[(m, "AUC")] = concordance(orders[m], r, case, control)
            brier = (np.dot(case, squared[m][1]) + np.dot(control, squared[m][0])) / n
            z[(m, "Brier")] = brier
            z[(m, "scaled_Brier")] = 1 - brier / null if null else np.nan
            z[(m, "O_E")] = incidence / (np.dot(freq, r) / n)
            if m in sl:
                slope, u, v = sl[m]
                z[(m, "slope")] = slope + np.dot(case, u) + np.dot(control, v) if ca else np.nan
            elif m != "Forest":
                z[(m, "slope")] = np.nan
        for other in names:
            if other != "M1":
                z[("M1-" + other, "delta_AUC")] = z[("M1", "AUC")] - z[(other, "AUC")]
        if ca and co:
            z[("M1-C0", "NRI_event")] = np.dot(case, sign) / ca
            z[("M1-C0", "NRI_nonevent")] = -np.dot(control, sign) / co
            z[("M1-C0", "NRI")] = z[("M1-C0", "NRI_event")] + z[("M1-C0", "NRI_nonevent")]
            z[("M1-C0", "IDI")] = np.dot(case, diff) / ca - np.dot(control, diff) / co
        else:
            for k in ("NRI_event", "NRI_nonevent", "NRI", "IDI"):
                z[("M1-C0", k)] = np.nan
        z[("Null", "Brier")] = null
        nb = None
        if curves:
            nb = []
            odds = grid / (1 - grid)
            for m, v in bins.items():
                tp = np.bincount(v, weights=case, minlength=len(grid) + 1)[1:][::-1].cumsum()[::-1]
                fp = np.bincount(v, weights=control, minlength=len(grid) + 1)[1:][::-1].cumsum()[
                    ::-1
                ]
                nb.append((tp - fp * odds) / n)
            nb.extend([nb[0] - nb[1], (ca - co * odds) / n, np.zeros_like(grid)])
            nb = np.array(nb)
        return z, nb

    point, nb = calc(f0)
    boot = {k: [] for k in point}
    net = []
    rng = np.random.default_rng(SEED + years + int(frame.region_code.min()))
    for i in range(REPLICATES):
        freq = np.zeros(n)
        for idx in region:
            freq[idx] = np.bincount(rng.integers(len(idx), size=len(idx)), minlength=len(idx))
        z, res = calc(freq)
        for k in boot:
            boot[k].append(z[k])
        if curves:
            net.append(res)
    metrics = []
    for (model, metric), value in point.items():
        v = np.asarray(boot[(model, metric)])
        lo, hi, se, nboot = interval(v)
        v = v[np.isfinite(v)]
        p = (
            min(1, (1 + np.count_nonzero(np.abs(v - value) >= abs(value))) / (len(v) + 1))
            if metric in ("delta_AUC", "IDI", "NRI") and np.isfinite(value) and len(v) > 1
            else np.nan
        )
        metrics.append(
            dict(
                scope=scope,
                group=label,
                years=years,
                n=n,
                cases=observed,
                model=model,
                metric=metric,
                value=value,
                lower=lo,
                upper=hi,
                se=se,
                p=p,
                valid_bootstraps=nboot,
                estimability="estimated" if np.isfinite(value) else "insufficient horizon events",
            )
        )
    dca = []
    if curves:
        net = np.array(net)
        for j, m in enumerate(["M1", "C0", "M1-C0", "Assess all", "Assess none"]):
            lo, hi = np.quantile(net[:, j, :], [0.025, 0.975], axis=0)
            for k, threshold in enumerate(grid):
                count = (
                    counts[m][k]
                    if m in counts
                    else (n if m == "Assess all" else 0 if m == "Assess none" else np.nan)
                )
                v = net[:, j, k]
                pv = (
                    (1 + np.count_nonzero(np.abs(v - nb[j, k]) >= abs(nb[j, k]))) / (len(v) + 1)
                    if m == "M1-C0"
                    else np.nan
                )
                dca.append(
                    dict(
                        years=years,
                        model=m,
                        threshold=threshold,
                        selected_n=count,
                        selected_fraction=count / n,
                        net_benefit=nb[j, k],
                        lower=lo[k],
                        upper=hi[k],
                        p=pv,
                        net_per_100000=1e5 * nb[j, k],
                        lower_per_100000=1e5 * lo[k],
                        upper_per_100000=1e5 * hi[k],
                    )
                )
    groups = []
    deciles = []
    if scope != "region":
        for m, r in risks.items():
            dec = np.clip(np.ceil(rankdata(r, method="average") / n * 10), 1, 10)
            tie_key = np.random.default_rng(SEED).permutation(n) if m == "integer" else np.arange(n)
            high = np.lexsort((tie_key, -r))
            for fraction in (0.01, 0.05, 0.10):
                selected = high[: int(np.ceil(n * fraction))]
                sub = Outcomes(
                    frame.followup_days.to_numpy()[selected],
                    frame.event_status.to_numpy()[selected],
                    365.25 * years,
                )
                obs = sub.incidence()
                groups.append(
                    dict(
                        scope=scope,
                        group=label,
                        years=years,
                        model=m,
                        fraction=fraction,
                        selected_n=len(selected),
                        predicted=r[selected].mean(),
                        observed=obs,
                        enrichment=obs / cif,
                        cases=int(sub.case.sum()),
                        case_capture=sub.case.sum() / observed,
                        selected_tied_at_boundary=int(np.sum(r[selected] == r[selected[-1]])),
                        total_tied_at_boundary=int(np.sum(r == r[selected[-1]])),
                        cif_weighted_capture=len(selected) * obs / (n * cif),
                        number_to_assess=1 / obs if obs else np.nan,
                        number_to_assess_status="estimated" if obs else "zero observed horizon events",
                        overall_CIF=cif,
                    )
                )
            for k in np.unique(dec):
                select = dec == k
                sub = Outcomes(
                    frame.followup_days.to_numpy()[select],
                    frame.event_status.to_numpy()[select],
                    365.25 * years,
                )
                deciles.append(
                    dict(
                        scope=scope,
                        group=label,
                        years=years,
                        model=m,
                        decile=int(k),
                        n=int(select.sum()),
                        predicted=r[select].mean(),
                        observed=sub.incidence(),
                    )
                )
    return metrics, dca, groups, deciles


def meta(rows):
    df = pd.DataFrame(rows)
    output = []
    for (years, model, metric), g in df[
        (df.scope == "region") & df.metric.isin(["AUC", "delta_AUC", "O_E", "slope"])
    ].groupby(["years", "model", "metric"]):
        g = g[np.isfinite(g.value) & (g.se > 0)]
        raw = g.value.to_numpy()
        se = g.se.to_numpy()
        if len(raw) < 3:
            continue
        if metric == "AUC":
            y = logit(raw)
            se = se / (raw * (1 - raw))
            inv = expit
        elif metric == "O_E":
            y = np.log(raw)
            se = se / raw
            inv = np.exp
        else:
            y = raw
            inv = lambda x: x
        var = se * se

        def reml(tau2):
            w = 1 / (var + tau2)
            mean = np.average(y, weights=w)
            return np.log(var + tau2).sum() + np.log(w.sum()) + np.dot(w, (y - mean) ** 2)

        bound = max(1, np.var(y) * 20)
        optimum = minimize_scalar(reml, bounds=(0, bound), method="bounded")
        tau2 = optimum.x if optimum.fun < reml(0) else 0.0
        w = 1 / (var + tau2)
        mu = np.average(y, weights=w)
        error = 1 / np.sqrt(w.sum())
        k = len(y)
        width = t.ppf(0.975, k - 1) * error
        pred = t.ppf(0.975, k - 2) * np.sqrt(tau2 + error * error)
        wf = 1 / var
        q = np.dot(wf, (y - np.average(y, weights=wf)) ** 2)
        i2 = max(0.0, (q - (k - 1)) / q) if q > 0 else 0.0
        output.append(
            dict(
                years=years,
                model=model,
                metric=metric,
                k=k,
                regions_with_positive_difference=(int((raw > 0).sum()) if metric == "delta_AUC" else np.nan),
                regions_with_negative_difference=(int((raw < 0).sum()) if metric == "delta_AUC" else np.nan),
                regions_with_zero_difference=(int((raw == 0).sum()) if metric == "delta_AUC" else np.nan),
                Q=q,
                I2=i2,
                pooled=inv(mu),
                lower=inv(mu - width),
                upper=inv(mu + width),
                prediction_lower=inv(mu - pred),
                prediction_upper=inv(mu + pred),
                tau2_analysis_scale=tau2,
            )
        )
    return output


def main():
    base, old = cohort_predictions()
    metrics = []
    dca = []
    groups = []
    deciles = []
    specifications = [
        ("pooled", "all", base, ["C0", "M1", "integer", "Forest"]),
        ("age", "65+", old, ["C0", "M1", "updated", "refit"]),
    ]
    specifications.extend(
        ("region", name, g, ["C0", "M1"]) for name, g in base.groupby("region_name")
    )
    for scope, name, frame, models in specifications:
        for years in (10, 5):
            print(scope, name, years, flush=True)
            results = analyse(frame, models, scope, name, years, scope == "pooled")
            for target, rows in zip((metrics, dca, groups, deciles), results):
                target.extend(rows)
    for name, data in [
        ("performance", metrics),
        ("decision_curves", dca),
        ("enrichment", groups),
        ("calibration_deciles", deciles),
        ("regional_meta", meta(metrics)),
    ]:
        pd.DataFrame(data).to_csv(OUT / (name + ".csv"), index=False)
    pd.DataFrame(dca).loc[lambda x: (x.years == 10) & (x.threshold <= 0.0025000001)].to_csv(
        OUT / "decision_10y_005_to_025pct.csv", index=False
    )
    regions = []
    for (label, region), g in [
        (("All regions", "all"), old),
        *list(old.groupby(["region_name", "region_code"])),
    ]:
        for y in (5, 10):
            out = Outcomes(g.followup_days.to_numpy(), g.event_status.to_numpy(), 365.25 * y)
            regions.append(
                dict(
                    region=label,
                    region_code=region,
                    years=y,
                    n=len(g),
                    cancers=out.case.sum(),
                    deaths=out.death.sum(),
                    cancer_CIF=out.incidence(),
                    death_CIF=out.incidence(cause=2),
                )
            )
    pd.DataFrame(regions).to_csv(OUT / "older_region_support.csv", index=False)
    support = []
    bands = pd.cut(
        base.age_years,
        [-np.inf, 65, 70, 75, np.inf],
        right=False,
        labels=["<65", "65-69", "70-74", "75+"],
    )
    for band, g in base.groupby(bands, observed=True):
        for y in (5, 10):
            o = Outcomes(g.followup_days.to_numpy(), g.event_status.to_numpy(), 365.25 * y)
            support.append(
                dict(
                    age_band=band,
                    years=y,
                    n=len(g),
                    cancers=int(o.case.sum()),
                    competing_deaths=int(o.death.sum()),
                    cancer_CIF=o.incidence(),
                    death_CIF=o.incidence(cause=2),
                )
            )
    pd.DataFrame(support).to_csv(OUT / "age_band_incidence.csv", index=False)
    pd.concat(
        [pd.read_csv(f) for f in sorted((RESULT / "private").glob("parameters_*.csv"))],
        ignore_index=True,
    ).to_csv(OUT / "older_update_parameters.csv", index=False)
    counts = base.groupby(["region_code", "region_name"]).size().rename("held_out_n").reset_index()
    older_counts = old.groupby("region_code").size()
    counts["training_n"] = len(base) - counts.held_out_n
    counts["older_held_out_n"] = counts.region_code.map(older_counts)
    counts["older_training_n"] = len(old) - counts.older_held_out_n
    counts.to_csv(OUT / "fold_counts.csv", index=False)


if __name__ == "__main__":
    main()
