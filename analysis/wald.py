from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2


def fine_gray_sandwich(time, status, x, beta):
    times, ix = np.unique(time, return_inverse=True)
    counts = np.bincount(ix)
    competing = status == 2
    primary = status == 1
    censored = status == 0
    c = np.bincount(ix[censored], minlength=len(times))
    y = counts[::-1].cumsum()[::-1].astype(float)
    after = np.cumprod(1 - c / y)
    g = np.r_[1.0, after[:-1]]
    ev, events = np.unique(time[primary], return_counts=True)
    eix = np.searchsorted(times, ev)
    ge = g[eix]
    k = len(ev)
    upto = np.searchsorted(ev, time, side="right")
    w = np.exp(x @ beta)
    inverse_g = np.maximum(g[ix[competing]], 1e-15)

    def risk_sum(v):
        a = np.bincount(upto, weights=v, minlength=k + 1)[1:][::-1].cumsum()[::-1]
        b = np.bincount(upto[competing], weights=v[competing] / inverse_g, minlength=k + 1)[
            :-1
        ].cumsum()
        return a + b * ge

    s0 = risk_sum(w)
    mu = np.column_stack([risk_sum(w * z) / s0 for z in x.T])
    jump = events / s0

    def weighted_exposure(v):
        value = np.r_[0.0, np.cumsum(v)][upto]
        cg = np.r_[0.0, np.cumsum(v * ge)]
        value[competing] += (cg[-1] - cg[upto[competing]]) / inverse_g
        return w * value

    exposure = weighted_exposure(jump)
    bread = x.T @ (exposure[:, None] * x) - mu.T @ (events[:, None] * mu)
    iid = -exposure[:, None] * x
    iid[primary] += x[primary] - mu[np.searchsorted(ev, time[primary])]
    remaining = y - c
    valid = remaining > 0
    past_comp = np.bincount(
        ix[competing], weights=w[competing] / inverse_g, minlength=len(times)
    ).cumsum()
    boundary = np.searchsorted(ev, times, side="right")
    future = np.r_[np.cumsum((jump * ge)[::-1])[::-1], 0.0][boundary]
    for j in range(x.shape[1]):
        iid[:, j] += weighted_exposure(jump * mu[:, j])
        comp_x = np.bincount(
            ix[competing], weights=w[competing] * x[competing, j] / inverse_g, minlength=len(times)
        ).cumsum()
        future_x = np.r_[np.cumsum((jump * ge * mu[:, j])[::-1])[::-1], 0.0][boundary]
        coefficient = past_comp * future_x - comp_x * future
        correction = np.zeros(len(times))
        correction[valid] = coefficient[valid] / remaining[valid]
        iid[:, j] += np.cumsum(correction * c / y)[ix] - censored * correction[ix]
    inv = np.linalg.inv(bread)
    cov = inv @ (iid.T @ iid) @ inv.T
    score = x[primary].sum(axis=0) - events @ mu
    return cov, score


def main():
    out = Path("results/revision")
    df = pd.read_csv("results/private/wald_design.csv")
    names = df.columns[2:]
    fit = pd.read_csv("results/csv/model_coefficients.csv").query("model=='M1'").set_index("term")
    beta = fit.loc[names, "coefficient"].to_numpy()
    x = np.ascontiguousarray(df.iloc[:, 2:].to_numpy())
    cov, score = fine_gray_sandwich(
        df.followup_days.to_numpy(), df.event_status.to_numpy(), x, beta
    )
    use = np.flatnonzero([not (v.startswith("age_ns") or v == "sex_female") for v in names])
    sub = cov[np.ix_(use, use)]
    rank = np.linalg.matrix_rank(sub)
    if rank != len(use):
        raise ValueError("Singular coefficient block")
    value = beta[use] @ np.linalg.solve(sub, beta[use])
    pd.DataFrame(
        [
            dict(
                n=len(df),
                events=(df.event_status == 1).sum(),
                terms="|".join(names[use]),
                df=rank,
                chi_square=value,
                p=chi2.sf(value, rank),
                max_abs_score=np.max(np.abs(score)),
            )
        ]
    ).to_csv(out / "joint_wald.csv", index=False)
    pd.DataFrame(cov, index=names, columns=names).to_csv(out / "joint_wald_covariance.csv")


if __name__ == "__main__":
    main()
