from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import submission_figures as original

DATA = Path("results/revision")
C = original.C
COLORS = {
    "C0": C["blue"],
    "M1": C["teal"],
    "integer": C["purple"],
    "Forest": C["gold"],
    "Update": C["coral"],
}
LABEL = {
    "C0": "Age and sex (C0)",
    "M1": "Primary (M1)",
    "integer": "Integer score",
    "Forest": "Survival forest",
}


def composite(perf, enrich):
    r = pd.read_csv("results/csv/region_summary.csv").sort_values("region_index")
    fig = plt.figure(figsize=(7.5, 7.4))
    original.panel(fig, 0.03, 0.97, "A", "Participants and events by study region", size=9.5)
    original.panel(fig, 0.57, 0.97, "B", "Regional AUC differences", size=9.5)
    original.panel(fig, 0.03, 0.454, "C", "Geographic validation", size=9.5)
    original.panel(fig, 0.57, 0.454, "D", "High-risk enrichment", size=9.5)
    b, y = original.regional_panel_axes(fig, r)
    d = (
        perf.query("scope=='region' and years==10 and model=='M1-C0' and metric=='delta_AUC'")
        .set_index("group")
        .loc[r.region_name]
    )
    b.hlines(y, d.lower, d.upper, color=C["line"])
    b.scatter(d.value, y, s=19, color=C["teal"])
    b.axvline(0, color=C["muted"], ls="--", lw=0.8)
    b.set_yticks(y, r.region_name, fontsize=7.5)
    b.set_xlabel("10-year AUC difference (M1 minus C0)", fontsize=8.4, labelpad=8)
    c = original.clean(fig.add_axes([0.228, 0.115, 0.277, 0.259]), "x")
    m = ["C0", "M1", "integer", "Forest"]
    y = np.arange(len(m))
    v = perf.query("scope=='pooled' and years==10 and metric=='AUC'").set_index("model").loc[m]
    c.hlines(y, v.lower, v.upper, color=C["line"])
    for i, key in enumerate(m):
        val = v.iloc[i]
        c.scatter(val.value, i, color=COLORS[key], s=24)
        c.text(val.upper + 0.004, i, f"{val.value:.3f}", va="center", fontsize=8)
    c.set_yticks(y, [LABEL[k] for k in m], fontsize=8.1)
    c.invert_yaxis()
    c.set_xlim(v.lower.min() - 0.013, v.upper.max() + 0.046)
    c.set_xlabel("10-year AUC (95% CI)")
    ax = original.clean(fig.add_axes([0.627, 0.115, 0.35, 0.259]), "y")
    loc = np.arange(3)
    for j, k in enumerate(m):
        v = enrich.query("scope=='pooled' and years==10 and model==@k").sort_values("fraction")
        ax.bar(
            loc + (j - 1.5) * 0.19,
            v.enrichment,
            0.17,
            label={"C0": "C0", "M1": "M1", "integer": "Integer", "Forest": "Forest"}[k],
            color=COLORS[k],
        )
        for x, height in zip(loc + (j - 1.5) * 0.19, v.enrichment):
            ax.text(x, height + 0.05, f"{height:.2f}", ha="center", va="bottom", rotation=90, fontsize=7.7)
    ax.set_xticks(loc, ["Top 1%", "Top 5%", "Top 10%"])
    ax.set_ylabel("Observed risk / overall risk")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.33)
    ax.legend(ncol=2, fontsize=7, loc="upper right", columnspacing=0.8, handlelength=1.1)
    original.save(fig, "Fig2", {})


def plot_net_benefit(a, d, years):
    for model, color, ls in [
        ("C0", C["blue"], "-."),
        ("M1", C["teal"], "-"),
        ("Assess all", C["muted"], "--"),
        ("Assess none", C["line"], ":"),
    ]:
        v = d[d.model == model]
        a.plot(v.threshold * 100, v.net_per_100000, color=color, ls=ls, label=model)
    original_thresholds = (
        (0.0005, 0.001, 0.002, 0.0025) if years == 10 else (0.0002, 0.0005, 0.001, 0.0015)
    )
    m1 = d[d.model == "M1"]
    marked = m1[np.any([np.isclose(m1.threshold, t) for t in original_thresholds], axis=0)]
    a.scatter(marked.threshold * 100, marked.net_per_100000, color=C["teal"], s=17, zorder=4)
    a.set_ylabel("Net benefit per 100,000")
    a.legend(ncol=2)


def supplementary_decision_curve(data):
    fig, (ax, b) = plt.subplots(2, 1, figsize=(6.5, 5.8), height_ratios=[1.15, 1],
                                sharex=True, layout="constrained")
    d = data[data.years == 10]
    plot_net_benefit(ax, d, 10)
    ax.set_title("A. Net benefit at 10 years", loc="left")
    original.clean(ax, "y")
    v = d[d.model == "M1-C0"].sort_values("threshold")
    x = v.threshold.to_numpy() * 100
    b.axhline(0, color=C["muted"], ls="--", lw=0.9)
    b.fill_between(x, v.lower_per_100000.to_numpy(), v.upper_per_100000.to_numpy(),
                   color=C["teal"], alpha=0.18, label="Pointwise 95% CI")
    b.plot(x, v.net_per_100000, color=C["teal"], label="M1 minus C0")
    b.set_title("B. Paired difference in net benefit", loc="left")
    b.set_xlabel("10-year risk threshold (%)")
    b.set_ylabel("Difference per 100,000")
    b.legend(ncol=2)
    original.clean(b, "y")
    original.save(fig, "S4_Fig", {})


def supplementary_calibration(dec):
    fig, ax = plt.subplots(figsize=(4.95, 4.75), layout="constrained")
    original.clean(ax, "both")
    ax.plot([0, 0.4], [0, 0.4], "--", lw=1, color=C["muted"])
    for model, marker in [("C0", "s"), ("M1", "o")]:
        d = dec.query("scope=='pooled' and years==10 and model==@model").sort_values("decile")
        ax.plot(100 * d.predicted, 100 * d.observed, marker=marker, markersize=5,
                lw=1.5, color=COLORS[model], label=LABEL[model])
    ax.set(xlim=(0, 0.4), ylim=(0, 0.4), aspect="equal",
           xlabel="Mean predicted 10-year risk (%)", ylabel="Observed 10-year risk (%)")
    ax.set_title("Ten-year calibration by risk decile", loc="left")
    ax.legend(loc="upper left")
    original.save(fig, "S2_Fig", {})


def main():
    original.figure1()
    composite(pd.read_csv(DATA / "performance.csv"), pd.read_csv(DATA / "enrichment.csv"))
    original.figure3()
    original.decision_curve("10_year", "Fig4", "Ten-year decision-curve analysis")
    original.spline()
    supplementary_calibration(pd.read_csv(DATA / "calibration_deciles.csv"))
    original.calibration5()
    supplementary_decision_curve(pd.read_csv(DATA / "decision_curves.csv"))
    original.decision_curve("5_year", "S5_Fig", "Five-year decision-curve analysis")
    original.sensitivity()


if __name__ == "__main__":
    main()
