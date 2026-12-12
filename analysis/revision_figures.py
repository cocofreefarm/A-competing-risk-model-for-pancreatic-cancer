from pathlib import Path
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd
from PIL import Image
import submission_figures as original

DATA = Path("results/revision")
BUILD = DATA / "figures"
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
    "M1": "Seven predictors (M1)",
    "integer": "Integer score",
    "Forest": "Survival forest",
}


def finish(fig, name):
    BUILD.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for item in fig.findobj(matplotlib.text.Text):
        if not item.get_visible() or not item.get_text() or item.get_clip_on():
            continue
        box = item.get_window_extent(renderer)
        if box.x0 < -2 or box.y0 < -2 or box.x1 > fig.bbox.x1 + 2 or box.y1 > fig.bbox.y1 + 2:
            raise ValueError(f"Text outside {name}: {item.get_text()}")
    path = BUILD / (name + ".tiff")
    fig.savefig(path, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)
    with Image.open(path) as im:
        rgb = im.convert("RGB")
    rgb.save(path, compression="tiff_lzw", dpi=(600, 600))


def composite(perf, enrich):
    r = pd.read_csv("results/csv/region_summary.csv").sort_values("region_index")
    fig = plt.figure(figsize=(8.6, 7.4))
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
    b.set_yticks(y, r.region_name, fontsize=7.8)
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
    ax = original.clean(fig.add_axes([0.642, 0.115, 0.331, 0.259]), "y")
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
            ax.text(x, height + 0.035, f"{height:.2f}", ha="center", va="bottom", fontsize=6.2)
    ax.set_xticks(loc, ["Top 1%", "Top 5%", "Top 10%"])
    ax.set_ylabel("Observed risk / overall risk")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.28)
    ax.legend(ncol=2, fontsize=7, loc="upper right", columnspacing=0.8, handlelength=1.1)
    finish(fig, "Figure2_CompositeModelSummary_10Year")


def calibration(dec, years):
    axes_n = 2 if years == 10 else 1
    fig, axes = plt.subplots(
        1, axes_n, figsize=(7.8 if axes_n == 2 else 4.9, 4.1), layout="constrained", squeeze=False
    )
    ax = axes[0, 0]
    for m, marker in [("C0", "s"), ("M1", "o")]:
        d = dec.query("scope=='pooled' and years==@years and model==@m").sort_values("decile")
        ax.plot(
            100 * d.predicted,
            100 * d.observed,
            marker=marker,
            markersize=4,
            lw=1.3,
            color=COLORS[m],
            label=m,
        )
    ax.set_title("Geographic validation", loc="left")
    if axes_n == 2:
        a = axes[0, 1]
        for f, m, lab in [
            ("m1_calibration", "M1", "Original M1"),
            ("m1_recalibrated_calibration", "Update", "Updated M1"),
        ]:
            d = (
                pd.read_csv(Path("results/csv") / (f + ".csv"))
                .query("horizon=='10_year'")
                .sort_values("calibration_decile")
            )
            a.plot(
                100 * d.predicted_mean,
                100 * d.observed_risk,
                marker="o" if m == "M1" else "^",
                markersize=4,
                lw=1.3,
                color=COLORS[m],
                label=lab,
            )
        a.set_title("Model update on the same data", loc="left")
        ratios = pd.read_csv("results/csv/recalibration_summary.csv").set_index("metric").value
        before = ratios["original_top_decile_pred_obs_ratio_10_year"]
        after = ratios["recalibrated_top_decile_pred_obs_ratio_10_year"]
        a.text(
            0.97,
            0.04,
            f"Highest decile, predicted / observed\nOriginal {before:.2f}   Updated {after:.2f}",
            ha="right",
            va="bottom",
            transform=a.transAxes,
            fontsize=8,
        )
    limit = max(max(a.get_xlim()[1], a.get_ylim()[1]) for a in axes.flat)
    for a in axes.flat:
        original.clean(a, "both")
        a.plot([0, limit], [0, limit], ls="--", lw=0.8, color=C["line"], zorder=0)
        a.set(
            xlim=(0, limit),
            ylim=(0, limit),
            aspect="equal",
            xlabel=f"Mean predicted {years}-year risk (%)",
            ylabel=f"Observed {years}-year risk (%)",
        )
        a.legend(loc="upper left")
    finish(
        fig,
        "Figure3_Calibration_10Year" if years == 10 else "SupplementaryFigureS2_Calibration_5Year",
    )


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


def decision(data, years):
    fig, (a, b) = plt.subplots(
        2, 1, figsize=(6.5, 5.7), height_ratios=[1.3, 1], sharex=True, layout="constrained"
    )
    d = data.query("years==@years")
    plot_net_benefit(a, d, years)
    a.set_title("A. First-stage risk stratification", loc="left")
    v = d[d.model == "M1-C0"]
    b.axhline(0, color=C["muted"], ls="--", lw=0.8)
    b.fill_between(
        v.threshold.to_numpy() * 100,
        v.lower_per_100000.to_numpy(),
        v.upper_per_100000.to_numpy(),
        color=C["teal"],
        alpha=0.17,
        label="Pointwise 95% CI",
    )
    b.plot(v.threshold * 100, v.net_per_100000, color=C["teal"], label="M1 minus C0")
    b.set_title("B. Increment over age and sex", loc="left")
    b.set_xlabel(f"{years}-year risk threshold (%)")
    b.set_ylabel("Difference per 100,000")
    b.legend()
    for ax in (a, b):
        original.clean(ax, "y")
    finish(
        fig,
        (
            "Figure4_DecisionCurve_10Year"
            if years == 10
            else "SupplementaryFigureS3_DecisionCurve_5Year"
        ),
    )


def supplementary_decision_curve(data):
    fig, ax = plt.subplots(figsize=(6.5, 3.35), layout="constrained")
    plot_net_benefit(ax, data[data.years == 10], 10)
    ax.set_title("First-stage risk stratification", loc="left")
    ax.set_xlabel("10-year risk threshold (%)")
    original.clean(ax, "y")
    finish(fig, "SupplementaryFigureS6_DecisionCurveComparison_10Year")


def main():
    perf = pd.read_csv(DATA / "performance.csv")
    enrich = pd.read_csv(DATA / "enrichment.csv")
    dec = pd.read_csv(DATA / "calibration_deciles.csv")
    dca = pd.read_csv(DATA / "decision_curves.csv")
    composite(perf, enrich)
    for years in (5, 10):
        calibration(dec, years)
        decision(dca, years)
    supplementary_decision_curve(dca)


if __name__ == "__main__":
    main()
