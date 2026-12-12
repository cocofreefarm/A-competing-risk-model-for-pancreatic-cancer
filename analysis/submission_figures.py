from pathlib import Path
import sys
import json
import PIL
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from matplotlib.ticker import FuncFormatter, MultipleLocator
from PIL import Image

ROOT = Path.cwd()
WORK = ROOT / "results" / "csv"
BUILD = ROOT / "results" / "submission_figures"
BUILD.mkdir(exist_ok=True)
C = dict(
    teal="#168F98",
    coral="#DE806B",
    purple="#9483BE",
    gold="#DDA852",
    blue="#759ECA",
    ink="#293A42",
    muted="#647580",
    line="#AFBCC2",
    grid="#E9EFF1",
    pale_teal="#EAF6F5",
    pale_coral="#FFF3EE",
    pale_blue="#EFF5FB",
    pale_purple="#F4F0F9",
)
plt.rcParams.update(
    {
        "font.family": "Arial",
        "font.size": 9,
        "axes.labelsize": 9,
        "axes.titlesize": 10,
        "axes.titleweight": "bold",
        "axes.edgecolor": C["line"],
        "axes.linewidth": 0.7,
        "axes.labelcolor": C["ink"],
        "text.color": C["ink"],
        "xtick.color": C["muted"],
        "ytick.color": C["muted"],
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "xtick.major.width": 0.7,
        "ytick.major.width": 0.7,
        "xtick.major.size": 3,
        "ytick.major.size": 3,
        "lines.solid_capstyle": "round",
        "lines.solid_joinstyle": "round",
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "legend.frameon": False,
        "legend.fontsize": 8,
        "savefig.facecolor": "white",
        "pdf.fonttype": 42,
        "svg.fonttype": "none",
    }
)

AUDIT = {}


def read(name):
    return pd.read_csv(ROOT / "results" / "csv" / (name + ".csv"))


def clean(ax, grid="y"):
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_axisbelow(True)
    if grid:
        ax.grid(axis=grid, color=C["grid"], linewidth=0.65)
    return ax


def panel(fig, x, y, letter, title, size=10):
    fig.text(x, y, letter + ".", fontsize=11.5, weight="bold", va="top")
    fig.text(x + 0.034, y - 0.002, title, fontsize=size, weight="bold", va="top")


def save(fig, name, facts):
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    texts = [a for a in fig.findobj(matplotlib.text.Text) if a.get_visible() and a.get_text()]
    bounds = fig.bbox
    clipped = []
    for t in texts:
        if t.get_clip_on():
            continue
        b = t.get_window_extent(renderer)
        if b.x0 < -1 or b.y0 < -1 or b.x1 > bounds.x1 + 1 or b.y1 > bounds.y1 + 1:
            clipped.append(t.get_text())
    if clipped:
        raise RuntimeError(f"{name}: text outside canvas: {clipped}")
    tiff_path = BUILD / (name + ".tiff")
    fig.savefig(tiff_path, dpi=600, pil_kwargs={"compression": "tiff_lzw"})
    with Image.open(tiff_path) as im:
        rgb = im.convert("RGB")
    rgb.save(tiff_path, compression="tiff_lzw", dpi=(600, 600))
    AUDIT[name] = {
        "text": [t.get_text() for t in texts],
        "facts": facts,
        "width_inches": fig.get_figwidth(),
        "height_inches": fig.get_figheight(),
        "clipped_text": clipped,
    }
    plt.close(fig)
    print("Rendered", name, flush=True)


def figure1():
    f = read("cohort_flow").set_index("step").n
    o = read("cohort_overview").set_index("metric").value
    fig = plt.figure(figsize=(7.8, 6.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.text(0.04, 0.962, "Study cohort flow", fontsize=13, weight="bold", va="top")

    def arrow(points, color=C["line"], head=True):
        for a, b in zip(points[:-2], points[1:-1]):
            ax.plot([a[0], b[0]], [a[1], b[1]], color=color, lw=0.9, zorder=1)
        ax.add_patch(
            FancyArrowPatch(
                points[-2],
                points[-1],
                arrowstyle="-|>" if head else "-",
                mutation_scale=7,
                linewidth=0.9,
                color=color,
                shrinkA=0,
                shrinkB=0,
                zorder=1,
            )
        )

    def box(x, y, w, h, title, count, fill, border, ts=9.2, cs=13):
        ax.add_patch(
            FancyBboxPatch(
                (x, y),
                w,
                h,
                boxstyle="round,pad=0.007,rounding_size=0.009",
                linewidth=0.7,
                edgecolor=border,
                facecolor=fill,
                zorder=2,
            )
        )
        ax.text(
            x + w / 2,
            y + h * 0.72,
            title,
            ha="center",
            va="center",
            fontsize=ts,
            weight="bold",
            zorder=3,
        )
        count_color = {
            C["blue"]: "#507DA5",
            C["teal"]: "#157F86",
            C["coral"]: "#B76554",
            C["purple"]: "#756599",
        }[border]
        ax.text(
            x + w / 2,
            y + h * 0.28,
            count,
            ha="center",
            va="center",
            fontsize=cs,
            weight="bold",
            color=count_color,
            zorder=3,
        )

    x = 0.07
    w = 0.49
    h = 0.105
    ys = [0.793, 0.62, 0.447, 0.274]
    cx = x + w / 2
    titles = [
        "Participants assessed for eligibility",
        "After removing duplicate records",
        "After baseline cancer exclusion",
        "Final analytic cohort",
    ]
    ns = [
        int(f["Raw rows"]),
        int(f["Rows after deduplication"]),
        int(f["Rows after deduplication"] - f["Excluded baseline cancer"]),
        int(f["Final primary cohort"]),
    ]
    for i, (y, t, n) in enumerate(zip(ys, titles, ns)):
        box(
            x,
            y,
            w,
            h,
            t,
            f"N = {n:,}",
            C["pale_blue"] if i < 3 else C["pale_teal"],
            C["blue"] if i < 3 else C["teal"],
        )
    side_titles = [
        "Duplicate records removed",
        "Baseline cancer at recruitment excluded",
        "Non-positive follow-up excluded",
    ]
    side_ns = [
        int(f["Removed duplicate participants"]),
        int(f["Excluded baseline cancer"]),
        int(f["Excluded non-positive follow-up"]),
    ]
    for i in range(3):
        by = (ys[i] + ys[i + 1] + h) / 2
        arrow([(cx, ys[i] - 0.007), (cx, ys[i + 1] + h + 0.008)])
        arrow([(cx, by), (0.667, by)])
        title = side_titles[i]
        if i == 1:
            title = "Baseline cancer at recruitment\nexcluded"
        box(
            0.674,
            by - 0.041,
            0.27,
            0.082,
            title,
            f"n = {side_ns[i]:,}",
            C["pale_coral"],
            C["coral"],
            ts=7.7,
            cs=11,
        )
    ax.add_patch(
        FancyBboxPatch(
            (0.636, 0.225),
            0.318,
            0.113,
            boxstyle="round,pad=0.008,rounding_size=0.009",
            linewidth=0.7,
            edgecolor=C["line"],
            facecolor="#FAFCFD",
            zorder=2,
        )
    )
    ax.text(
        0.795,
        0.320,
        "Primary prediction model",
        ha="center",
        va="center",
        fontsize=8.6,
        weight="bold",
    )
    ax.text(
        0.795,
        0.269,
        "Baseline age, sex, smoking, BMI,\ndiabetes phenotype, gallbladder disease,\nand first-degree family cancer history",
        ha="center",
        va="center",
        fontsize=7.8,
        linespacing=1.45,
    )
    arrow([(0.567, 0.326), (0.604, 0.326), (0.604, 0.285), (0.628, 0.285)])
    ax.text(0.5, 0.208, "Follow-up outcomes", ha="center", fontsize=9.5, weight="bold")
    arrow([(cx, 0.267), (cx, 0.167)], head=False)
    ax.plot([0.183, 0.817], [0.167, 0.167], color=C["line"], lw=0.9)
    outcomes = [
        (
            "Incident pancreatic cancer",
            int(o["final_primary_c25_events"]),
            C["pale_coral"],
            C["coral"],
        ),
        (
            "Competing deaths before\npancreatic cancer",
            int(o["final_primary_competing_deaths"]),
            C["pale_purple"],
            C["purple"],
        ),
        ("Censored", int(o["final_primary_censored"]), C["pale_blue"], C["blue"]),
    ]
    for xx, (title, n, fill, border) in zip([0.05, 0.367, 0.684], outcomes):
        arrow([(xx + 0.133, 0.167), (xx + 0.133, 0.142)])
        box(xx, 0.035, 0.266, 0.099, title, f"N = {n:,}", fill, border, ts=8, cs=12)
    save(
        fig,
        "Figure1_CohortFlow",
        {"cohort_counts": ns, "exclusions": side_ns, "outcomes": [v[1] for v in outcomes]},
    )


def regional_panel_axes(fig, regions):
    y = np.arange(10)
    a = fig.add_axes([0.185, 0.552, 0.181, 0.327])
    e = fig.add_axes([0.412, 0.552, 0.093, 0.327], sharey=a)
    b = fig.add_axes([0.698, 0.552, 0.275, 0.327])
    for ax in [a, e, b]:
        clean(ax, "x")
        ax.set_ylim(9.6, -0.6)
        ax.spines["left"].set_visible(False)
        ax.tick_params(axis="y", length=0)
        for yy in y:
            ax.axhline(yy, color="#F1F4F5", lw=0.6, zorder=0)
    a.hlines(y, 0, regions.participants, color="#C8DCEF", lw=2.6)
    a.scatter(
        regions.participants, y, s=29, color=C["blue"], edgecolors="white", linewidth=0.6, zorder=3
    )
    a.set_yticks(y, regions.region_name, fontsize=7.8)
    a.set_xlim(0, 70000)
    a.set_xticks([0, 35000, 70000], ["0", "35,000", "70,000"], fontsize=7)
    a.set_xlabel("Participants", fontsize=8.3, labelpad=8)
    e.scatter(
        regions.c25_events,
        y,
        s=27,
        color=C["coral"],
        marker="D",
        edgecolors="white",
        linewidth=0.5,
        zorder=3,
    )
    e.set_xlim(0, 200)
    e.set_xticks([0, 100, 200])
    e.tick_params(labelleft=False, labelsize=7)
    e.set_xlabel("Pancreatic cancer\nevents", fontsize=8, labelpad=8)
    return b, y


def figure2():
    regions = read("region_summary").sort_values("region_index")
    metrics = read("regional_model_metrics")
    metrics = metrics[(metrics.metric == "AUC") & (metrics.horizon == "10_year")]
    regional = metrics.pivot(index="region_index", columns="model", values="value").sort_index()
    base = read("model_performance")
    comp = read("final_model_comparison")
    comp = comp[(comp.horizon == "10_year") & (comp.metric == "AUC")].set_index("model").value
    values = [
        base[
            (base.model == "C0") & (base.horizon == "10_year") & (base.metric == "AUC")
        ].value.iloc[0],
        comp["M1_primary"],
        comp["M1_recalibrated"],
        comp["simplified_score"],
        comp["ranger_survival_forest"],
    ]
    fig = plt.figure(figsize=(8.6, 7.4))
    panel(fig, 0.03, 0.97, "A", "Participants and events by study region", size=9.5)
    panel(fig, 0.57, 0.97, "B", "Regional discrimination", size=9.5)
    panel(fig, 0.03, 0.454, "C", "Model comparison", size=9.5)
    panel(fig, 0.57, 0.454, "D", "High-risk enrichment", size=9.5)
    b, y = regional_panel_axes(fig, regions)
    for yy, m, c in zip(y, regional.M1, regional.C0):
        b.plot([c, m], [yy, yy], color="#C6D2D6", lw=1.3, zorder=1)
    b.scatter(regional.C0, y, s=29, facecolors="white", edgecolors=C["blue"], linewidth=1, zorder=2)
    b.scatter(regional.M1, y, s=27, color=C["teal"], edgecolors="white", linewidth=0.4, zorder=3)
    b.set_yticks(y, regions.region_name, fontsize=7.8)
    b.set_xlim(0.595, 0.82)
    b.set_xticks([0.60, 0.65, 0.70, 0.75, 0.80])
    b.set_xlabel("10-year AUC", labelpad=8, fontsize=8.5)
    b.legend(
        handles=[
            Line2D([], [], marker="o", ls="", color=C["teal"], label="M1", ms=5),
            Line2D([], [], marker="o", ls="", mfc="white", mec=C["blue"], label="C0", ms=5),
        ],
        loc="lower right",
        bbox_to_anchor=(1, 1.05),
        ncol=2,
        handletextpad=0.35,
        columnspacing=1.2,
        fontsize=8,
    )
    c = clean(fig.add_axes([0.228, 0.115, 0.277, 0.259]), "x")
    c.spines["left"].set_visible(False)
    c.tick_params(axis="y", length=0)
    names = [
        "C0 age + sex",
        "M1 primary",
        "M1 recalibrated",
        "Simplified score",
        "Random survival forest",
    ]
    colors = [C["blue"], C["teal"], C["coral"], C["purple"], C["gold"]]
    c.set_xlim(0.50, 0.805)
    c.set_ylim(4.6, -0.6)
    c.set_yticks(np.arange(5), names, fontsize=8.1)
    c.set_xticks([0.5, 0.6, 0.7, 0.8])
    c.set_xlabel("10-year AUC", labelpad=8, fontsize=8.5)
    c.axvline(0.70, color=C["line"], ls=(0, (2, 3)), lw=0.85, zorder=0)
    for i, (value, color) in enumerate(zip(values, colors)):
        c.axhline(i, color="#F1F4F5", lw=0.7, zorder=0)
        c.scatter([value], [i], s=42, color=color, edgecolor="white", lw=0.7, zorder=3)
        c.text(value + 0.013, i, f"{value:.4f}", va="center", fontsize=8.1, color=C["ink"])
    d = clean(fig.add_axes([0.642, 0.115, 0.331, 0.259]), "y")
    width = 0.23
    enrich = {}
    for j, (fn, label, color) in enumerate(
        [
            ("m1_risk_enrichment", "M1", C["teal"]),
            ("simplified_score_risk_enrichment", "Simplified score", C["purple"]),
            ("ranger_risk_enrichment", "Random survival forest", C["gold"]),
        ]
    ):
        dt = read(fn)
        dt = dt[dt.horizon == "10_year"].sort_values("threshold")
        v = dt.enrichment_vs_overall.to_numpy()
        enrich[label] = v.tolist()
        xx = np.arange(3) + (j - 1) * width
        d.bar(xx, v, width=0.195, color=color, edgecolor="none", label=label, zorder=2)
        for px, pv in zip(xx, v):
            d.text(px, pv + 0.085, f"{pv:.2f}", ha="center", fontsize=7.1)
    d.set_ylim(0, 4.3)
    d.set_yticks([0, 1, 2, 3, 4])
    d.set_xticks([0, 1, 2], ["Top 1%", "Top 5%", "Top 10%"], fontsize=8)
    d.set_ylabel("Observed risk enrichment", fontsize=8.5, labelpad=7)
    d.set_xlabel("Risk group", fontsize=8.5, labelpad=8)
    d.legend(
        loc="lower right",
        bbox_to_anchor=(1.02, 1.02),
        fontsize=7.5,
        ncol=1,
        handlelength=0.9,
        labelspacing=0.25,
        handletextpad=0.45,
        borderaxespad=0,
    )
    save(
        fig,
        "Figure2_CompositeModelSummary_10Year",
        {
            "region_participants": regions.participants.tolist(),
            "region_events": regions.c25_events.tolist(),
            "regional_M1": regional.M1.tolist(),
            "regional_C0": regional.C0.tolist(),
            "model_auc": values,
            "enrichment": enrich,
        },
    )


def calibration(ax, horizon, after=False):
    dt = read("m1_calibration")
    dt = dt[dt.horizon == horizon].sort_values("predicted_mean")
    clean(ax, "both")
    limit = 0.0042 if horizon == "10_year" else 0.00165
    tick = 0.001 if horizon == "10_year" else 0.0004
    ax.plot([0, limit], [0, limit], color="#9AAAB1", lw=0.95, ls=(0, (3, 3)), zorder=0)
    ax.plot(
        dt.predicted_mean,
        dt.observed_risk,
        "-o",
        color=C["teal"],
        lw=1.65,
        ms=4.8,
        markeredgecolor="white",
        markeredgewidth=0.7,
        label="Original M1",
        zorder=3,
    )
    if after:
        recal = read("m1_recalibrated_calibration").sort_values("predicted_mean")
        ax.plot(
            recal.predicted_mean,
            recal.observed_risk,
            "-D",
            color=C["coral"],
            lw=1.55,
            ms=4,
            markeredgecolor="white",
            markeredgewidth=0.65,
            label="Recalibrated M1",
            zorder=4,
        )
    ax.set_xlim(-limit * 0.015, limit)
    ax.set_ylim(-limit * 0.015, limit)
    ax.set_aspect("equal", adjustable="box")
    ticks = np.arange(0, limit, tick)
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    fmt = FuncFormatter(lambda x, pos: f"{x*100:.1f}%" if horizon == "10_year" else f"{x*100:.2f}%")
    ax.xaxis.set_major_formatter(fmt)
    ax.yaxis.set_major_formatter(fmt)
    year = "10-year" if horizon == "10_year" else "5-year"
    ax.set_xlabel("Mean predicted " + year + " risk", labelpad=9)
    ax.set_ylabel("Observed " + year + " cumulative incidence", labelpad=9)
    return dt


def figure3():
    fig = plt.figure(figsize=(7.9, 4.2))
    panel(fig, 0.045, 0.953, "A", "Original M1 calibration", size=9.5)
    panel(fig, 0.547, 0.953, "B", "Before and after monotone recalibration", size=9.4)
    a = fig.add_axes([0.092, 0.172, 0.365, 0.686])
    b = fig.add_axes([0.595, 0.172, 0.365, 0.686])
    orig = calibration(a, "10_year")
    calibration(b, "10_year", True)
    perf = (
        read("model_performance")
        .query("model=='M1' and horizon=='10_year'")
        .set_index("metric")
        .value
    )
    ratio = read("recalibration_summary").set_index("metric").value
    before = ratio["original_top_decile_pred_obs_ratio_10_year"]
    after = ratio["recalibrated_top_decile_pred_obs_ratio_10_year"]
    a.text(
        0.07,
        0.93,
        f"Top-decile P/O = {before:.2f}\nAUC = {perf['AUC']:.4f}\nBrier = {perf['Brier']:.6f}",
        transform=a.transAxes,
        va="top",
        fontsize=8.2,
        linespacing=1.65,
    )
    b.legend(loc="upper left", fontsize=8, handlelength=1.6, labelspacing=0.45, borderpad=0.25)
    b.text(
        0.53,
        0.105,
        f"Top-decile P/O:\nOriginal = {before:.2f}\nRecalibrated = {after:.2f}",
        transform=b.transAxes,
        va="bottom",
        fontsize=8,
        linespacing=1.6,
    )
    save(
        fig,
        "Figure3_Calibration_10Year",
        {
            "original": orig.to_dict("records"),
            "recalibrated": read("m1_recalibrated_calibration").to_dict("records"),
        },
    )


def decision_curve(horizon, name, title):
    d = read("decision_curve_analysis")
    d = d[d.horizon == horizon]
    selected = read("decision_curve_summary")
    selected = selected[selected.horizon == horizon].sort_values("threshold_percent")
    fig = plt.figure(figsize=(6.2, 4.6))
    ax = clean(fig.add_axes([0.135, 0.158, 0.82, 0.693]), "both")
    fig.text(0.07, 0.947, title, fontsize=11, weight="bold", va="top")
    for strat, color, ls, lw in [
        ("Treat all", C["coral"], (0, (4, 3)), 1.3),
        ("Treat none", C["muted"], (0, (1.5, 2.5)), 1.15),
        ("M1", C["teal"], "-", 1.8),
    ]:
        v = d[d.strategy == strat].sort_values("threshold_percent")
        ax.plot(
            v.threshold_percent,
            v.net_benefit_per_100000,
            color=color,
            ls=ls,
            lw=lw,
            label=strat,
            zorder=3 if strat == "M1" else 2,
        )
    ax.scatter(
        selected.threshold_percent,
        selected.net_benefit_per_100000,
        s=29,
        color=C["teal"],
        edgecolor="white",
        linewidth=0.7,
        zorder=5,
    )
    handles, labels = ax.get_legend_handles_labels()
    order = [labels.index(s) for s in ["M1", "Treat all", "Treat none"]]
    ax.legend(
        [handles[i] for i in order],
        [labels[i] for i in order],
        loc="upper right",
        fontsize=8.7,
        handlelength=2.2,
    )
    ax.text(
        0.62,
        0.78,
        "Selected thresholds:\n"
        + "\n".join(
            f"{r.threshold_percent:.2f}%: {r.net_benefit_per_100000:.1f}"
            for r in selected.itertuples()
        ),
        transform=ax.transAxes,
        va="top",
        fontsize=8.5,
        linespacing=1.7,
    )
    if horizon == "10_year":
        ax.set_xlim(0.035, 0.517)
        ax.set_ylim(-24, 94)
        ax.set_xticks([0.1, 0.2, 0.3, 0.4, 0.5])
        ax.set_yticks([-20, 0, 20, 40, 60, 80])
        ax.set_xlabel("10-year risk threshold (%)", labelpad=10)
    else:
        ax.set_xlim(0.013, 0.207)
        ax.set_ylim(-13, 36)
        ax.set_xticks([0.05, 0.1, 0.15, 0.2])
        ax.set_yticks([-10, 0, 10, 20, 30])
        ax.set_xlabel("5-year risk threshold (%)", labelpad=10)
    ax.set_ylabel("Net benefit per 100,000 participants", labelpad=11)
    save(fig, name, {"curve": d.to_dict("records"), "selected": selected.to_dict("records")})


def spline():
    fig = plt.figure(figsize=(7.8, 3.65))
    panel(fig, 0.045, 0.942, "A", "Age spline effect", size=10)
    panel(fig, 0.55, 0.942, "B", "BMI spline effect", size=10)
    a = clean(fig.add_axes([0.105, 0.20, 0.36, 0.64]), "y")
    b = clean(fig.add_axes([0.612, 0.20, 0.35, 0.64]), "y")
    facts = {}
    for ax, name, xlabel in [(a, "age", "Age (years)"), (b, "bmi", "BMI (kg/m^2)")]:
        d = pd.read_csv(WORK / (name + "_spline.csv"))
        facts[name] = d.to_dict("records")
        ax.axhline(1, color="#99A9B0", ls=(0, (3, 3)), lw=1)
        ax.plot(d.x, d.relative_hazard, color=C["teal"], lw=2)
        ax.set_xlabel(xlabel, labelpad=10)
        ax.set_ylabel("Relative hazard ratio", labelpad=10)
        if name == "age":
            ax.set_xlim(33.5, 81)
            ax.set_ylim(0.1, 3.95)
            ax.set_xticks([40, 50, 60, 70, 80])
            ax.set_yticks(np.arange(0.5, 4, 0.5))
        else:
            ax.set_xlim(16.3, 35.8)
            ax.set_ylim(0.795, 1.175)
            ax.set_xticks([20, 25, 30, 35])
            ax.set_yticks(np.arange(0.8, 1.16, 0.05))
    save(fig, "SupplementaryFigureS1_M1SplineEffects", facts)


def calibration5():
    fig = plt.figure(figsize=(4.95, 4.75))
    ax = fig.add_axes([0.165, 0.165, 0.76, 0.71])
    fig.text(0.08, 0.954, "Five-year calibration of M1", fontsize=11, weight="bold", va="top")
    d = calibration(ax, "5_year")
    perf = (
        read("model_performance")
        .query("model=='M1' and horizon=='5_year'")
        .set_index("metric")
        .value
    )
    ax.text(
        0.065,
        0.94,
        f"AUC = {perf['AUC']:.4f}\nBrier = {perf['Brier']:.6f}",
        transform=ax.transAxes,
        va="top",
        fontsize=9,
        linespacing=1.6,
    )
    save(fig, "SupplementaryFigureS2_Calibration_5Year", d.to_dict("records"))


def sensitivity():
    d = (
        read("sensitivity_summary")
        .set_index("analysis")
        .loc[["primary", "exclude_1_year", "exclude_3_year"]]
    )
    fig = plt.figure(figsize=(6.65, 4.1))
    ax = clean(fig.add_axes([0.215, 0.185, 0.718, 0.58]), "x")
    fig.text(
        0.055,
        0.954,
        "Predicted vs observed 10-year risk in highest M1 decile",
        fontsize=10.2,
        weight="bold",
        va="top",
    )
    y = np.arange(3)
    p = d.top_decile_pred_10_year.to_numpy()
    o = d.top_decile_obs_10_year.to_numpy()
    for yy, lo, hi in zip(y, o, p):
        ax.plot([lo, hi], [yy, yy], color="#CCD8DC", lw=2.5, zorder=2)
    ax.scatter(
        p,
        y,
        s=51,
        marker="D",
        color=C["gold"],
        edgecolor="white",
        lw=0.8,
        label="Predicted",
        zorder=3,
    )
    ax.scatter(
        o,
        y,
        s=56,
        marker="o",
        color=C["teal"],
        edgecolor="white",
        lw=0.8,
        label="Observed",
        zorder=3,
    )
    for yy, pv, ov in zip(y, p, o):
        ax.text(pv, yy - 0.17, f"{pv:.2%}", ha="center", fontsize=9, color=C["ink"])
        ax.text(ov, yy + 0.27, f"{ov:.2%}", ha="center", fontsize=9, color=C["ink"])
    ax.set_yticks(y, ["Primary", "Exclude 1 year", "Exclude 3 years"], fontsize=9)
    ax.set_ylim(2.55, -0.5)
    ax.set_xlim(0, 0.00405)
    ax.set_xticks(np.arange(0, 0.0041, 0.001))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, pos: f"{v*100:.1f}%"))
    ax.set_xlabel("10-year risk in highest decile", labelpad=11)
    ax.tick_params(axis="y", length=0, pad=12)
    ax.spines["left"].set_visible(False)
    ax.legend(
        loc="lower right",
        bbox_to_anchor=(1, 1.10),
        ncol=2,
        fontsize=9,
        handletextpad=0.6,
        columnspacing=1.6,
    )
    save(
        fig, "SupplementaryFigureS4_SensitivityTopDecile_10Year", d.reset_index().to_dict("records")
    )


if __name__ == "__main__":
    control = ROOT / "results" / "control"
    control.mkdir(exist_ok=True, parents=True)
    pd.DataFrame(
        [
            ("Python", "3.8.20", sys.version.split()[0]),
            ("matplotlib", "3.7.5", matplotlib.__version__),
            ("numpy", "1.24.3", np.__version__),
            ("pandas", "2.0.3", pd.__version__),
            ("Pillow", "10.4.0", PIL.__version__),
        ],
        columns=["package", "reference", "installed"],
    ).to_csv(control / "plot_versions.csv", index=False)
    figure1()
    figure2()
    figure3()
    decision_curve("10_year", "Figure4_DecisionCurve_10Year", "Ten-year decision-curve analysis")
    spline()
    calibration5()
    decision_curve(
        "5_year", "SupplementaryFigureS3_DecisionCurve_5Year", "Five-year decision-curve analysis"
    )
    sensitivity()
    (control / "submission_figure_data.json").write_text(
        json.dumps(AUDIT, default=lambda x: x.item(), ensure_ascii=False), encoding="utf8"
    )
