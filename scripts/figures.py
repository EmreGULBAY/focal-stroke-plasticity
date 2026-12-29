import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from calibrate import save_figure as save_calibration_figure
from config import ROOT, load_config
from lesion import region_labels

CALIBRATION = ROOT / "results" / "calibration"
STAGE4 = ROOT / "results" / "stage4"
FIGURES = ROOT / "docs" / "figures"
COPIES = ROOT / "results" / "figures"

COLORS = {
    "healthy": "0.35",
    "frozen": "C0",
    "homeo": "C1",
    "spont": "C2",
    "therapy": "C3",
    "sham": "C4",
}
NAMES = {
    "healthy": "Healthy",
    "frozen": "Frozen",
    "homeo": "Homeostasis only",
    "spont": "Spontaneous",
    "therapy": "Therapy",
    "sham": "Sham",
}
TITLES = {
    "fc_similarity": "FC similarity",
    "homotopic_fc": "Homotopic FC",
    "modularity": "Modularity",
    "clustering": "Clustering",
    "efficiency": "Global efficiency",
    "betweenness": "Betweenness",
    "participation": "Participation",
    "strength_rank": "Strength rank correlation",
    "target_fc": "Target-network FC",
    "target_weight": "Target-network weight",
    "target_rate": "Target rate",
    "target_inhibition": "Target inhibition",
    "mean_rate": "Mean rate",
}


def require(path):
    if not path.exists():
        raise SystemExit(f"missing {path}; run the stage that produces it first")
    return path


def save(fig, name):
    FIGURES.mkdir(parents=True, exist_ok=True)
    COPIES.mkdir(parents=True, exist_ok=True)
    path = FIGURES / name
    fig.savefig(path, dpi=150)
    fig.savefig(COPIES / name, dpi=150)
    plt.close(fig)
    print("figure", path, flush=True)
    return path


def finish(fig, title, axes, name):
    handles, labels = [], []
    for axis in axes:
        for handle, label in zip(*axis.get_legend_handles_labels()):
            if label not in labels:
                handles.append(handle)
                labels.append(label)
    fig.suptitle(title)
    columns = len(labels) if len(labels) <= 5 else (len(labels) + 1) // 2
    fig.legend(handles, labels, loc="lower center", ncol=columns, frameon=False, fontsize=9)
    fig.tight_layout(rect=(0, 0.05 if columns == len(labels) else 0.08, 1, 1))
    return save(fig, name)


def site_name(config, site):
    return f"{site} ({region_labels()[config['lesion']['sites'][site]]})"


def select(table, **conditions):
    mask = np.ones(len(table), dtype=bool)
    for column, value in conditions.items():
        if column == "density":
            mask &= np.isclose(table[column], value)
        else:
            mask &= (table[column] == value).to_numpy()
    return table[mask]


def time_course(axis, summary, metric, arms, healthy=True):
    block = select(summary, metric=metric)
    for arm in arms:
        series = select(block, arm=arm).sort_values("cycle")
        x = series["cycle"].to_numpy()
        mean = series["mean"].to_numpy()
        std = series["std"].fillna(0.0).to_numpy()
        axis.plot(x, mean, marker="o", markersize=3, color=COLORS[arm], label=NAMES[arm])
        axis.fill_between(x, mean - std, mean + std, color=COLORS[arm], alpha=0.15, linewidth=0)
    if healthy:
        reference = select(block, arm="healthy")["mean"].mean()
        axis.axhline(reference, color=COLORS["healthy"], linestyle="--", linewidth=1, label="Healthy mean")
    axis.set_title(TITLES[metric])
    axis.set_xlabel("Cycle")


def figure1():
    saved = np.load(require(CALIBRATION / "baseline.npz"))
    sweep = pd.read_csv(require(CALIBRATION / "coupling_sweep.csv"))
    path = save_calibration_figure(
        sweep.to_dict("records"),
        float(saved["coupling"]),
        saved["empirical_fc"],
        saved["baseline_fc"],
        saved["history"],
        saved["control"],
    )
    COPIES.mkdir(parents=True, exist_ok=True)
    (COPIES / path.name).write_bytes(path.read_bytes())
    print("figure", path, flush=True)
    return path


def figure2(config, summary):
    site = config["stage4"]["figure_site"]
    block = select(summary, site=site, density=config["metrics"]["primary_density"])
    metrics = ["fc_similarity", "homotopic_fc", "target_rate", "modularity", "clustering", "efficiency"]
    fig, axes = plt.subplots(2, 3, figsize=(12, 6.4), sharex=True)
    for axis, metric in zip(axes.ravel(), metrics):
        time_course(axis, block, metric, ["frozen", "homeo", "spont"])
    for axis in axes[0]:
        axis.set_xlabel("")
    title = f"Spontaneous recovery after a {site_name(config, site)} lesion"
    return finish(fig, title, [axes[0, 0]], "figure2_recovery.png")


def figure3(config, summary):
    site = config["stage4"]["figure_site"]
    block = select(summary, site=site, density=config["metrics"]["primary_density"])
    metrics = ["fc_similarity", "target_fc", "target_weight", "target_rate"]
    fig, axes = plt.subplots(2, 2, figsize=(8.6, 6.4), sharex=True)
    for axis, metric in zip(axes.ravel(), metrics):
        time_course(axis, block, metric, ["homeo", "spont", "therapy", "sham"], healthy=False)
    for axis in axes[0]:
        axis.set_xlabel("")
    return finish(fig, f"Therapy after a {site_name(config, site)} lesion", [axes[0, 0]], "figure3_therapy.png")


def figure4(config, centrality):
    site = config["stage4"]["figure_site"]
    block = select(centrality, site=site)
    stats = block.groupby(["arm", "region", "label", "target"])["gain"].agg(["mean", "std"]).reset_index()
    arms = ["spont", "therapy", "sham"]
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), gridspec_kw={"width_ratios": [1.1, 1]})

    targets = stats[stats["target"]].drop_duplicates("region").sort_values("region")
    x = np.arange(len(targets))
    width = 0.25
    for offset, arm in enumerate(arms):
        series = select(stats, arm=arm).set_index("region").loc[targets["region"]]
        axes[0].bar(
            x + (offset - 1) * width,
            series["mean"],
            width=width,
            yerr=series["std"].fillna(0.0),
            capsize=2,
            color=COLORS[arm],
            label=NAMES[arm],
        )
    axes[0].axhline(0.0, color="0.4", linewidth=1)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(targets["label"], rotation=25, ha="right")
    axes[0].set_ylabel("Strength gain from healthy baseline")
    axes[0].set_title("Target network")

    top = select(stats, arm="spont").nlargest(10, "mean")["region"].to_numpy()[::-1]
    labels = stats.drop_duplicates("region").set_index("region").loc[top, "label"]
    y = np.arange(len(top))
    for offset, arm in enumerate(["frozen", "spont", "therapy"]):
        series = select(stats, arm=arm).set_index("region").loc[top]
        axes[1].barh(
            y + (offset - 1) * width,
            series["mean"],
            height=width,
            xerr=series["std"].fillna(0.0),
            capsize=1.5,
            color=COLORS[arm],
            label=NAMES[arm],
        )
    axes[1].axvline(0.0, color="0.4", linewidth=1)
    axes[1].set_yticks(y)
    axes[1].set_yticklabels(labels, fontsize=8)
    axes[1].set_xlabel("Strength gain from healthy baseline")
    axes[1].set_title("Ten regions with the largest spontaneous gain")

    title = f"Centrality at the last cycle after a {site_name(config, site)} lesion"
    return finish(fig, title, axes, "figure4_centrality.png")


def figure5(config, summary, contrasts):
    sites = config["stage4"]["sites"]
    density = config["metrics"]["primary_density"]
    last = select(summary, density=density, cycle=summary["cycle"].max())
    pairs = select(contrasts, density=density)
    arms = ["healthy", "frozen", "homeo", "spont"]
    x = np.arange(len(sites))
    tick_labels = [f"{site}\n{region_labels()[config['lesion']['sites'][site]]}" for site in sites]

    fig, axes = plt.subplots(2, 3, figsize=(12.5, 7))
    for axis, metric in zip(axes[0], ["fc_similarity", "homotopic_fc", "modularity"]):
        width = 0.2
        for offset, arm in enumerate(arms):
            series = select(last, metric=metric, arm=arm).set_index("site").loc[sites]
            axis.bar(
                x + (offset - 1.5) * width,
                series["mean"],
                width=width,
                yerr=series["std"].fillna(0.0),
                capsize=2,
                color=COLORS[arm],
                label=NAMES[arm],
            )
        values = select(last, metric=metric)
        values = values[values["arm"].isin(arms)]
        low = (values["mean"] - values["std"].fillna(0.0)).min()
        high = (values["mean"] + values["std"].fillna(0.0)).max()
        margin = 0.15 * (high - low)
        axis.set_ylim(low - margin, high + margin)
        axis.set_xticks(x)
        axis.set_xticklabels(tick_labels, fontsize=8)
        axis.set_title(TITLES[metric])

    for axis, metric in zip(axes[1], ["target_weight", "target_fc", "target_rate"]):
        for offset, (contrast, label, color) in enumerate(
            [("therapy-sham", "Therapy minus sham", "C4"), ("therapy-spont", "Therapy minus spontaneous", "C5")]
        ):
            series = select(pairs, metric=metric, contrast=contrast).set_index("site").loc[sites]
            axis.bar(
                x + (offset - 0.5) * 0.35,
                series["mean_difference"],
                width=0.35,
                yerr=series["std_difference"].fillna(0.0),
                capsize=3,
                color=color,
                label=label,
            )
        floor = select(pairs, metric=metric, contrast="therapy-sham").set_index("site").loc[sites, "noise_floor"]
        for position, limit in zip(x, floor):
            axis.fill_between(
                [position - 0.45, position + 0.45], -limit, limit, color="0.5", alpha=0.2, linewidth=0, label="Noise floor"
            )
        axis.axhline(0.0, color="0.4", linewidth=1)
        axis.set_xticks(x)
        axis.set_xticklabels(tick_labels, fontsize=8)
        axis.set_title(f"{TITLES[metric]} difference")

    return finish(fig, "Lesion site comparison at the last cycle", [axes[0, 0], axes[1, 0]], "figure5_sites.png")


def density_figure(config, contrasts):
    sites = config["stage4"]["sites"]
    densities = config["metrics"]["densities"]
    metrics = ["modularity", "clustering", "efficiency", "participation"]
    fig, axes = plt.subplots(len(sites), len(metrics), figsize=(12.5, 2.6 * len(sites)), sharex=True)
    axes = np.atleast_2d(axes)
    for row, site in enumerate(sites):
        for column, metric in enumerate(metrics):
            axis = axes[row, column]
            for contrast, label, color in [
                ("frozen-healthy", "Frozen minus healthy", "C0"),
                ("homeo-frozen", "Homeostasis minus frozen", "C1"),
                ("spont-homeo", "Spontaneous minus homeostasis", "C2"),
            ]:
                series = select(contrasts, site=site, metric=metric, contrast=contrast).sort_values("density")
                axis.errorbar(
                    series["density"] * 100,
                    series["mean_difference"],
                    yerr=series["std_difference"].fillna(0.0),
                    marker="o",
                    markersize=3,
                    capsize=2,
                    color=color,
                    label=label,
                )
            axis.axhline(0.0, color="0.4", linewidth=1)
            axis.set_xticks([density * 100 for density in densities])
            if row == 0:
                axis.set_title(TITLES[metric])
            if row == len(sites) - 1:
                axis.set_xlabel("Density (%)")
            if column == 0:
                axis.set_ylabel(site_name(config, site), fontsize=8)
    return finish(fig, "Density robustness of graph metrics at the last cycle", [axes[0, 0]], "figure_s1_density.png")


def main():
    config = load_config()
    summary = pd.read_csv(require(STAGE4 / "stage4_summary.csv"))
    contrasts = pd.read_csv(require(STAGE4 / "stage4_contrasts.csv"))
    centrality = pd.read_csv(require(STAGE4 / "stage4_centrality.csv"))
    figure1()
    figure2(config, summary)
    figure3(config, summary)
    figure4(config, centrality)
    figure5(config, summary, contrasts)
    density_figure(config, contrasts)


if __name__ == "__main__":
    main()
