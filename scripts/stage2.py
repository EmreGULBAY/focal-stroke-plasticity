import json

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from config import ROOT, load_config
from lesion import (
    apply_lesion,
    lesion_drive,
    region_labels,
    silence_state,
    surviving_regions,
    target_network,
)
from metrics import baseline_modules, compute_metrics, node_strength, surviving_fc
from model import functional_connectivity, load_connectome, seed_numba
from plasticity import hebbian_step, simulate

RESULTS = ROOT / "results" / "stage2"
FIGURES = ROOT / "docs" / "figures"
BASELINE = ROOT / "results" / "calibration" / "baseline.npz"


def load_baseline():
    if not BASELINE.exists():
        raise SystemExit(f"missing {BASELINE}; run scripts/calibrate.py first")
    saved = np.load(BASELINE)
    state = (saved["E"], saved["I"], saved["ou_e"], saved["ou_i"], saved["inhibition"])
    return saved, state, saved["weights"], float(saved["coupling"]), saved["baseline_fc"]


def arm_settings(arm):
    if arm == "healthy":
        return False, True, True
    if arm == "frozen":
        return True, False, False
    if arm == "homeo":
        return True, True, False
    if arm == "spont":
        return True, True, True
    raise ValueError(f"unknown arm {arm}")


def run_arm(arm, config, anatomy, baseline_fc, state0, weights0, coupling, modules, baseline_strength, baseline_rates):
    lesioned, homeostasis, hebbian = arm_settings(arm)
    n_regions = config["data"]["n_regions"]
    site = config["lesion"]["sites"][config["stage2"]["site"]]
    keep = surviving_regions(n_regions, site) if lesioned else np.arange(n_regions)
    target = target_network(anatomy, site, config["therapy"]["target_size"])
    weights = weights0.copy()
    scaffold = anatomy.copy()
    state = tuple(array.copy() for array in state0)
    drive = np.full(n_regions, config["model"]["background_input"])
    if lesioned:
        weights, _ = apply_lesion(weights, anatomy, site, config["lesion"]["diaschisis"])
        scaffold, _ = apply_lesion(scaffold, anatomy, site, config["lesion"]["diaschisis"])
        state = silence_state(state, site)
        drive = lesion_drive(n_regions, config["model"]["background_input"], site, config["stage2"]["silence_drive"])
    eta = config["homeostasis"]["eta_recovery_per_ms"] if homeostasis else 0.0
    seed_numba(config["stage2"]["noise_seed"])
    epoch_s = config["protocol"]["epoch_s"]
    n_cycles = config["protocol"]["n_epochs"] // config["therapy"]["session_every_n_epochs"]
    rows = []
    for cycle in range(1, n_cycles + 1):
        rest = []
        for phase in range(config["therapy"]["session_every_n_epochs"]):
            state, activity = simulate(state, weights, coupling, drive, config, eta, epoch_s)
            if lesioned:
                state = silence_state(state, site)
            if phase >= 2:
                rest.append(activity)
            if hebbian:
                fc_epoch = surviving_fc(activity, keep)
                weights = hebbian_step(weights, fc_epoch, scaffold, config)
                if lesioned:
                    weights[site, :] = 0.0
                    weights[:, site] = 0.0
        pooled = np.vstack(rest)
        fc = surviving_fc(pooled, keep) if lesioned else functional_connectivity(pooled)
        row = compute_metrics(
            fc,
            baseline_fc,
            weights,
            pooled,
            state[4],
            keep,
            target,
            modules[arm == "healthy"],
            baseline_strength[arm == "healthy"],
            config,
        )
        row.update(
            {
                "arm": arm,
                "cycle": cycle,
                "site": site,
                "seed": config["stage2"]["seed"],
                "baseline_target_rate": float(baseline_rates[target].mean()),
            }
        )
        rows.append(row)
        print(
            f"{arm:7s} cycle {cycle:2d} | sim={row['fc_similarity']:.3f} | "
            f"hom={row['homotopic_fc']:.3f} | target rate={row['target_rate']:.3f} | "
            f"Q={row['modularity']:.3f}",
            flush=True,
        )
    return rows


def save_figure(table, healthy):
    FIGURES.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    panels = [
        ("fc_similarity", "FC similarity"),
        ("homotopic_fc", "Homotopic FC"),
        ("target_rate", "Target rate"),
        ("efficiency", "Global efficiency"),
    ]
    fig, axes = plt.subplots(2, 2, figsize=(8.6, 6.2), sharex=True)
    styles = {"frozen": "C0", "homeo": "C1", "spont": "C2"}
    labels = {"frozen": "Frozen", "homeo": "Homeostasis only", "spont": "Spontaneous"}
    for axis, (column, title) in zip(axes.ravel(), panels):
        for arm, color in styles.items():
            series = table[table["arm"] == arm]
            axis.plot(series["cycle"], series[column], marker="o", markersize=3, color=color, label=labels[arm])
        axis.axhline(healthy[column].mean(), color="0.4", linestyle="--", linewidth=1, label="Healthy mean")
        axis.set_title(title)
        axis.set_xlabel("Cycle")
    axes[0, 0].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    path = FIGURES / "figure2_recovery.png"
    fig.savefig(path, dpi=150)
    fig.savefig(RESULTS / "figure2_recovery.png", dpi=150)
    plt.close(fig)
    return path


def noise_table(table):
    rows = []
    metric_columns = [
        "fc_similarity",
        "homotopic_fc",
        "modularity",
        "clustering",
        "efficiency",
        "betweenness",
        "participation",
        "strength_rank",
        "target_fc",
        "target_weight",
        "target_rate",
        "target_inhibition",
        "mean_rate",
    ]
    for arm in ["healthy", "frozen"]:
        series = table[table["arm"] == arm]
        for column in metric_columns:
            rows.append(
                {
                    "arm": arm,
                    "metric": column,
                    "mean": float(series[column].mean()),
                    "std": float(series[column].std(ddof=1)),
                    "range": float(series[column].max() - series[column].min()),
                }
            )
    return pd.DataFrame(rows)


def main():
    config = load_config()
    anatomy, _, _ = load_connectome(config)
    saved, state0, weights0, coupling, baseline_fc = load_baseline()
    site = config["lesion"]["sites"][config["stage2"]["site"]]
    labels = region_labels()
    target = target_network(anatomy, site, config["therapy"]["target_size"])
    print(f"lesion site {site} {labels[site]} | G={coupling:.1f}", flush=True)
    print("target " + ", ".join(labels[index] for index in target), flush=True)

    RESULTS.mkdir(parents=True, exist_ok=True)
    keep_all = np.arange(config["data"]["n_regions"])
    keep_lesion = surviving_regions(config["data"]["n_regions"], site)
    modules = {
        True: baseline_modules(baseline_fc, keep_all, config["metrics"]["primary_density"], config["metrics"]["louvain_runs"])[0],
        False: baseline_modules(baseline_fc, keep_lesion, config["metrics"]["primary_density"], config["metrics"]["louvain_runs"])[0],
    }
    baseline_strength = {
        True: node_strength(baseline_fc, keep_all),
        False: node_strength(baseline_fc, keep_lesion),
    }

    seed_numba(config["stage2"]["noise_seed"])
    drive = np.full(config["data"]["n_regions"], config["model"]["background_input"])
    _, baseline_activity = simulate(
        tuple(array.copy() for array in state0),
        weights0,
        coupling,
        drive,
        config,
        config["homeostasis"]["eta_recovery_per_ms"],
        config["protocol"]["rest_pool_s"],
    )
    baseline_rates = baseline_activity.mean(axis=0)
    print(f"healthy target rate={baseline_rates[target].mean():.3f}", flush=True)

    rows = []
    for arm in config["stage2"]["arms"]:
        rows.extend(
            run_arm(
                arm,
                config,
                anatomy,
                baseline_fc,
                state0,
                weights0,
                coupling,
                modules,
                baseline_strength,
                baseline_rates,
            )
        )

    table = pd.DataFrame(rows)
    table.to_csv(RESULTS / "stage2_metrics.csv", index=False)
    noise = noise_table(table)
    noise.to_csv(RESULTS / "stage2_noise.csv", index=False)
    figure = save_figure(table, table[table["arm"] == "healthy"])

    frozen = table[table["arm"] == "frozen"]
    homeo = table[table["arm"] == "homeo"]
    healthy_rate = float(baseline_rates[target].mean())
    frozen_rate = float(frozen["target_rate"].iloc[-1])
    homeo_rate = float(homeo["target_rate"].iloc[-1])
    frozen_range = float(frozen["fc_similarity"].max() - frozen["fc_similarity"].min())
    checks = {
        "frozen_flat": frozen_range <= 0.03,
        "rate_restored": abs(homeo_rate - healthy_rate) < abs(frozen_rate - healthy_rate),
    }
    summary = {
        "site": labels[site],
        "coupling": coupling,
        "healthy_target_rate": healthy_rate,
        "frozen_target_rate": frozen_rate,
        "homeo_target_rate": homeo_rate,
        "frozen_fc_similarity_range": frozen_range,
        "frozen_fc_similarity_std": float(frozen["fc_similarity"].std(ddof=1)),
        "checks": checks,
    }
    (RESULTS / "stage2_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("figure", figure, flush=True)
    print(
        f"frozen FC similarity range={frozen_range:.3f} | "
        f"target rate healthy={healthy_rate:.3f} frozen={frozen_rate:.3f} homeo={homeo_rate:.3f}",
        flush=True,
    )
    failed = [name for name, passed in checks.items() if not passed]
    if failed:
        raise SystemExit("stage 2 checks failed: " + ", ".join(failed))
    print("stage 2 checks passed", flush=True)


if __name__ == "__main__":
    main()
