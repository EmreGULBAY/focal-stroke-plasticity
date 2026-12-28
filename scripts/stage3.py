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
from model import load_connectome, seed_numba
from plasticity import hebbian_step, simulate, simulate_session
from therapy import stimulated_nodes

RESULTS = ROOT / "results" / "stage3"
FIGURES = ROOT / "docs" / "figures"
BASELINE = ROOT / "results" / "calibration" / "baseline.npz"


def load_baseline():
    if not BASELINE.exists():
        raise SystemExit(f"missing {BASELINE}; run scripts/calibrate.py first")
    saved = np.load(BASELINE)
    state = (saved["E"], saved["I"], saved["ou_e"], saved["ou_i"], saved["inhibition"])
    return state, saved["weights"], float(saved["coupling"]), saved["baseline_fc"]


def arm_settings(arm):
    if arm == "homeo":
        return True, False, None
    if arm == "spont":
        return True, True, None
    if arm in ("therapy", "sham"):
        return True, True, arm
    raise ValueError(f"unknown arm {arm}")


def run_arm(arm, config, anatomy, baseline_fc, state0, weights0, coupling, modules, baseline_strength):
    homeostasis, hebbian, stimulation = arm_settings(arm)
    n_regions = config["data"]["n_regions"]
    site = config["lesion"]["sites"][config["stage3"]["site"]]
    seed = config["stage3"]["seed"]
    keep = surviving_regions(n_regions, site)
    target = target_network(anatomy, site, config["therapy"]["target_size"])
    driven = None
    if stimulation is not None:
        driven = stimulated_nodes(anatomy, site, stimulation, seed, config["therapy"]["target_size"])
    weights, _ = apply_lesion(weights0, anatomy, site, config["lesion"]["diaschisis"])
    scaffold, _ = apply_lesion(anatomy, anatomy, site, config["lesion"]["diaschisis"])
    state = silence_state(state0, site)
    drive = lesion_drive(n_regions, config["model"]["background_input"], site, config["stage3"]["silence_drive"])
    eta = config["homeostasis"]["eta_recovery_per_ms"] if homeostasis else 0.0
    seed_numba(config["stage3"]["noise_seed"])
    epoch_s = config["protocol"]["epoch_s"]
    n_cycles = config["protocol"]["n_epochs"] // config["therapy"]["session_every_n_epochs"]
    rows = []
    strengths = []
    for cycle in range(1, n_cycles + 1):
        rest = []
        for phase in range(config["therapy"]["session_every_n_epochs"]):
            if driven is not None and phase == 0:
                state, activity = simulate_session(
                    state,
                    weights,
                    coupling,
                    drive,
                    driven,
                    config["therapy"]["amplitude"],
                    config,
                    eta,
                    epoch_s,
                )
            else:
                state, activity = simulate(state, weights, coupling, drive, config, eta, epoch_s)
            state = silence_state(state, site)
            if phase >= 2:
                rest.append(activity)
            if hebbian:
                weights = hebbian_step(weights, surviving_fc(activity, keep), scaffold, config)
                weights[site, :] = 0.0
                weights[:, site] = 0.0
        pooled = np.vstack(rest)
        fc = surviving_fc(pooled, keep)
        row = compute_metrics(
            fc,
            baseline_fc,
            weights,
            pooled,
            state[4],
            keep,
            target,
            modules,
            baseline_strength,
            config,
        )
        strength = node_strength(fc, keep)
        for index in keep:
            strengths.append(
                {
                    "arm": arm,
                    "cycle": cycle,
                    "region": int(index),
                    "strength": float(strength[index]),
                    "baseline_strength": float(baseline_strength[index]),
                    "gain": float(strength[index] - baseline_strength[index]),
                }
            )
        row.update({"arm": arm, "cycle": cycle, "site": site, "seed": seed})
        rows.append(row)
        print(
            f"{arm:7s} cycle {cycle:2d} | sim={row['fc_similarity']:.3f} | "
            f"target FC={row['target_fc']:.3f} | target weight={row['target_weight']:.3f} | "
            f"target rate={row['target_rate']:.3f}",
            flush=True,
        )
    return rows, strengths, driven


def save_figure3(table):
    FIGURES.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    panels = [
        ("fc_similarity", "FC similarity"),
        ("target_fc", "Target-network FC"),
        ("target_weight", "Target-network weight"),
        ("target_rate", "Target rate"),
    ]
    styles = {"homeo": "C1", "spont": "C2", "therapy": "C3", "sham": "C4"}
    labels = {
        "homeo": "Homeostasis only",
        "spont": "Spontaneous",
        "therapy": "Therapy",
        "sham": "Sham",
    }
    fig, axes = plt.subplots(2, 2, figsize=(8.6, 6.2), sharex=True)
    for axis, (column, title) in zip(axes.ravel(), panels):
        for arm, color in styles.items():
            series = table[table["arm"] == arm]
            axis.plot(series["cycle"], series[column], marker="o", markersize=3, color=color, label=labels[arm])
        axis.set_title(title)
        axis.set_xlabel("Cycle")
    axes[0, 0].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    path = FIGURES / "figure3_therapy.png"
    fig.savefig(path, dpi=150)
    fig.savefig(RESULTS / "figure3_therapy.png", dpi=150)
    plt.close(fig)
    return path


def save_figure4(strengths, labels, target):
    last = strengths[strengths["cycle"] == strengths["cycle"].max()]
    fig, axis = plt.subplots(figsize=(8.2, 4.2))
    arms = ["spont", "therapy", "sham"]
    x = np.arange(len(target))
    width = 0.25
    for offset, arm in enumerate(arms):
        series = last[last["arm"] == arm].set_index("region")
        gains = [series.loc[index, "gain"] for index in target]
        axis.bar(x + (offset - 1) * width, gains, width=width, label=arm)
    axis.axhline(0.0, color="0.4", linewidth=1)
    axis.set_xticks(x)
    axis.set_xticklabels([labels[index] for index in target], rotation=20, ha="right")
    axis.set_ylabel("Strength gain from healthy baseline")
    axis.set_title("Target-network centrality at the last cycle")
    axis.legend(frameon=False)
    fig.tight_layout()
    path = FIGURES / "figure4_centrality.png"
    fig.savefig(path, dpi=150)
    fig.savefig(RESULTS / "figure4_centrality.png", dpi=150)
    plt.close(fig)
    return path


def main():
    config = load_config()
    anatomy, _, _ = load_connectome(config)
    state0, weights0, coupling, baseline_fc = load_baseline()
    site = config["lesion"]["sites"][config["stage3"]["site"]]
    labels = region_labels()
    target = target_network(anatomy, site, config["therapy"]["target_size"])
    keep = surviving_regions(config["data"]["n_regions"], site)
    print(f"lesion site {site} {labels[site]} | G={coupling:.1f}", flush=True)
    print("target " + ", ".join(labels[index] for index in target), flush=True)

    RESULTS.mkdir(parents=True, exist_ok=True)
    modules = baseline_modules(
        baseline_fc, keep, config["metrics"]["primary_density"], config["metrics"]["louvain_runs"]
    )[0]
    baseline_strength = node_strength(baseline_fc, keep)

    rows = []
    strength_rows = []
    driven = {}
    for arm in config["stage3"]["arms"]:
        arm_rows, arm_strengths, nodes = run_arm(
            arm,
            config,
            anatomy,
            baseline_fc,
            state0,
            weights0,
            coupling,
            modules,
            baseline_strength,
        )
        rows.extend(arm_rows)
        strength_rows.extend(arm_strengths)
        if nodes is not None:
            driven[arm] = [labels[int(index)] for index in nodes]
            print(arm + " nodes: " + ", ".join(driven[arm]), flush=True)

    table = pd.DataFrame(rows)
    strengths = pd.DataFrame(strength_rows)
    table.to_csv(RESULTS / "stage3_metrics.csv", index=False)
    strengths.to_csv(RESULTS / "stage3_strength.csv", index=False)
    figure3 = save_figure3(table)
    figure4 = save_figure4(strengths, labels, target)

    last = table[table["cycle"] == table["cycle"].max()].set_index("arm")
    summary = {
        "site": labels[site],
        "coupling": coupling,
        "seed": config["stage3"]["seed"],
        "therapy_nodes": driven.get("therapy"),
        "sham_nodes": driven.get("sham"),
        "last_cycle": {
            arm: {
                "target_weight": float(last.loc[arm, "target_weight"]),
                "target_fc": float(last.loc[arm, "target_fc"]),
                "fc_similarity": float(last.loc[arm, "fc_similarity"]),
                "target_rate": float(last.loc[arm, "target_rate"]),
            }
            for arm in config["stage3"]["arms"]
        },
        "therapy_minus_sham_weight": float(last.loc["therapy", "target_weight"] - last.loc["sham", "target_weight"]),
        "therapy_minus_sham_fc": float(last.loc["therapy", "target_fc"] - last.loc["sham", "target_fc"]),
    }
    (RESULTS / "stage3_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("figure", figure3, flush=True)
    print("figure", figure4, flush=True)
    print(
        f"therapy sham weight={summary['therapy_minus_sham_weight']:.3f} | "
        f"therapy sham FC={summary['therapy_minus_sham_fc']:.3f}",
        flush=True,
    )
    print("stage 3 run finished", flush=True)


if __name__ == "__main__":
    main()
