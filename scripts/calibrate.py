from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from config import ROOT, load_config
from model import fc_similarity, functional_connectivity, load_connectome, seed_numba
from plasticity import burn_in, hebbian_step, simulate

RESULTS = ROOT / "results" / "calibration"
FIGURES = ROOT / "docs" / "figures"


def rest_fc(state, connectome, coupling, config, seconds):
    drive = np.full(config["data"]["n_regions"], config["model"]["background_input"])
    eta = config["homeostasis"]["eta_recovery_per_ms"]
    _, activity = simulate(state, connectome, coupling, drive, config, eta, seconds)
    return functional_connectivity(activity), float(activity.mean())


def sweep(config, connectome, empirical_fc):
    rows = []
    seed = config["calibration"]["seed"]
    rest_s = config["calibration"]["rest_s"]
    for coupling in config["calibration"]["couplings"]:
        state = burn_in(config, connectome, coupling, seed)
        seed_numba(config["calibration"]["noise_seed"])
        fc, mean_rate = rest_fc(state, connectome, coupling, config, rest_s)
        fit = fc_similarity(fc, empirical_fc)
        rows.append({"coupling": coupling, "fit": fit, "mean_rate": mean_rate, "fc": fc})
        print(f"G={coupling:.1f} | fit={fit:.3f} | mean rate={mean_rate:.3f}", flush=True)
    return rows


def equilibrate(config, connectome, coupling, seed):
    state = burn_in(config, connectome, coupling, seed)
    seed_numba(config["calibration"]["noise_seed"])
    drive = np.full(config["data"]["n_regions"], config["model"]["background_input"])
    weights = connectome.copy()
    epoch_s = config["protocol"]["epoch_s"]
    n_epochs = config["hebbian"]["equilibration_epochs"]
    eta = config["homeostasis"]["eta_recovery_per_ms"]
    history = []
    checkpoints = {}
    previous = None
    for epoch in range(1, n_epochs + 1):
        state, activity = simulate(state, weights, coupling, drive, config, eta, epoch_s)
        fc = functional_connectivity(activity)
        updated = hebbian_step(weights, fc, connectome, config)
        change = float(np.abs(updated - weights).sum() / weights.sum())
        weights = updated
        history.append(change)
        if epoch % 20 == 0 and previous is not None:
            pooled = functional_connectivity(np.vstack([previous, activity]))
            checkpoints[epoch] = (pooled, weights.copy())
            print(
                f"equilibration epoch {epoch:3d} | change={np.mean(history[-20:]) * 100:.3f}% | "
                f"mean rate={activity.mean():.3f}",
                flush=True,
            )
        previous = activity
    return state, weights, checkpoints, history


def healthy_reference(config, state, weights, coupling):
    seed_numba(config["calibration"]["noise_seed"])
    drive = np.full(config["data"]["n_regions"], config["model"]["background_input"])
    eta = config["homeostasis"]["eta_recovery_per_ms"]
    epoch_s = config["protocol"]["epoch_s"]
    chunks = []
    current = tuple(array.copy() for array in state)
    for _ in range(4):
        current, activity = simulate(current, weights, coupling, drive, config, eta, epoch_s)
        chunks.append(activity)
    return functional_connectivity(np.vstack(chunks))


def healthy_control(config, state, weights, scaffold, coupling, baseline_fc):
    seed_numba(config["calibration"]["noise_seed"] + 1)
    drive = np.full(config["data"]["n_regions"], config["model"]["background_input"])
    eta = config["homeostasis"]["eta_recovery_per_ms"]
    epoch_s = config["protocol"]["epoch_s"]
    current = weights.copy()
    similarities = []
    previous = None
    pool_epochs = int(round(config["protocol"]["rest_pool_s"] / epoch_s))
    for epoch in range(1, config["calibration"]["control_epochs"] + 1):
        state, activity = simulate(state, current, coupling, drive, config, eta, epoch_s)
        fc = functional_connectivity(activity)
        current = hebbian_step(current, fc, scaffold, config)
        if previous is not None and epoch % pool_epochs == 0:
            pooled = functional_connectivity(np.vstack([previous, activity]))
            similarities.append(fc_similarity(pooled, baseline_fc))
            print(
                f"healthy control epoch {epoch:2d} | 60 s FC similarity={similarities[-1]:.3f}",
                flush=True,
            )
        previous = activity
    return similarities, current


def save_figure(rows, chosen, empirical_fc, baseline_fc, history, control):
    FIGURES.mkdir(parents=True, exist_ok=True)
    RESULTS.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.6))
    axes[0].plot([row["coupling"] for row in rows], [row["fit"] for row in rows], marker="o")
    axes[0].axvline(chosen, color="0.4", linestyle="--", linewidth=1)
    axes[0].set_xlabel("Global coupling G")
    axes[0].set_ylabel("Fit to empirical FC")
    axes[0].set_title("Coupling sweep")
    index = np.triu_indices(empirical_fc.shape[0], 1)
    axes[1].scatter(empirical_fc[index], baseline_fc[index], s=6, alpha=0.35, linewidths=0)
    axes[1].set_xlabel("Empirical FC")
    axes[1].set_ylabel("Simulated FC")
    axes[1].set_title(f"Healthy FC at G={chosen:.1f}")
    axes[2].plot(range(1, len(history) + 1), np.array(history) * 100)
    axes[2].set_xlabel("Equilibration epoch")
    axes[2].set_ylabel("Weight change (%)")
    axes[2].set_title("Equilibration")
    fig.tight_layout()
    path = FIGURES / "figure1_calibration.png"
    fig.savefig(path, dpi=150)
    fig.savefig(RESULTS / "figure1_calibration.png", dpi=150)
    plt.close(fig)
    fig, axis = plt.subplots(figsize=(4.6, 3.6))
    axis.plot(range(1, len(control) + 1), control, marker="o", markersize=3)
    axis.axhline(0.99, color="0.4", linestyle="--", linewidth=1)
    axis.set_xlabel("Healthy-control window")
    axis.set_ylabel("60 s FC similarity to healthy reference")
    axis.set_title("Healthy control")
    fig.tight_layout()
    fig.savefig(RESULTS / "healthy_control.png", dpi=150)
    plt.close(fig)
    return path


def main():
    config = load_config()
    connectome, _, empirical_fc = load_connectome(config)
    RESULTS.mkdir(parents=True, exist_ok=True)

    rows = sweep(config, connectome, empirical_fc)
    best = max(rows, key=lambda row: row["fit"])
    chosen = best["coupling"]
    print(f"chosen G={chosen:.1f} | fit={best['fit']:.3f}", flush=True)

    state, weights, checkpoints, history = equilibrate(
        config, connectome, chosen, config["calibration"]["seed"]
    )
    late_epoch = config["hebbian"]["equilibration_epochs"]
    early_epoch = late_epoch - 60
    if early_epoch not in checkpoints or late_epoch not in checkpoints:
        raise SystemExit("equilibration did not reach the checkpoints needed for the settling check")
    fc_early, weights_early = checkpoints[early_epoch]
    fc_late, weights_late = checkpoints[late_epoch]
    edge_change = float(np.abs(weights_late - weights_early).sum() / weights_early.sum())
    total_change = float(abs(weights_late.sum() - weights_early.sum()) / weights_early.sum())
    fc_change = fc_similarity(fc_late, fc_early)
    print(
        f"late edge change={edge_change * 100:.2f}% | late total-weight change={total_change * 100:.2f}% | "
        f"late FC similarity={fc_change:.3f}",
        flush=True,
    )

    baseline_fc = healthy_reference(config, state, weights, chosen)
    print(
        f"healthy reference fit={fc_similarity(baseline_fc, empirical_fc):.3f} | "
        f"similarity to late 60 s FC={fc_similarity(baseline_fc, fc_late):.3f}",
        flush=True,
    )

    control, _ = healthy_control(config, state, weights, connectome, chosen, baseline_fc)
    control_min = float(min(control))
    print(f"healthy control minimum FC similarity={control_min:.3f}", flush=True)

    np.savez(
        RESULTS / "baseline.npz",
        coupling=chosen,
        weights=weights,
        E=state[0],
        I=state[1],
        ou_e=state[2],
        ou_i=state[3],
        inhibition=state[4],
        baseline_fc=baseline_fc,
        empirical_fc=empirical_fc,
        history=np.asarray(history),
        control=np.asarray(control),
        weights_early=weights_early,
        weights_late=weights_late,
        fc_early=fc_early,
        fc_late=fc_late,
    )
    sweep_table = np.array([[row["coupling"], row["fit"], row["mean_rate"]] for row in rows])
    np.savetxt(RESULTS / "coupling_sweep.csv", sweep_table, delimiter=",", header="coupling,fit,mean_rate", comments="")
    figure = save_figure(rows, chosen, empirical_fc, baseline_fc, history, control)

    checks = {
        "fit": best["fit"] >= config["calibration"]["min_fit"],
        "edge_weight": edge_change <= config["calibration"]["max_late_weight_change"],
        "total_weight": total_change <= config["calibration"]["max_late_weight_change"],
        "settled_fc": fc_change >= config["calibration"]["min_late_fc_similarity"],
        "control": control_min >= config["calibration"]["min_late_fc_similarity"],
    }
    summary = RESULTS / "stage1_summary.txt"
    summary.write_text(
        "\n".join(
            [
                f"chosen_G={chosen:.1f}",
                f"fit={best['fit']:.6f}",
                f"late_edge_change={edge_change:.6f}",
                f"late_total_weight_change={total_change:.6f}",
                f"late_fc_similarity={fc_change:.6f}",
                f"control_min_fc_similarity={control_min:.6f}",
                f"checks_passed={all(checks.values())}",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    print("figure", figure, flush=True)
    failed = [name for name, passed in checks.items() if not passed]
    if failed:
        raise SystemExit("stage 1 checks failed: " + ", ".join(failed))
    print("stage 1 checks passed", flush=True)


if __name__ == "__main__":
    main()
