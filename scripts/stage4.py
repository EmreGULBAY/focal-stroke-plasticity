import argparse
import os

for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

from multiprocessing import Pool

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

RESULTS = ROOT / "results" / "stage4"
RUNS = RESULTS / "runs"
SCORES = RESULTS / "scores"
BASELINE = ROOT / "results" / "calibration" / "baseline.npz"

ARMS = {
    "healthy": (False, True, True, False),
    "frozen": (True, False, False, False),
    "homeo": (True, True, False, False),
    "spont": (True, True, True, False),
    "therapy": (True, True, True, True),
    "sham": (True, True, True, True),
}

METRICS = [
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

CONTRASTS = [
    ("frozen", "healthy"),
    ("homeo", "frozen"),
    ("spont", "frozen"),
    ("spont", "homeo"),
    ("therapy", "spont"),
    ("therapy", "sham"),
]

_CONTEXT = {}


def load_baseline():
    if not BASELINE.exists():
        raise SystemExit(f"missing {BASELINE}; run scripts/calibrate.py first")
    saved = np.load(BASELINE)
    state = (saved["E"], saved["I"], saved["ou_e"], saved["ou_i"], saved["inhibition"])
    return state, saved["weights"], float(saved["coupling"]), saved["baseline_fc"]


def context():
    if not _CONTEXT:
        config = load_config()
        anatomy, _, _ = load_connectome(config)
        state, weights, coupling, baseline_fc = load_baseline()
        _CONTEXT.update(
            config=config,
            anatomy=anatomy,
            state=state,
            weights=weights,
            coupling=coupling,
            baseline_fc=baseline_fc,
            modules={},
        )
    return _CONTEXT


def run_path(site_name, arm, seed):
    if arm == "healthy":
        return RUNS / f"healthy_seed{seed}.npz"
    return RUNS / f"{site_name}_{arm}_seed{seed}.npz"


def score_path(site_name, arm, seed):
    return SCORES / f"{site_name}_{arm}_seed{seed}.csv"


def simulate_run(site_name, arm, seed):
    ctx = context()
    config = ctx["config"]
    anatomy = ctx["anatomy"]
    lesioned, homeostasis, hebbian, stimulated = ARMS[arm]
    n_regions = config["data"]["n_regions"]
    site = config["lesion"]["sites"][site_name]
    weights = ctx["weights"].copy()
    scaffold = anatomy.copy()
    state = tuple(array.copy() for array in ctx["state"])
    drive = np.full(n_regions, config["model"]["background_input"])
    keep = np.arange(n_regions)
    if lesioned:
        delta = config["lesion"]["diaschisis"]
        keep = surviving_regions(n_regions, site)
        weights, _ = apply_lesion(weights, anatomy, site, delta)
        scaffold, _ = apply_lesion(anatomy, anatomy, site, delta)
        state = silence_state(state, site)
        drive = lesion_drive(n_regions, config["model"]["background_input"], site, config["stage4"]["silence_drive"])
    driven = np.array([], dtype=int)
    if stimulated:
        driven = stimulated_nodes(anatomy, site, arm, seed, config["therapy"]["target_size"])
    eta = config["homeostasis"]["eta_recovery_per_ms"] if homeostasis else 0.0
    seed_numba(config["stage4"]["noise_seed_offset"] + seed)
    epoch_s = config["protocol"]["epoch_s"]
    cycle_length = config["therapy"]["session_every_n_epochs"]
    n_cycles = config["protocol"]["n_epochs"] // cycle_length
    coupling = ctx["coupling"]

    fcs, weight_history, rates, inhibitions = [], [], [], []
    for _ in range(n_cycles):
        rest = []
        for phase in range(cycle_length):
            if stimulated and phase == 0:
                state, activity = simulate_session(
                    state, weights, coupling, drive, driven, config["therapy"]["amplitude"], config, eta, epoch_s
                )
            else:
                state, activity = simulate(state, weights, coupling, drive, config, eta, epoch_s)
            if lesioned:
                state = silence_state(state, site)
            if phase >= cycle_length - 2:
                rest.append(activity)
            if hebbian:
                weights = hebbian_step(weights, surviving_fc(activity, keep), scaffold, config)
                if lesioned:
                    weights[site, :] = 0.0
                    weights[:, site] = 0.0
        pooled = np.vstack(rest)
        fcs.append(surviving_fc(pooled, keep))
        weight_history.append(weights.copy())
        rates.append(pooled.mean(axis=0))
        inhibitions.append(state[4].copy())

    path = run_path(site_name, arm, seed)
    temporary = path.with_suffix(".tmp.npz")
    np.savez_compressed(
        temporary,
        fc=np.array(fcs),
        weights=np.array(weight_history),
        rate=np.array(rates),
        inhibition=np.array(inhibitions),
        driven=driven,
    )
    os.replace(temporary, path)


def modules_for(site, density):
    ctx = context()
    key = (site, density)
    if key not in ctx["modules"]:
        config = ctx["config"]
        keep = surviving_regions(config["data"]["n_regions"], site)
        ctx["modules"][key] = baseline_modules(
            ctx["baseline_fc"], keep, density, config["metrics"]["louvain_runs"]
        )[0]
    return ctx["modules"][key]


def score_run(site_name, arm, seed):
    ctx = context()
    config = ctx["config"]
    site = config["lesion"]["sites"][site_name]
    keep = surviving_regions(config["data"]["n_regions"], site)
    target = target_network(ctx["anatomy"], site, config["therapy"]["target_size"])
    baseline_strength = node_strength(ctx["baseline_fc"], keep)
    saved = np.load(run_path(site_name, arm, seed))
    rows = []
    for cycle in range(saved["fc"].shape[0]):
        for density in config["metrics"]["densities"]:
            row = compute_metrics(
                saved["fc"][cycle],
                ctx["baseline_fc"],
                saved["weights"][cycle],
                saved["rate"][cycle][None, :],
                saved["inhibition"][cycle],
                keep,
                target,
                modules_for(site, density),
                baseline_strength,
                config,
                density=density,
            )
            rows.append(
                {
                    "site": site_name,
                    "site_index": site,
                    "arm": arm,
                    "seed": seed,
                    "cycle": cycle + 1,
                    "density": density,
                    **{name: row[name] for name in METRICS},
                }
            )
    path = score_path(site_name, arm, seed)
    temporary = path.with_suffix(".tmp")
    pd.DataFrame(rows).to_csv(temporary, index=False)
    os.replace(temporary, path)


def run_job(job):
    site_name, arm, seed = job
    if not run_path(site_name, arm, seed).exists():
        simulate_run(site_name, arm, seed)
    sites = context()["config"]["stage4"]["sites"] if arm == "healthy" else [site_name]
    for name in sites:
        if not score_path(name, arm, seed).exists():
            score_run(name, arm, seed)
    return job


def jobs_for(config, seeds):
    sites = config["stage4"]["sites"]
    jobs = []
    for seed in seeds:
        for arm in config["stage4"]["arms"]:
            if arm == "healthy":
                jobs.append((sites[0], arm, seed))
            else:
                jobs.extend((site_name, arm, seed) for site_name in sites)
    return jobs


def job_done(config, job):
    site_name, arm, seed = job
    sites = config["stage4"]["sites"] if arm == "healthy" else [site_name]
    return all(score_path(name, arm, seed).exists() for name in sites)


def collect(config, seeds):
    frames = []
    for site_name in config["stage4"]["sites"]:
        for arm in config["stage4"]["arms"]:
            for seed in seeds:
                path = score_path(site_name, arm, seed)
                if not path.exists():
                    raise SystemExit(f"missing {path}")
                frames.append(pd.read_csv(path))
    return pd.concat(frames, ignore_index=True)


def summarize(table):
    keys = ["site", "arm", "density", "cycle"]
    long = table.melt(id_vars=keys + ["seed"], value_vars=METRICS, var_name="metric", value_name="value")
    summary = (
        long.groupby(keys + ["metric"])["value"]
        .agg(mean="mean", std="std", n="count")
        .reset_index()
    )
    return summary


def noise_floor(table):
    rows = []
    for (site_name, density), site_table in table.groupby(["site", "density"]):
        for metric in METRICS:
            frozen = site_table[site_table["arm"] == "frozen"].groupby("seed")[metric].std().mean()
            healthy = site_table[site_table["arm"] == "healthy"].groupby("seed")[metric].std().mean()
            rows.append(
                {
                    "site": site_name,
                    "density": density,
                    "metric": metric,
                    "frozen_std": frozen,
                    "healthy_std": healthy,
                    "noise_floor": max(frozen, healthy),
                }
            )
    return pd.DataFrame(rows)


def contrasts(table, floors):
    last = table[table["cycle"] == table["cycle"].max()]
    floor = floors.set_index(["site", "density", "metric"])["noise_floor"]
    rows = []
    for (site_name, density), block in last.groupby(["site", "density"]):
        for arm, reference in CONTRASTS:
            a = block[block["arm"] == arm].set_index("seed")
            b = block[block["arm"] == reference].set_index("seed")
            for metric in METRICS:
                difference = a[metric] - b.loc[a.index, metric]
                mean = float(difference.mean())
                limit = float(floor.loc[(site_name, density, metric)])
                rows.append(
                    {
                        "site": site_name,
                        "density": density,
                        "contrast": f"{arm}-{reference}",
                        "metric": metric,
                        "mean_difference": mean,
                        "std_difference": float(difference.std()),
                        "seeds_positive": int((difference > 0).sum()),
                        "n": int(difference.size),
                        "noise_floor": limit,
                        "above_noise_floor": abs(mean) > limit,
                    }
                )
    return pd.DataFrame(rows)


def centrality_table(config, seeds):
    ctx = context()
    labels = region_labels()
    rows = []
    for site_name in config["stage4"]["sites"]:
        site = config["lesion"]["sites"][site_name]
        keep = surviving_regions(config["data"]["n_regions"], site)
        target = set(int(i) for i in target_network(ctx["anatomy"], site, config["therapy"]["target_size"]))
        baseline = node_strength(ctx["baseline_fc"], keep)
        for arm in config["stage4"]["arms"]:
            for seed in seeds:
                saved = np.load(run_path(site_name, arm, seed))
                strength = node_strength(saved["fc"][-1], keep)
                for index in keep:
                    rows.append(
                        {
                            "site": site_name,
                            "arm": arm,
                            "seed": seed,
                            "region": int(index),
                            "label": labels[index],
                            "target": int(index) in target,
                            "strength": float(strength[index]),
                            "gain": float(strength[index] - baseline[index]),
                        }
                    )
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description="Stage 4: full site, arm and seed grid.")
    parser.add_argument("--workers", type=int, default=None)
    parser.add_argument("--summarize-only", action="store_true")
    args = parser.parse_args()

    config = load_config()
    load_baseline()
    seeds = config["protocol"]["seeds"]
    RUNS.mkdir(parents=True, exist_ok=True)
    SCORES.mkdir(parents=True, exist_ok=True)

    if not args.summarize_only:
        jobs = jobs_for(config, seeds)
        pending = [job for job in jobs if not job_done(config, job)]
        print(f"{len(jobs)} runs, {len(jobs) - len(pending)} already finished", flush=True)
        if pending:
            workers = args.workers or config["stage4"]["workers"]
            with Pool(processes=min(workers, len(pending))) as pool:
                for count, (site_name, arm, seed) in enumerate(pool.imap_unordered(run_job, pending), 1):
                    name = "healthy" if arm == "healthy" else f"{site_name} {arm}"
                    print(f"[{count}/{len(pending)}] {name} seed {seed}", flush=True)

    table = collect(config, seeds)
    table.to_csv(RESULTS / "stage4_metrics.csv", index=False)
    summarize(table).to_csv(RESULTS / "stage4_summary.csv", index=False)
    floors = noise_floor(table)
    floors.to_csv(RESULTS / "stage4_noise.csv", index=False)
    contrasts(table, floors).to_csv(RESULTS / "stage4_contrasts.csv", index=False)
    centrality_table(config, seeds).to_csv(RESULTS / "stage4_centrality.csv", index=False)
    print(f"saved Stage 4 tables to {RESULTS}", flush=True)


if __name__ == "__main__":
    main()
