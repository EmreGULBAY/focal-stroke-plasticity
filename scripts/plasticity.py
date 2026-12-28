import numpy as np

from model import fresh_state, run_chunk


def burn_in(config, connectome, coupling, seed):
    state = fresh_state(config, seed)
    drive = np.full(config["data"]["n_regions"], config["model"]["background_input"])
    eta = config["homeostasis"]["eta_burn_in_per_ms"]
    remaining = config["homeostasis"]["burn_in_s"]
    while remaining > 0:
        chunk = min(15, remaining)
        state, _ = run_chunk(state, connectome, coupling, drive, config, eta, chunk)
        remaining -= chunk
    return state


def simulate(state, connectome, coupling, drive, config, eta, seconds):
    bins = []
    for _ in range(seconds):
        state, activity = run_chunk(state, connectome, coupling, drive, config, eta, 1)
        bins.append(activity)
    return state, np.vstack(bins)


def simulate_session(state, connectome, coupling, drive, nodes, amplitude, config, eta, seconds):
    bins = []
    for second in range(seconds):
        current = np.array(drive, dtype=float, copy=True)
        current[nodes] += amplitude * (0.5 if second % 2 == 0 else -0.5)
        state, activity = run_chunk(state, connectome, coupling, current, config, eta, 1)
        bins.append(activity)
    return state, np.vstack(bins)


def hebbian_step(connectome, fc, scaffold, config):
    eta_c = config["hebbian"]["eta_c"]
    decay = config["hebbian"]["decay"]
    kappa = config["hebbian"]["kappa"]
    row_sum = np.maximum(connectome.sum(1, keepdims=True), 1e-12)
    mean_fc = (connectome * fc).sum(1, keepdims=True) / row_sum
    updated = connectome * (1.0 + eta_c * (fc - mean_fc))
    updated = updated - decay * (connectome - scaffold)
    updated = np.clip(updated, 0.0, kappa * scaffold)
    np.fill_diagonal(updated, 0.0)
    return updated
