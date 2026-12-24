import numpy as np
from numba import njit
from neurolib.utils.loadData import Dataset


def load_connectome(config):
    dataset = Dataset(config["data"]["dataset"])
    connectome = np.asarray(dataset.Cmat, dtype=float).copy()
    np.fill_diagonal(connectome, 0.0)
    lengths = np.asarray(dataset.Dmat, dtype=float)
    empirical_fc = np.mean(np.asarray(dataset.FCs, dtype=float), axis=0)
    return connectome, lengths, empirical_fc


def steps(duration_ms, dt_ms):
    return int(round(duration_ms / dt_ms))


@njit(cache=True)
def seed_numba(seed):
    np.random.seed(seed)


@njit(cache=True)
def integrate(
    E,
    I,
    ou_e,
    ou_i,
    w,
    C,
    coupling,
    drive,
    sigma,
    eta,
    rho,
    n_steps,
    bin_steps,
    dt,
    tau_e,
    tau_i,
    c_ee,
    c_ei,
    c_ii,
    gain,
    threshold,
    tau_ou,
):
    n = E.shape[0]
    n_bins = n_steps // bin_steps
    out = np.zeros((n_bins, n))
    acc = np.zeros(n)
    sq = np.sqrt(dt)
    for t in range(n_steps):
        net = coupling * (C @ E)
        x_e = c_ee * E - w * I + net + drive
        x_i = c_ei * E - c_ii * I
        s_e = 1.0 / (1.0 + np.exp(-gain * (x_e - threshold)))
        s_i = 1.0 / (1.0 + np.exp(-gain * (x_i - threshold)))
        d_e = (-E + (1.0 - E) * s_e + ou_e) / tau_e
        d_i = (-I + (1.0 - I) * s_i + ou_i) / tau_i
        if eta > 0.0:
            w = np.maximum(w + dt * eta * I * (E - rho), 0.0)
        E = np.minimum(np.maximum(E + dt * d_e, 0.0), 1.0)
        I = np.minimum(np.maximum(I + dt * d_i, 0.0), 1.0)
        ou_e = ou_e - ou_e * dt / tau_ou + sigma * sq * np.random.randn(n)
        ou_i = ou_i - ou_i * dt / tau_ou + sigma * sq * np.random.randn(n)
        acc += E
        if (t + 1) % bin_steps == 0:
            out[(t + 1) // bin_steps - 1] = acc / bin_steps
            acc[:] = 0.0
    return E, I, ou_e, ou_i, w, out


def fresh_state(config, seed):
    n = config["data"]["n_regions"]
    seed_numba(seed)
    rng = np.random.default_rng(seed)
    return (
        0.05 * rng.random(n),
        0.05 * rng.random(n),
        np.zeros(n),
        np.zeros(n),
        np.full(n, config["model"]["w_ie_initial"]),
    )


def run_chunk(state, connectome, coupling, drive, config, eta, duration_s):
    model = config["model"]
    dt = model["dt_ms"]
    bin_steps = int(round(config["protocol"]["bin_ms"] / dt))
    n_steps = steps(duration_s * 1000.0, dt)
    E, I, ou_e, ou_i, w = state
    result = integrate(
        E,
        I,
        ou_e,
        ou_i,
        w,
        np.ascontiguousarray(connectome),
        coupling,
        drive,
        model["sigma"],
        eta,
        config["homeostasis"]["rho"],
        n_steps,
        bin_steps,
        dt,
        model["tau_e_ms"],
        model["tau_i_ms"],
        model["c_ee"],
        model["c_ei"],
        model["c_ii"],
        model["gain"],
        model["threshold"],
        model["tau_ou_ms"],
    )
    return result[:5], result[5]


def functional_connectivity(activity):
    return np.corrcoef(activity.T)


def fc_similarity(fc_a, fc_b):
    index = np.triu_indices(fc_a.shape[0], 1)
    return float(np.corrcoef(fc_a[index], fc_b[index])[0, 1])
