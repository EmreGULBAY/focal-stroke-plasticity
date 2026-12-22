import numpy as np
from neurolib.utils.loadData import Dataset

from config import load_config


def main():
    config = load_config()
    expected_n = config["data"]["n_regions"]
    expected_subjects = config["data"]["n_subjects"]

    dataset = Dataset(config["data"]["dataset"])
    connectome = np.asarray(dataset.Cmat, dtype=float)
    lengths = np.asarray(dataset.Dmat, dtype=float)
    n_fc = len(dataset.FCs)
    fc_shape = tuple(np.asarray(dataset.FCs[0]).shape)

    print(f"connectome {connectome.shape}")
    print(f"fibre lengths {lengths.shape}")
    print(f"empirical FC matrices {n_fc}, each {fc_shape}")

    if connectome.shape != (expected_n, expected_n):
        raise SystemExit(f"expected a {expected_n} by {expected_n} connectome")
    if lengths.shape != (expected_n, expected_n):
        raise SystemExit(f"expected a {expected_n} by {expected_n} length matrix")
    if n_fc != expected_subjects or fc_shape != (expected_n, expected_n):
        raise SystemExit(f"expected {expected_subjects} FC matrices of shape {(expected_n, expected_n)}")
    if not np.allclose(connectome, connectome.T):
        raise SystemExit("connectome is not symmetric")
    if not np.allclose(np.diag(connectome), 0.0):
        raise SystemExit("connectome diagonal is not zero")


if __name__ == "__main__":
    main()
