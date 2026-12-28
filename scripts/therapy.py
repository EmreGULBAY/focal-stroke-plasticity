import numpy as np

from lesion import surviving_regions, target_network


def stimulated_nodes(anatomy, site, arm, seed, target_size):
    target = target_network(anatomy, site, target_size)
    if arm == "therapy":
        return target
    if arm != "sham":
        raise ValueError(f"arm {arm} has no stimulation")
    keep = surviving_regions(anatomy.shape[0], site)
    others = np.array([index for index in keep if index not in set(target)], dtype=int)
    rng = np.random.default_rng(100 + seed + 1000 * site)
    return np.sort(rng.choice(others, size=target_size, replace=False))


def session_offset(second, amplitude):
    return amplitude * (0.5 if second % 2 == 0 else -0.5)
