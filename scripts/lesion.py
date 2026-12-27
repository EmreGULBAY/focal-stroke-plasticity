import numpy as np
from neurolib.utils.atlases import AutomatedAnatomicalParcellation2


# AAL2 indices removed by neurolib when the HCP matrices are restricted to cortex.
_DROPPED = set(range(40, 46)) | set(range(74, 82)) | set(range(94, 120))


def region_labels():
    atlas = AutomatedAnatomicalParcellation2.aal2
    labels = [atlas[index] for index in range(1, 121) if (index - 1) not in _DROPPED]
    if len(labels) != 80:
        raise RuntimeError(f"expected 80 cortical labels, got {len(labels)}")
    return labels


def surviving_regions(n_regions, site):
    return np.array([index for index in range(n_regions) if index != site], dtype=int)


def target_network(anatomy, site, size):
    order = np.argsort(anatomy[:, site])[::-1]
    targets = [int(index) for index in order if index != site][:size]
    return np.array(targets, dtype=int)


def diaschisis_scale(anatomy, site, delta):
    peak = float(anatomy[:, site].max())
    if peak <= 0.0:
        raise ValueError("lesioned region has no anatomical connections")
    scale = 1.0 - delta * anatomy[:, site] / peak
    scale[site] = 0.0
    return scale


def apply_lesion(weights, anatomy, site, delta):
    scale = diaschisis_scale(anatomy, site, delta)
    lesioned = np.asarray(weights, dtype=float) * np.outer(scale, scale)
    lesioned[site, :] = 0.0
    lesioned[:, site] = 0.0
    np.fill_diagonal(lesioned, 0.0)
    return lesioned, scale


def silence_state(state, site):
    excitatory, inhibitory, ou_e, ou_i, inhibition = (array.copy() for array in state)
    excitatory[site] = 0.0
    inhibitory[site] = 0.0
    return excitatory, inhibitory, ou_e, ou_i, inhibition


def lesion_drive(n_regions, background, site, silence_drive):
    drive = np.full(n_regions, background)
    drive[site] = silence_drive
    return drive
