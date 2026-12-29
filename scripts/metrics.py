import bct
import numpy as np
from scipy.stats import spearmanr

from model import functional_connectivity


def surviving_fc(activity, keep):
    fc = np.zeros((activity.shape[1], activity.shape[1]))
    fc[np.ix_(keep, keep)] = functional_connectivity(activity[:, keep])
    return fc


def graph_from_fc(fc, keep, density):
    block = fc[np.ix_(keep, keep)].copy()
    np.fill_diagonal(block, 0.0)
    block[block < 0.0] = 0.0
    weighted = bct.threshold_proportional(block, density)
    binary = (weighted > 0.0).astype(float)
    return weighted, binary


def baseline_modules(fc, keep, density, louvain_runs):
    weighted, _ = graph_from_fc(fc, keep, density)
    best_q = -np.inf
    best_ci = None
    for seed in range(louvain_runs):
        communities, modularity = bct.community_louvain(weighted, seed=seed)
        if modularity > best_q:
            best_q = float(modularity)
            best_ci = np.asarray(communities)
    return best_ci, best_q


def homotopic_pairs(keep):
    kept = set(int(index) for index in keep)
    return [(index, index + 1) for index in range(0, int(keep.max()) + 1, 2) if index in kept and index + 1 in kept]


def node_strength(fc, keep):
    block = fc[np.ix_(keep, keep)].copy()
    np.fill_diagonal(block, 0.0)
    block[block < 0.0] = 0.0
    strength = np.zeros(fc.shape[0])
    strength[keep] = block.sum(axis=1)
    return strength


def compute_metrics(
    fc,
    baseline_fc,
    weights,
    activity,
    inhibition,
    keep,
    target,
    modules,
    baseline_strength,
    config,
    density=None,
):
    if density is None:
        density = config["metrics"]["primary_density"]
    louvain_runs = config["metrics"]["louvain_runs"]
    pairs = np.zeros(fc.shape, dtype=bool)
    pairs[np.ix_(keep, keep)] = True
    pairs &= np.triu(np.ones(fc.shape, dtype=bool), 1)
    target_pairs = pairs & (np.isin(np.arange(fc.shape[0]), target)[:, None] | np.isin(np.arange(fc.shape[0]), target)[None, :])
    homotopic = homotopic_pairs(keep)
    weighted, binary = graph_from_fc(fc, keep, density)
    modularity = [bct.community_louvain(weighted, seed=seed)[1] for seed in range(louvain_runs)]
    communities = modules
    if communities is None or len(communities) != len(keep):
        communities, _ = baseline_modules(fc, keep, density, louvain_runs)
    strength = node_strength(fc, keep)
    with np.errstate(invalid="ignore", divide="ignore"):
        participation = float(np.nanmean(bct.participation_coef(weighted, communities)))
    rank = spearmanr(strength[keep], baseline_strength[keep]).correlation
    gain = strength - baseline_strength
    top_gain = [int(index) for index in keep[np.argsort(gain[keep])[::-1][:5]]]
    target_block = fc[np.ix_(target, target)]
    target_index = np.triu_indices(len(target), 1)
    return {
        "fc_similarity": fc_similarity_keep(fc, baseline_fc, keep),
        "homotopic_fc": float(np.mean([fc[i, j] for i, j in homotopic])),
        "modularity": float(np.mean(modularity)),
        "clustering": float(np.mean(bct.clustering_coef_bu(binary))),
        "efficiency": float(bct.efficiency_bin(binary)),
        "betweenness": float(np.mean(bct.betweenness_bin(binary))),
        "participation": participation,
        "strength_rank": float(rank) if rank == rank else 0.0,
        "target_fc": float(target_block[target_index].mean()),
        "target_weight": float(weights[np.ix_(target, target)].sum()),
        "target_rate": float(activity[:, target].mean()),
        "target_inhibition": float(inhibition[target].mean()),
        "mean_rate": float(activity[:, keep].mean()),
        "top_gain": top_gain,
        "target_pairs_used": int(target_pairs.sum()),
    }


def fc_similarity_keep(fc_a, fc_b, keep):
    index = np.triu_indices(len(keep), 1)
    block_a = fc_a[np.ix_(keep, keep)]
    block_b = fc_b[np.ix_(keep, keep)]
    return float(np.corrcoef(block_a[index], block_b[index])[0, 1])
