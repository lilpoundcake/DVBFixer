"""Choose representative TRP alternatives using candidate geometry alone."""
from itertools import product

import numpy as np


def coverage_set(order, poses, primary):
    """Keep the primary, then minimize the worst distance to a returned pose.

    At most one extra pose per seed. Distances use exact-name rounded points;
    secondary objective is mean nearest distance across unique geometries.
    """
    identities = sorted(poses[primary])
    groups = {}
    unique = {}
    indices = {}
    for label in order:
        pose = poses[label]
        if pose.keys() != poses[primary].keys():
            raise ValueError("coverage candidates must share an exact atom mask")
        coordinates = tuple(tuple(pose[atom]) for atom in identities)
        index = unique.setdefault(coordinates, len(unique))
        indices[label] = index
        group = groups.setdefault(label.split("/", 1)[0], {})
        group.setdefault(index, label)

    points = np.asarray(list(unique), dtype=float)
    if not identities or not np.isfinite(points).all():
        raise ValueError("empty mask or nonfinite pose coordinates")
    delta = points[:, None] - points[None, :]
    distances = np.sqrt(np.mean(np.sum(delta**2, axis=-1), axis=-1))
    start = indices[primary]
    alternatives = [[None, *(n for i, n in group.items() if i != start)]
                    for group in groups.values()]
    ranks = {n: i for i, n in enumerate(order)}
    best_key = None
    for choices in product(*alternatives):
        labels = [primary, *(n for n in choices if n is not None)]
        centers = [indices[n] for n in labels]
        if len(set(centers)) != len(centers):
            continue
        nearest = distances[:, centers].min(axis=1)
        key = (nearest.max(), nearest.mean(), len(labels), sorted(ranks[n] for n in labels))
        if best_key is None or key < best_key:
            best_key, best_labels = key, labels
    return best_labels
