"""Assign quaternary donor rows to compressed scalar-group heads."""

from collections import defaultdict
from operator import index

import numpy as np


def _labels(labels, pool_size):
    labels = np.asarray(labels)
    if labels.ndim != 1 or (labels.size and labels.dtype.kind not in "iu"):
        raise ValueError("labels must be a one-dimensional sequence of integers")
    if np.any(labels < 0) or np.any(labels >= pool_size):
        raise ValueError("a label lies outside the supplied group pool")
    return labels.astype(np.intp, copy=False)


def assign_grouped_rows(heads, donor, labels, *, physical_index=None):
    """Append each donor row to the selected group's complex heads.

    Supply grouped heads of shape (groups, physical indices, bulk width) and
    donor rows of shape (donors, tail width), both in fourth-root exponents.
    The result has one row per donor and physical index, in that order.
    Give physical_index as one integer for all donors or a one-dimensional
    vector of integers, one per donor, to return a single row per donor.
    Repeated labels materialize a colliding trial. Orthogonality depends on
    the source Grams.
    """
    heads, donor = np.asarray(heads), np.asarray(donor)
    if heads.ndim != 3 or min(heads.shape) < 1 or donor.ndim != 2 or donor.shape[1] < 1:
        raise ValueError("supply nonempty grouped heads and a donor matrix of positive width")
    labels = _labels(labels, len(heads))
    if len(labels) != len(donor):
        raise ValueError("supply one group label per donor row")
    if physical_index is None:
        picked = heads[labels]
    else:
        positions = np.asarray(physical_index)
        if positions.ndim == 0:
            positions = np.asarray(index(physical_index))
        elif positions.shape != labels.shape or (positions.size and positions.dtype.kind not in "iu"):
            raise ValueError("physical_index must be one integer or one integer per donor")
        if np.any(positions < 0) or np.any(positions >= heads.shape[1]):
            raise ValueError("physical_index lies outside the supplied group")
        picked = heads[labels, positions.astype(np.intp, copy=False)][:, None, :]
    for phases in (picked, donor):
        if phases.dtype.kind not in "iu" or np.any(phases < 0) or np.any(phases > 3):
            raise ValueError("selected entries must be integer fourth-root exponents 0..3")
    width = heads.shape[2] + donor.shape[1]
    result = np.empty((len(labels), picked.shape[1], width), dtype=np.uint8)
    result[:, :, :heads.shape[2]] = picked
    result[:, :, heads.shape[2]:] = donor[:, None, :]
    return result.reshape(len(labels) * picked.shape[1], width)


def redraw_group_collisions(labels, pool_size, rng):
    """Independently redraw both members of a colliding pair until labels differ.

    The caller supplies the initial labels and a NumPy random generator. The
    returned array is a fresh assignment; no matrix rows are materialized.
    Starting from independent uniform labels yields a uniform ordered injection:
    the choice of a conflicting pair depends only on equality and arrival order.
    """
    pool_size = index(pool_size)
    if pool_size < 1:
        raise ValueError("pool_size must be positive")
    assignment = _labels(labels, pool_size).copy()
    if len(assignment) > pool_size:
        raise ValueError("distinct labels require at least one group per donor")
    occupied = defaultdict(set)
    for donor, label in enumerate(assignment):
        occupied[label].add(donor)
    # Dict insertion order makes the schedule equivariant under relabeling the pool.
    crowded = {label: None for label, members in occupied.items() if len(members) >= 2}
    while crowded:
        label, _ = crowded.popitem()
        members = occupied[label]
        pair = (members.pop(), members.pop())
        if len(members) >= 2:
            crowded[label] = None
        if not members:
            del occupied[label]
        for donor, replacement in zip(pair, rng.integers(pool_size, size=2)):
            assignment[donor] = replacement
            members = occupied[replacement]
            members.add(donor)
            if len(members) >= 2:
                crowded[replacement] = None
    return assignment
