"""Exact checks of the crop identity and the square-root boundary construction."""

import numpy as np
import pytest


@pytest.mark.parametrize("side", [2, 4, 8])
def test_whole_block_crop_at_square_root_gap(side):
    basis = np.array([[(-1) ** ((i & j).bit_count()) for j in range(side)]
                      for i in range(side)], dtype=np.int64)
    count = side + 1
    signs = {}
    for i in range(count):
        neighbours = [j for j in range(count) if j != i]
        for offset, j in enumerate(neighbours):
            signs[i, j] = basis[(offset + i) % side]
    zero = np.zeros((side, side), dtype=np.int64)
    donor = np.block([[zero if i == j else np.outer(signs[i, j], signs[j, i])
                       for j in range(count)] for i in range(count)])
    weight = side ** 2
    assert np.array_equal(donor, donor.T)
    assert np.array_equal(donor @ donor, weight * np.eye(count * side, dtype=int))

    removed = side // 2
    surviving_blocks = [j for j in range(count) if j != removed]
    keep = [j * side + k for j in surviving_blocks for k in range(side)]
    omitted = list(range(removed * side, (removed + 1) * side))
    crop = donor[np.ix_(keep, keep)]
    result = crop.copy()
    for position, i in enumerate(surviving_blocks):
        block = slice(position * side, (position + 1) * side)
        u = signs[i, removed]
        result[block, block] = np.outer(u, u)
        holes = np.flatnonzero(donor[i * side] == 0)
        strip = donor[np.ix_(omitted, holes)]
        # Its Gram is side times a sign dyad, with sole nonzero eigenvalue side².
        assert np.array_equal(strip.T @ strip, side * np.outer(u, u))
    assert np.array_equal(result[crop != 0], crop[crop != 0])
    assert np.all(abs(result) == 1)
    assert np.array_equal(result @ result.T, weight * np.eye(weight, dtype=int))


def test_frobenius_identity_with_nonzero_deleted_corner_and_cross_term():
    first = np.ones((2, 2), dtype=np.int64)
    second = np.array([[1, -1], [-1, 1]], dtype=np.int64)
    zero = np.zeros_like(first)
    donor = np.block([[zero, first, second], [second, zero, first],
                      [first, second, zero]])
    kept = [1, 3, 4, 5]
    omitted = [0, 2]
    a = donor[np.ix_(kept, kept)]
    b = donor[np.ix_(kept, omitted)]
    c = donor[np.ix_(omitted, kept)]
    d = donor[np.ix_(omitted, omitted)]
    result = np.array([[1, 1, -1, 1], [1, -1, 1, 1], [1, -1, -1, -1],
                       [1, 1, 1, -1]], dtype=np.int64)
    correction = result - a
    assert np.all(correction[a != 0] == 0)
    assert np.all(abs(correction[a == 0]) == 1)
    assert np.array_equal(donor @ donor.T, 4 * np.eye(6, dtype=int))
    assert np.array_equal(result.T @ result, 4 * np.eye(4, dtype=int))
    cross = np.sum((b @ d.T @ c) * correction)
    assert cross == -4
    assert np.sum((correction @ a.T) ** 2) == np.sum((b @ d.T) ** 2) - 2 * cross
    assert (np.sum((correction @ a.T) ** 2) + np.sum((correction @ c.T) ** 2)
            == 4 * np.sum(correction ** 2))
