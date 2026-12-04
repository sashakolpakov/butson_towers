from itertools import combinations, product

import numpy as np
import pytest


def test_physical_signs_have_distinct_fourier_vectors_on_overlapping_quotients():
    length = 35_595
    period = 105
    capacity = length // period
    totals = np.array([-105, 73, 355, 1])
    u = np.array([-105, -121, -85, -52])
    v = u.copy()
    v[0] *= -1
    assert u @ u == v @ v == length
    assert totals @ totals == 4 * length
    assert np.all((totals - 2 * u) % period == 0)
    assert np.all((2 * v - 2 * u) % period == 0)

    # The base profile has value 2u at every nontrivial character.
    # The order-three Ramanujan sum moves just that conductor to 2v.
    residues = np.arange(period)
    cells = np.tile((totals - 2 * u) // period, (period, 1))
    cells[0] += 2 * u
    ramanujan_three = np.where(residues % 3 == 0, 2, -1)
    cells += ramanujan_three[:, None] * ((2 * v - 2 * u) // period)
    assert np.all(abs(cells) <= capacity)
    assert np.all((capacity - cells) % 2 == 0)

    positive_counts = (capacity + cells) // 2
    words = np.empty((length, 4), dtype=int)
    for residue in range(1, (period + 1) // 2):
        positions = np.arange(residue, length, period)
        words[positions] = np.where(
            np.arange(capacity)[:, None] < positive_counts[residue], 1, -1
        )
        words[-positions] = words[positions]
    words[0] = 2 * (positive_counts[0] % 2) - 1
    positions = period * np.arange(1, (capacity + 1) // 2)
    words[positions] = np.where(
        np.arange(capacity // 2)[:, None] < positive_counts[0] // 2, 1, -1
    )
    words[-positions] = words[positions]
    np.testing.assert_array_equal(words[1:], words[:0:-1])
    np.testing.assert_array_equal(words.sum(axis=0), totals)

    for divisor in (3, 5, 7, 15, 21, 35, 105):
        # Sum the physical entries again before taking literal cyclic dot products.
        compressed = words.reshape(-1, divisor, 4).sum(axis=0)
        if divisor == period:
            np.testing.assert_array_equal(compressed, cells)
        if divisor in (3, 5):
            # Equal nonzero-residue coefficients give the same real value
            # compressed[0]-compressed[1] at every primitive prime-order root.
            assert np.all(compressed[1:] == compressed[1])
            expected = 2 * (v if divisor == 3 else u)
            np.testing.assert_array_equal(compressed[0] - compressed[1], expected)
        for shift in range(divisor):
            correlation = np.sum(compressed * np.roll(compressed, shift, axis=0))
            assert correlation == (4 * length if shift == 0 else 0)

    assert np.sum(words * np.roll(words, period, axis=0)) != 0


@pytest.mark.parametrize("reflected", [False, True])
def test_anchored_sign_flips_preserve_margins_that_omit_an_active_axis(reflected):
    shape = (3, 5, 7)
    axes = tuple(range(len(shape)))
    target = (2, 3, 4)
    length = 31 * 105
    sites = np.arange(length)
    residues = tuple(sites % modulus for modulus in shape)
    words = np.where(np.minimum(sites, length - sites) % 2 == 0, 1, -1)
    for active in ((0, 1), (1, 2), (0, 1, 2)):
        before = words.copy()
        for corner in product((0, 1), repeat=len(active)):
            cell = list(target)
            for axis, use_target in zip(active, corner):
                if not use_target:
                    cell[axis] = 0
            direction = (-1) ** (len(active) - sum(corner))
            eligible = (sites > 0) & (sites <= length // 2) & (words == -direction)
            for axis, coordinate in enumerate(cell):
                eligible &= residues[axis] == coordinate
            available = np.flatnonzero(eligible)
            assert available.size
            site = available[0]
            words[site] = direction
            if reflected:
                words[-site] = direction

        change = np.zeros(shape, dtype=int)
        np.add.at(change, residues, words - before)
        assert words[0] == before[0]
        if reflected:
            np.testing.assert_array_equal(words[1:], words[:0:-1])
        for count in range(len(axes) + 1):
            for retained in combinations(axes, count):
                omitted = tuple(axis for axis in axes if axis not in retained)
                difference = change.sum(axis=omitted)
                if not set(active).issubset(retained):
                    assert np.all(difference == 0)
                    continue
                interior = difference[(slice(1, None),) * len(retained)]
                assert np.count_nonzero(interior) == (2 if reflected else 1)
                assert np.max(abs(interior)) == 2
                assert difference[tuple(target[axis] for axis in retained)] == 2
                if reflected:
                    assert difference[tuple(-target[axis] for axis in retained)] == 2
