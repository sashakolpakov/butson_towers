from itertools import combinations

import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.quaternary_simplex_completion import (
    complete_hidden_simplex_prefix, complete_quaternary_last_three, complete_simplex_prefix,
    forced_adjacent_rows,
)


def column_gram(exponents):
    real = np.array([1, 0, -1, 0], dtype=np.int32)[exponents]
    imag = np.array([0, 1, 0, -1], dtype=np.int32)[exponents]
    return real.T @ real + imag.T @ imag, real.T @ imag - imag.T @ real


def scarpis_prefix(q):
    # For q=3 the compressed Paley donor at prime 7 has order four.
    seed = paley_quaternary_donor(7 if q == 3 else q)
    seed = (seed - seed[:1, :] - seed[:, :1] + seed[0, 0]) % 4
    core = seed[1:, 1:]

    x, y = np.indices((q, q)).reshape(2, -1)
    forms = [x, *((y + slope * x) % q for slope in range(q))]
    prefix = np.column_stack([core[form] for form in forms])
    return prefix, seed


@pytest.mark.parametrize("q", [3, 5, 13])
def test_scarpis_prefix_has_simplex_residual_and_completes(q):
    prefix, seed = scarpis_prefix(q)
    width = q * (q + 1)
    assert prefix.shape == (width - q, width)

    classes = np.repeat(np.arange(q + 1), q)
    expected = (q + 1) * np.equal.outer(classes, classes) - 1
    identity = width * np.eye(width, dtype=int)
    real, imag = column_gram(prefix)
    np.testing.assert_array_equal(identity - real, expected)
    assert not np.any(imag)

    missing_rows = np.repeat(seed[1:, :], q, axis=1)
    completed = np.vstack((prefix, missing_rows))
    real, imag = column_gram(completed)
    np.testing.assert_array_equal(real, identity)
    assert not np.any(imag)

    # Restore the rows using only the prescribed prefix and a separately
    # phased donor. Permuting columns mixes the parallel classes.
    rng = np.random.default_rng(507)
    permutation = rng.permutation(width)
    prefix = (prefix[:, permutation] + np.arange(width) % 4) % 4
    donor = (seed + np.arange(q + 1) + 1) % 4
    recovered = complete_simplex_prefix(prefix, donor)
    assert recovered is not None
    np.testing.assert_array_equal(recovered[:-q], prefix)
    real, imag = column_gram(recovered)
    np.testing.assert_array_equal(real, identity)
    assert not np.any(imag)


def test_conference_prefix_can_complete_outside_the_simplex_pattern():
    donor = paley_quaternary_donor(5)
    full = paley_quaternary_donor(13)
    # Five missing rows in width fourteen cannot have six equal classes.
    assert complete_simplex_prefix(full[:-5], donor) is None


def normalized_lines(rows):
    return {tuple(row) for row in (rows - rows[:, :1]) % 4}


@pytest.mark.parametrize("q", [5, 13])
def test_each_three_row_deletion_recovers_the_three_lines(q):
    full = paley_quaternary_donor(q)
    for missing in combinations(range(q + 1), 3):
        prefix = np.delete(full, missing, axis=0)
        forced = forced_adjacent_rows(prefix)
        assert len(forced) == 3 and np.all(forced[:, 0] == 0)
        assert normalized_lines(forced) == normalized_lines(full[list(missing)])
        recovered = np.vstack((prefix, forced))
        real, imag = column_gram(recovered.T)
        np.testing.assert_array_equal(real, (q + 1) * np.eye(q + 1, dtype=int))
        assert not np.any(imag)


def test_adjacent_pair_test_can_return_a_proper_subset():
    full = paley_quaternary_donor(13)
    forced = forced_adjacent_rows(full[5:])
    assert normalized_lines(forced) == normalized_lines(full[[0, 1, 4]])
    assert forced.shape == (3, 14)


@pytest.mark.parametrize("q", [5, 13])
def test_one_hidden_scarpis_row_and_its_simplex_complete_together(q):
    prefix, seed = scarpis_prefix(q)
    rng = np.random.default_rng(8841)
    prefix = np.delete(prefix, q, axis=0)
    order = rng.permutation(prefix.shape[1])
    prefix = (prefix[:, order] + rng.integers(4, size=len(order))) % 4
    donor = (seed + np.arange(q + 1) + 1) % 4
    full = complete_hidden_simplex_prefix(prefix, donor)
    assert full is not None
    np.testing.assert_array_equal(full[:len(prefix)], prefix)
    identity = len(order) * np.eye(len(order), dtype=int)
    for exponents in (full, full.T):
        real, imag = column_gram(exponents)
        np.testing.assert_array_equal(real, identity)
        assert not np.any(imag)


@pytest.mark.parametrize("missing", [0, 1, 2, 3])
def test_last_three_walsh_fallbacks_and_prescribed_phases(missing):
    walsh = np.array([[0, 0, 0, 0], [0, 2, 0, 2],
                      [0, 0, 2, 2], [0, 2, 2, 0]])
    prefix = (walsh[:4 - missing, [1, 3, 2, 0]] + [3, 1, 2, 0]) % 4
    if missing in (2, 3):
        assert not len(forced_adjacent_rows(prefix))
    full = complete_quaternary_last_three(prefix)
    np.testing.assert_array_equal(full[:len(prefix)], prefix)
    for exponents in (full, full.T):
        real, imag = column_gram(exponents)
        np.testing.assert_array_equal(real, 4 * np.eye(4, dtype=int))
        assert not np.any(imag)


def test_last_three_uses_adjacent_pairs_at_width_six():
    prefix = paley_quaternary_donor(5)[2:5]
    assert len(forced_adjacent_rows(prefix)) == 3
    full = complete_quaternary_last_three(prefix)
    np.testing.assert_array_equal(full[:3], prefix)
    for exponents in (full, full.T):
        real, imag = column_gram(exponents)
        np.testing.assert_array_equal(real, 6 * np.eye(6, dtype=int))
        assert not np.any(imag)
