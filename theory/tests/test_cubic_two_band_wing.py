"""Count both exceptional directions in a scalar crop of a Walsh product."""

import numpy as np
import pytest
import sympy as sp


def walsh(order):
    return np.array(
        [[(-1) ** ((i & j).bit_count()) for j in range(order)]
         for i in range(order)],
        dtype=np.int64,
    )


def exact_rank(matrix):
    return sp.Matrix(matrix).to_DM().rank()


@pytest.mark.parametrize(
    ("whole_fibres", "last_band"),
    [(1, [1, 2, 5, 7, 8, 9, 12]), (2, [1, 2, 5, 8, 10, 13])],
)
def test_retained_and_omitted_modes_of_a_two_band_crop(whole_fibres, last_band):
    outer, inner = 4, 16
    order = outer * inner
    donor = np.kron(walsh(outer), walsh(inner))
    deleted_count = 12
    extra_count = deleted_count - whole_fibres * outer
    deleted = [a * inner + x for a in range(outer) for x in range(whole_fibres)]
    deleted.extend(range(whole_fibres, whole_fibres + extra_count))
    omitted = list(range(inner))
    omitted.extend(2 * inner + y for y in [9, 10, 11, 13, 14, 15])
    omitted.extend(3 * inner + y for y in last_band)
    kept_rows = sorted(set(range(order)) - set(deleted))
    kept_cols = sorted(set(range(order)) - set(omitted))
    wing = donor[np.ix_(kept_rows, kept_cols)]
    deleted_kept = donor[np.ix_(deleted, kept_cols)]
    deleted_omitted = donor[np.ix_(deleted, omitted)]
    small_gram = deleted_omitted @ deleted_omitted.T
    wing_gram = wing.T @ wing
    width = len(kept_cols)
    assert width % 2 == whole_fibres % 2

    np.testing.assert_array_equal(
        wing_gram + deleted_kept.T @ deleted_kept, order * np.eye(width, dtype=int)
    )
    np.testing.assert_array_equal(
        small_gram + deleted_kept @ deleted_kept.T, order * np.eye(deleted_count, dtype=int)
    )
    assert deleted_count - exact_rank(small_gram) == whole_fibres
    assert deleted_count - exact_rank(order * np.eye(deleted_count, dtype=int) - small_gram) == whole_fibres
    assert width - exact_rank(wing_gram) == whole_fibres
    assert (
        width - exact_rank(order * np.eye(width, dtype=int) - wing_gram)
        == width - deleted_count + whole_fibres
    )

    # Check the actual lost vectors, including the partly deleted inner fibres.
    for x in range(whole_fibres):
        for frequency, value in [(0, order), (1, 0)]:
            mode = np.array([walsh(outer)[j // inner, frequency] if j % inner == x else 0
                             for j in deleted])
            np.testing.assert_array_equal(small_gram @ mode, value * mode)
