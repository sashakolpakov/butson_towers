from collections import Counter
from itertools import product

import numpy as np
import pytest
from sympy import zeros

from theory.code.eight_row_completion import can_complete_eight_rows
from theory.code.scarpis_extension import paley_core


def walsh(n):
    return np.array([[(-1) ** (i & j).bit_count() for j in range(n)] for i in range(n)])


def paley_twelve():
    full = np.ones((12, 12), dtype=int)
    full[1:, 1:] = paley_core(11)[0]
    return full


def count_perpendicular_lines(prefix):
    # Enumerate every sign word by its two halves and match opposite sums.
    half = prefix.shape[1] // 2
    signs = np.array(list(product((-1, 1), repeat=half)))
    left = Counter(map(tuple, signs @ prefix[:, :half].T))
    right = Counter(map(tuple, -signs @ prefix[:, half:].T))
    return sum(count * right[sums] for sums, count in left.items()) // 2


def test_empty_prefix_keeps_width():
    assert can_complete_eight_rows(zeros(0, 8)) is True
    empty = np.empty((0, 8), dtype=int)
    assert count_perpendicular_lines(empty) == 128
    assert can_complete_eight_rows(empty) is True


def test_width_twelve_and_its_doubling_against_all_sign_rows():
    full = paley_twelve()
    for seed, expected_lines in ((np.tile(walsh(4), (1, 3)), 0), (full[:4], 32)):
        # The retained [H H] rows force every new row to be (v, -v).
        doubled = np.block([[full, full], [seed, -seed]])
        for prefix in (seed, doubled):
            lines = count_perpendicular_lines(prefix)
            assert lines == expected_lines
            expected = lines > 0
            assert can_complete_eight_rows(prefix) is expected
            # Row and column sign switches and permutations preserve completion.
            switched = prefix[::-1, ::-1].copy()
            switched[::3, :] *= -1
            switched[:, ::2] *= -1
            assert can_complete_eight_rows(switched.tolist()) is expected


def test_constant_column_products_can_give_both_answers():
    positive = np.tile(walsh(8), (1, 2))
    assert count_perpendicular_lines(positive) == 128
    full = paley_twelve()
    seed = np.tile(walsh(4), (1, 3))
    negative = np.block([[full, full], [seed, -seed]])
    full = np.kron(walsh(2), full)
    negative = np.block([[full, full], [negative, -negative]])
    assert negative.shape == (40, 48)
    assert np.all(positive.prod(axis=0) == 1)
    assert np.all(negative.prod(axis=0) == 1)
    assert can_complete_eight_rows(positive) is True
    assert can_complete_eight_rows(negative) is False


@pytest.mark.parametrize("invalid", [
    [],
    zeros(0, 12),
    np.ones((1, 9), dtype=int),
    np.ones((4, 12), dtype=int),
    [[1, -1], [1]],
    np.tile(walsh(4), (1, 3)).astype(float),
    np.zeros((4, 12), dtype=int),
])
def test_invalid_prefixes(invalid):
    with pytest.raises(ValueError):
        can_complete_eight_rows(invalid)
