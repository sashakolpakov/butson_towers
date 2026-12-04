from itertools import combinations

import pytest
from sympy import Matrix, eye, ones, zeros

from theory.code.exterior_denominator_test import (
    PrimeCheck, analyze_anchor_panels, complete_exterior,
)


def walsh(n):
    return Matrix([[(-1) ** ((i & j).bit_count() % 2) for j in range(n)] for i in range(n)])


def blocks(full, missing_rows, missing_columns):
    rows = [i for i in range(full.rows) if i not in missing_rows]
    columns = [j for j in range(full.cols) if j not in missing_columns]
    return full[rows, columns], full[rows, missing_columns], full[missing_rows, columns]


def test_weight_six_annihilator_certifies_an_index_two_corner_in_signed_gauges():
    full = walsh(32)
    full.row_op(0, lambda x, _: -x)
    full.col_op(5, lambda x, _: -x)
    missing = [31, 2, 1, 4, 16, 8]
    result = complete_exterior(*blocks(full, missing, missing[::-1]))
    assert result.certificate.column_index == result.certificate.row_index == 2
    assert result.certificate.prime_checks == (PrimeCheck(2, True, True),)
    assert result.certificate.certified
    assert result.corner == full[missing, missing[::-1]]


def test_weight_four_annihilator_is_inconclusive_even_when_corner_exists():
    missing = [1, 2, 4, 7]
    result = complete_exterior(*blocks(walsh(16), missing, missing))
    assert result.certificate.column_index == result.certificate.row_index == 2
    assert result.certificate.prime_checks == (PrimeCheck(2, False, False),)
    assert not result.certificate.certified
    assert result.corner is None


def test_real_orthogonal_exterior_with_a_unique_nonsign_corner():
    full = walsh(16)
    missing_rows = [1, 2, 4, 8]
    missing_columns = [j for j in range(16) if j.bit_count() % 2]
    # The reflection preserves signs on the even-weight patterns only.
    tails = (eye(4) - ones(4) / 2) * full[missing_rows, :]
    for i, label in enumerate(missing_rows):
        full[label, :] = tails[i, :]
    a, b, f = blocks(full, missing_rows, missing_columns)
    assert full * full.T == 16 * eye(16)
    assert f.rank() == 4 and 0 in tails[:, missing_columns]
    result = complete_exterior(a, b, f)
    assert result.certificate.prime_checks == (PrimeCheck(2, False, False),)
    assert result.corner is None


def index_six_anchors(binary_width, ternary_weights):
    # Half-differences have even weight in one block and zero weighted
    # coordinate sum modulo three in the other. The all-ones anchor lies
    # in both congruence kernels.
    width = binary_width + len(ternary_weights)
    supports = [()] + list(combinations(range(binary_width), 2))
    for size in range(1, len(ternary_weights) + 1):
        for subset in combinations(range(len(ternary_weights)), size):
            if sum(ternary_weights[i] for i in subset) % 3 == 0:
                supports.append(tuple(binary_width + i for i in subset))
    return [[-1 if j in subset else 1 for j in range(width)] for subset in supports]


def test_different_axes_can_exclude_different_primes():
    columns = index_six_anchors(6, [1] * 6)
    rows = index_six_anchors(4, [1, 1, 1, 1, -1])
    certificate = analyze_anchor_panels(columns, rows)
    assert certificate.column_index == certificate.row_index == 6
    assert certificate.prime_checks == (PrimeCheck(2, True, False), PrimeCheck(3, False, True))
    assert certificate.certified


@pytest.mark.parametrize("missing_rows, missing_columns", [([0, 1], [3]), ([3], [0, 1])])
def test_rectangular_corner_on_either_axis(missing_rows, missing_columns):
    full = walsh(8)
    result = complete_exterior(*blocks(full, missing_rows, missing_columns))
    assert result.certificate.certified
    assert result.corner == full[missing_rows, missing_columns]


def test_deficient_panels_and_empty_corners():
    result = complete_exterior([[1]], [[1, 1, 1]], [[1], [1], [1]])
    assert result.certificate.column_index is None and result.certificate.row_index is None
    assert not result.certificate.certified
    assert result.corner is None
    complete = complete_exterior(zeros(0, 4), zeros(0, 0), walsh(4))
    assert complete.certificate.certified and complete.corner == zeros(4, 0)


def test_rejects_invalid_exteriors():
    full = walsh(8)
    a, b, f = blocks(full, [0, 1], [2, 3])
    with pytest.raises(ValueError, match="dimensions"):
        complete_exterior(a, b[1:, :], f)
    b[0, 0] *= -1
    with pytest.raises(ValueError, match="sign rows"):
        complete_exterior(a, b, f)
    with pytest.raises(ValueError, match="sign columns"):
        complete_exterior(a.T, f.T, b.T)
    with pytest.raises(ValueError, match="exact integer signs"):
        complete_exterior([[1.0]], [[1, 1, 1]], [[1], [1], [1]])
