from dataclasses import replace

import numpy as np
import pytest

from search.code.dyadic_partial_lift import sylvester
from theory.code.dyadic_modular_orders import symmetric_paley
from theory.code.two_axis_score_extension import TwoAxisWitness, build_two_axis_extension
from theory.code.two_global_join_lines import NativePairCompletion, NativePairFailure, finish_native_pair
from theory.tests.test_local_join_criterion import unpack
from theory.tests.test_two_axis_score_extension import example


@pytest.mark.parametrize("pivot", [-1, 1])
def test_four_lines_against_the_full_gram_preserving_the_exterior(pivot):
    small, large, other, z, w, y, v = example()
    initial = build_two_axis_extension(small, large, other, z, w, pivot * np.array(y),
                                       pivot * np.array(v))
    assert isinstance(initial, TwoAxisWitness)
    a = initial.added_index
    raw = initial.matrix.copy()
    raw[a + 1:, a + 1:] = -1
    initial = replace(initial, matrix=raw, globally_verified_added_lines=False)
    before = raw.copy()
    result = finish_native_pair(initial, 1, 2)
    assert isinstance(result, NativePairCompletion)
    assert result.globally_verified_rows == (1, a) and result.globally_verified_columns == (2, a)
    assert result.witness.globally_verified_added_lines and result.witness.margin_failure is None
    assert result.witness.row_donors == initial.row_donors
    assert result.witness.column_donors == initial.column_donors
    assert not result.witness.matrix.flags.writeable
    matrix = result.witness.matrix.astype(np.int64)
    np.testing.assert_array_equal(raw, before)
    np.testing.assert_array_equal(matrix[:a + 1], before[:a + 1])
    np.testing.assert_array_equal(matrix[:, :a + 1], before[:, :a + 1])
    assert np.all(np.abs(matrix) == 1)
    gram_rows, gram_cols = matrix @ matrix.T, matrix.T @ matrix
    identity = len(matrix) * np.eye(len(matrix), dtype=int)
    np.testing.assert_array_equal(gram_rows[[1, a]], identity[[1, a]])
    np.testing.assert_array_equal(gram_cols[[2, a]], identity[[2, a]])
    np.testing.assert_array_equal(gram_rows[:a + 1, :a + 1], identity[:a + 1, :a + 1])
    np.testing.assert_array_equal(gram_cols[:a + 1, :a + 1], identity[:a + 1, :a + 1])


def test_infeasible_native_labels_return_the_rectangle_whose_margin_exceeds_its_height():
    small = unpack(symmetric_paley(11))
    small = small * small[0] * small[:, :1] * small[0, 0]
    large = np.asarray(sylvester(16))
    z = np.ones(12, dtype=int)
    z[next(i for i in range(1, 12) if small[i, i] == -1)] = -1
    y = np.ones(16, dtype=int)
    y[[1, 2, 4]] = -1
    initial = build_two_axis_extension(small, large, large, z, z, y, y)
    assert isinstance(initial, TwoAxisWitness)
    before = initial.matrix.copy()
    result = finish_native_pair(initial, 0, 0)
    assert isinstance(result, NativePairFailure)
    assert (result.row_label, result.column_label, result.row_class, result.column_class) == (0, 0, -1, 1)
    assert "do not accommodate" in result.reason
    # In that rectangle a column of three signs would need sum −5.
    a = len(small)
    p = y * before[0, a:]
    q = y * before[a:, 0]
    assert sum(q[1:] == -1) == 3
    right = before[:a, a:].T.astype(int)
    sums = y * (right @ (z + small[:, 0])) // 2 + int(q[0] == -1)
    assert min(sums[1:][p[1:] == 1]) == -5
    np.testing.assert_array_equal(initial.matrix, before)


def test_empty_rectangles_and_invalid_native_label():
    initial = build_two_axis_extension([[1]], [[1]], [[1]], [1], [1], [1], [1])
    result = finish_native_pair(initial, 0, 0)
    assert isinstance(result, NativePairCompletion)
    np.testing.assert_array_equal(result.witness.matrix, initial.matrix)
    with pytest.raises(ValueError, match="native labels"):
        finish_native_pair(initial, 1, 0)
    wrong = replace(initial, matrix=np.ones_like(initial.matrix))
    with pytest.raises(ValueError, match="orthogonal Grams"):
        finish_native_pair(wrong, 0, 0)
