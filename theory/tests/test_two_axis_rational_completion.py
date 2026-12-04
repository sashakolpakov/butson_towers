from dataclasses import replace
from math import lcm

import numpy as np
import pytest
from sympy import Matrix, Rational, eye

from search.code.dyadic_partial_lift import sylvester
from theory.code.two_axis_rational_completion import _pair_isometry, complete_two_axis_witness
from theory.code.two_axis_score_extension import build_two_axis_extension
from theory.tests.test_two_axis_score_extension import example


def test_residual_and_full_square_with_the_prescribed_signed_lines():
    a, h, k, z, w, y, v = example()
    witness = build_two_axis_extension(a, h, k, z, w, y, v)
    result = complete_two_axis_witness(witness, h, k)
    original = Matrix(witness.matrix)
    n, b, d = 12, 8, 4
    assert result.square[:5, :] == original[:5, :] and result.square[:, :5] == original[:, :5]
    assert result.residual.T * result.residual == n * eye(d)
    assert result.square.T * result.square == result.square * result.square.T == n * eye(n)
    missing_rows = Matrix(h)[[i for i in range(b) if i not in witness.row_donors], :]
    missing_columns = Matrix(k)[[i for i in range(b) if i not in witness.column_donors], :]
    assert result.residual * missing_rows[:, 0] == -missing_columns * Matrix(v)
    assert result.residual.T * missing_columns[:, 0] == -missing_rows * Matrix(y)
    entries = (*result.residual, *result.square)
    assert all(value.is_Rational for value in entries)
    assert result.common_denominator == lcm(*(int(value.q) for value in entries))
    assert result.common_denominator <= result.denominator_bound == 256 * b * n**7 * d**4
    assert all((result.common_denominator * value).is_Integer for value in entries)


def test_repeated_quaternion_blocks_complete_a_larger_gap():
    a, _, _, z, w, _, _ = example()
    h = np.asarray(sylvester(16))
    y, v = np.ones(16, dtype=int), np.ones(16, dtype=int)
    y[1] = v[3] = -1
    witness = build_two_axis_extension(a, h, h, z, w, y, v)
    result = complete_two_axis_witness(witness, h, h)
    assert result.residual.shape == (12, 12)
    assert result.square * result.square.T == 20 * eye(20)
    assert result.square[4, :] == Matrix(witness.matrix)[4, :]
    assert result.square[:, 4] == Matrix(witness.matrix)[:, 4]
    assert result.common_denominator <= 256 * 16 * 20**7 * 12**4


def test_unchosen_corner_signs_do_not_specify_the_rational_completion():
    a, h, k, z, w, y, v = example()
    witness = build_two_axis_extension(a, h, k, z, w, y, v)
    alternative = witness.matrix.copy()
    alternative[5:, 5:] *= -1
    first = complete_two_axis_witness(witness, h, k)
    second = complete_two_axis_witness(replace(witness, matrix=alternative), h, k)
    assert first == second


def test_detects_invalid_map_boundary_and_gap():
    a, h, k, z, w, y, v = example()
    witness = build_two_axis_extension(a, h, k, z, w, y, v)
    with pytest.raises(ValueError, match="row labels"):
        complete_two_axis_witness(replace(witness, row_donors=(0, 0, 0, 0)), h, k)
    with pytest.raises(ValueError, match="reproduce"):
        complete_two_axis_witness(replace(witness, column_donors=witness.column_donors[::-1]), h, k)
    corrupted = witness.matrix.copy()
    corrupted[4, 6] *= -1
    with pytest.raises(ValueError, match="orthogonality"):
        complete_two_axis_witness(replace(witness, matrix=corrupted), h, k)
    one = np.ones((1, 1), dtype=int)
    equal = build_two_axis_extension(one, one, one, [1], [1], [1], [1])
    with pytest.raises(ValueError, match="positive gap"):
        complete_two_axis_witness(equal, one, one)


def test_two_reflections_handle_dependent_vectors_and_unchanged_first_image():
    source = Matrix([[1, 1], [0, 1], [0, 0]])
    target = Matrix([[1, 1], [0, Rational(3, 5)], [0, Rational(4, 5)]])
    both = _pair_isometry(source, target)
    assert both * source == target and both.T * both == eye(3)
    assert _pair_isometry(source, source) == eye(3)
    source = Matrix([[1, 2], [0, 0]])
    target = Matrix([[0, 0], [1, 2]])
    dependent = _pair_isometry(source, target)
    assert dependent * source == target and dependent.T * dependent == eye(2)
    with pytest.raises(ValueError, match="different Grams"):
        _pair_isometry(source, 2 * target)
