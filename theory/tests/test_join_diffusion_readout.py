import pytest
from sympy import Float, Matrix, Rational, eye, zeros

from search.code.dyadic_partial_lift import sylvester
from theory.code.join_diffusion_readout import _radical_sign, decode_join_orientation
from theory.tests.test_sign_window_join import correlated_join


def test_rounding_and_one_pass_recover_the_same_exact_corner():
    a, b, c, d, e = correlated_join()
    w = Matrix([[3, 3, -1, 1], [3, -3, 1, 1], [1, -1, -3, -3], [1, 1, 3, -3]])
    expected = a.row_join(b).col_join(c.T.row_join((e.T * w * d - c.T * a.T * b) / 12))
    assert expected.T * expected == 20 * eye(20)
    raw = decode_join_orientation(a, b, c, d, e, 3 * w)
    assert raw.status == "rounded" and raw.completion == expected
    for i, j, cosine, sine, den in [(2, 3, 24, 7, 25), (0, 1, 24, 7, 25), (0, 3, 3, 4, 5)]:
        rot = eye(4)
        rot[i, i] = rot[j, j] = Rational(cosine, den)
        rot[i, j] = Rational(sine, den)
        rot[j, i] = -rot[i, j]
        w *= rot
    readout = decode_join_orientation(a, b, c, d, e, w)
    assert readout.status == "corrected" and readout.completion == expected
    assert sum(v != 0 for v in readout.rounded_corner - expected[8:, 8:]) == 4
    unresolved = decode_join_orientation(a, b, c, d, e)
    assert unresolved.completion is None and not unresolved.excludes_all_completions


def test_direct_exclusion_and_validation_of_orientations():
    a = Matrix(sylvester(4))
    tail = zeros(0, 4)
    changed = a.copy()
    changed.row_op(0, lambda v, _: -v)
    changed.col_op(0, lambda v, _: -v)
    excluded = decode_join_orientation(changed, a, a, tail, tail)
    assert excluded.excludes_all_completions and excluded.completion is None
    for v in (eye(3), Float(0.5) * eye(4), zeros(4), Matrix.diag(1, 2, 1, 1)):
        with pytest.raises(ValueError, match="orientation"):
            decode_join_orientation(*correlated_join(), orientation=v)


def test_radical_sign_has_exact_comparisons_at_zero_and_on_both_sides():
    for offset, coeff, squared, expected in [
        (-3, 2, Rational(9, 4), 1), (3, -2, Rational(9, 4), 1),
        (-3, 2, 2, -1), (3, -2, 2, 1), (-3, 2, 3, 1), (3, -2, 3, -1),
        (0, 0, 2, 1), (0, -1, 2, -1),
    ]:
        assert _radical_sign(offset, coeff, squared) == expected
