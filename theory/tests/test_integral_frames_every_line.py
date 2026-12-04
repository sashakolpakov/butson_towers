import numpy as np
import pytest

from search.code.ambient_field_candidates import _quaternion
from search.code.dyadic_partial_lift import sylvester
from theory.code.integral_frames_every_line import every_line_integral_frame


def sources():
    skew = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                     [-1, -1, 0, 1], [-1, 1, -1, 0]], dtype=np.int64)
    involution = np.eye(4, dtype=np.int64)[[0, 1, 3, 2]]
    involution[0] *= -1
    first_row = np.array([-1, 1, 1, 0, 1, 0, 0], dtype=np.int64)
    weighing = np.stack([np.roll(first_row, i) for i in range(7)])
    return skew, involution, weighing


@pytest.mark.parametrize(("k", "x", "z"), [
    (4, (4, 0, 0, 0), (8, 0, 0, 0)),
    (2, (0, -3, -1, 1), (0, 1, 3, 5)),
    (2, (0, -3, 1, -2), (0, 1, 1, 6)),
    (8, (3, -5, 2, -3), (-5, -9, 6, 1)),
])
def test_full_integer_gram_and_all_line_counts(k, x, z):
    skew, involution, weighing = sources()
    fixed = 1
    frame = every_line_integral_frame(skew, involution, fixed, sylvester(k), weighing, x, z)
    m = sum(i*i for i in z)
    order = 4 * m
    c, t, ell = 4, 4, 3
    core = c*k*t
    enlarged = (m - core) // ell
    expected = order * np.eye(order, dtype=np.int64)
    assert np.issubdtype(frame.dtype, np.integer)
    assert np.array_equal(frame @ frame.T, expected)
    assert np.array_equal(frame.T @ frame, expected)

    expanded_site = np.zeros(m, dtype=bool)
    expanded_site[fixed*k*t : (fixed*k+enlarged)*t] = True
    expanded_site[core:] = True
    expanded_line = np.tile(expanded_site, 4)
    signs = np.abs(frame) == 1
    for axis in (0, 1):
        counts = signs.sum(axis=axis)
        assert np.all(counts[~expanded_line] >= 4 * ((c-1)*k*t - 1))
        assert np.all(counts[expanded_line] >= 4 * (c-1)*k*(t-ell))


def test_incompatible_local_quaternions():
    skew, involution, weighing = sources()
    with pytest.raises(ValueError, match="agree modulo"):
        every_line_integral_frame(skew, involution, 1, sylvester(2), weighing,
                                  (0, -3, -1, 1), (0, 5, 3, 3))


def test_matching_norms_by_factoring_the_quaternion():
    # At m=143 the prescribed donor weight is 96 and the spatial modulus is four.
    m, weight, modulus = 143, 96, 4
    a = 7
    d = (weight // modulus + modulus*a) // 2
    y = np.array([d, 18, 1, 0])
    e = np.array([-2, -1, 1, 1])
    z = np.array([-5, -9, 6, 1])
    assert y @ y == a*m and e @ e == a
    assert np.array_equal(_quaternion(*e).T @ z, y)
    x = z - modulus*e
    assert z @ z == m and x @ x == m - weight
    assert np.array_equal(x, [3, -5, 2, -3])


def test_mixed_expansion_widths_on_the_same_frame():
    skew, involution, small_weighing = sources()
    first_row = np.array([0, 0, 1, -1, 0, -1, -1, 1, 1, 1, 1,
                          1, -1, 1, 0, 1, 0, -1, 1, 1, -1], dtype=np.int64)
    big_weighing = np.stack([np.roll(first_row, i) for i in range(21)])
    x, z = (2, 8, -2, 0), (-14, -8, -2, 0)
    frame = every_line_integral_frame(skew, involution, 1, sylvester(4), big_weighing,
                                      x, z, quarter_weighing=small_weighing, quarter_groups=1)
    m = 264
    expected = 4*m * np.eye(4*m, dtype=np.int64)
    assert np.array_equal(frame @ frame.T, expected)
    assert np.array_equal(frame.T @ frame, expected)
    # Each sheet has one full enlarged group (16+5), then one quarter (4+3).
    full = np.tile(np.isin(np.arange(m), np.r_[64:80, 256:261]), 4)
    small = np.tile(np.isin(np.arange(m), np.r_[80:84, 261:264]), 4)
    for axis in (0, 1):
        counts = (np.abs(frame) == 1).sum(axis=axis)
        assert np.all(counts[full] >= 4 * 3 * 4 * (16 - 5))
        assert np.all(counts[small] >= 4 * 3 * 4 * (16 - 4*3))
        assert np.all(counts[~(full | small)] >= 4 * (3*4*16 - 1))
