from math import comb

import numpy as np

from search.code.ambient_field_candidates import _four_squares
from theory.tests.test_odd_denominator_frames import left_matrix
from theory.tests.test_ternary_frame_descent import (
    g, identity, packet_change, right_imaginary, u0, v0,
)


def denominator_counts(numerator, exponent):
    """Count nonintegral Smith factors after each scaling, over Z/(3**e)."""
    counts = [0] * exponent
    work = numerator.copy()
    for level in range(exponent):
        modulus = 3 ** (exponent - level)
        work %= modulus
        pivots = 0
        while work.size:
            units = np.argwhere(work % 3 != 0)
            if not len(units):
                break
            i, j = units[0]
            work[[0, i]] = work[[i, 0]]
            work[:, [0, j]] = work[:, [j, 0]]
            inverse = pow(int(work[0, 0]), -1, modulus)
            multipliers = (inverse * work[1:, :1]) % modulus
            work = (work[1:, 1:] - multipliers * work[:1, 1:]) % modulus
            pivots += 1
        for j in range(exponent - level):
            counts[j] += pivots
        work //= 3
    return counts


def test_full_smith_counts_with_deep_panel():
    # Two left axes. Construct the actual moving even part, then add the
    # four columns with units at a site where that change vanishes.
    x = (7, 2, 7, 7)
    c = sum(x[1:])
    y = left_matrix((0, *(3 * v - c for v in x[1:])))
    three_t = np.zeros((4, 4), dtype=int)
    three_t[0, 0] = -3
    three_t[1:, 1:] = 3 * identity[:3, :3] - 2
    factor = np.kron(three_t, three_t) - 9 * np.eye(16, dtype=int)
    even_change = 2 * np.kron(factor, y)  # denominator 27
    panel = np.kron(np.kron(u0, u0)[:, None], identity)
    height = 3 ** 5
    numerator = (height // 27) * even_change - panel @ g @ panel.T
    assert denominator_counts(even_change, 3) == [26, 12, 2]
    assert denominator_counts(numerator, 5) == [30, 16, 6, 4, 4]


def axis_change(axis, p):
    dimension = 4 ** 3
    result = np.zeros((4 * dimension, 4 * dimension), dtype=np.int64)
    points = np.arange(dimension).reshape(4, 4, 4)
    for fibre in np.moveaxis(points, axis, -1).reshape(-1, 4):
        labels = (4 * fibre[:, None] + np.arange(4)).ravel()
        result[np.ix_(labels, labels)] = packet_change(p)
    return result


def test_bounded_change_replaces_two_left_axes_and_adds_one_right_axis():
    left = left_matrix((0, 1, 1, 1))
    right = right_imaginary((1, 1, 1))
    l0, l1 = (axis_change(i, left) for i in range(2))
    r0, r1, r2 = (axis_change(i, right) for i in range(3))
    old = l1 @ l0  # denominator 9
    new = r2 @ r1 @ r0  # denominator 27
    change = r2 @ r1 @ l1.T @ r0 @ l0.T  # denominator 243
    assert np.array_equal(change @ old, 81 * new)
    assert np.array_equal(change @ change.T, 243 ** 2 * np.eye(len(change)))
    panel = np.kron(np.kron(np.kron(v0, v0), v0)[:, None], identity)
    assert np.array_equal(old @ panel,
                          9 * np.kron(np.kron(np.kron(u0, u0), v0)[:, None], left @ left))
    assert np.array_equal(new @ panel,
                          27 * np.kron(np.kron(np.kron(u0, u0), u0)[:, None], right @ right @ right))


def test_index_sum_matches_the_profile_at_all_depths():
    for ell in range(1, 25):
        multiplicities = [comb(2 * ell, ell) // 2]
        multiplicities.extend(comb(2 * ell, ell - i) for i in range(1, ell + 1))
        counts = [2 * (sum(multiplicities[j:]) + sum(multiplicities[j+1:]))
                  for j in range(ell + 1)]
        assert sum(counts) == 4 ** ell + 2 * ell * comb(2 * ell, ell)
        if ell > 1:
            assert all(high >= 4 * low for high, low in zip(counts, previous))
        previous = counts


def test_primitive_four_squares_at_high_two_adic_valuation():
    multiplier = left_matrix((1, 1, 1, 0))
    for even_part in (2, 4, 8, 10, 16, 22, 26, 50):
        z = np.array(_four_squares(even_part))
        for exponent in range(7):
            m = 16 * even_part * 3 ** exponent
            values = 4 * np.sort(np.abs(z))
            assert values @ values == m
            assert np.any(values % 3)
            if all((sum(values) - item) % 3 == 0 for item in values):
                values[0] *= -1
            assert any((sum(values) - item) % 3 for item in values)
            assert sum(values) % 8 == m % 8
            assert sum(values) > 0 and 4 * sum(values) ** 2 >= m
            z = multiplier @ z


def test_trace_obstruction_and_independent_column_switch():
    right_i = right_imaginary((1, 0, 0))
    for unit in identity:
        assert np.trace(left_matrix(unit) @ right_i) == 0
    for x, h, v in [
        ((1, 2, 2, 4), 9, np.append(np.tile(v0, 6), 3)),
        ((0, 1, 2, 2), 5, np.array([3, 3] + [1] * 7)),
    ]:
        m = len(v)
        n = 4 * m
        assert sum(y * y for y in x) == m and v @ v == h * sum(x)
        panel = np.kron(v[:, None], identity)
        base = 2 * np.kron(np.eye(m, dtype=int), left_matrix(x))
        numerator = h * base - panel @ g @ panel.T
        symmetric_part = 2 * h * x[0] * np.eye(n, dtype=int) - panel @ panel.T
        assert np.array_equal(numerator + numerator.T, 2 * symmetric_part)
        trace = int(np.trace(numerator))
        assert trace == 4 * h * (2 * m * x[0] - sum(x))
        if x[0]:
            assert abs(trace) > n * h
        else:
            assert -n * h < trace < 0
        switch = np.kron(np.eye(m, dtype=int), right_i)
        switched = numerator @ switch
        assert np.array_equal(switched @ switch.T, numerator)
        assert np.array_equal(switched @ switched.T, n * h**2 * np.eye(n, dtype=int))
        assert np.all(switched % 2 == 1)
        assert np.trace(switched) == 0
        assert min(switched.diagonal()) < 0 < max(switched.diagonal())
