from math import gcd, isqrt

import numpy as np
import pytest

from search.code.ambient_field_candidates import _four_squares
from search.code.dyadic_partial_lift import sylvester
from search.code.paley_sextic_operator import rank_mod_prime
from theory.code.dyadic_modular_orders import symmetric_paley


def left_matrix(coefficients):
    a, b, c, d = coefficients
    return np.array([[a, -b, -c, -d], [b, a, -d, c],
                     [c, d, a, -b], [d, -c, b, a]], dtype=np.int64)


def odd_three_squares(total):
    for first in range(1, isqrt(total) + 1, 2):
        remainder = total - first * first
        for second in range(1, isqrt(remainder) + 1, 2):
            last_square = remainder - second * second
            last = isqrt(last_square)
            if last * last == last_square and last % 2:
                return first, second, last
    raise AssertionError(f"missing three odd squares for {total}")


@pytest.mark.parametrize(("m", "denominator", "doublings"), [
    (1, 1, 2), (3, 3, 0), (5, 9, 0), (7, 25, 1), (9, 11, 0), (15, 27, 0),
    (17, 25, 0), (21, 81, 0),
])
def test_ordinary_rational_grams_and_entry_parity(m, denominator, doublings):
    numerator = frame_numerator(m, denominator)
    for _ in range(doublings):
        numerator = np.block([[numerator, numerator], [numerator, -numerator]])
    order = len(numerator)
    expected = order * denominator**2 * np.eye(order, dtype=np.int64)
    assert np.all(numerator % 2 == 1)
    assert np.array_equal(numerator @ numerator.T, expected)
    assert np.array_equal(numerator.T @ numerator, expected)
    if m == 5 and denominator == 9:
        assert set(numerator[4:8, 8]) == {-3, 1, 3}
        assert np.gcd.reduce(np.abs(numerator).ravel()) == 1


def frame_numerator(m, denominator, scale_norm=None):
    identity = np.eye(4, dtype=np.int64)
    v = np.vstack([left_matrix(_four_squares(denominator - m + 1))] + [identity] * (m - 1))
    twist = left_matrix((-1, 1, 1, 1))
    norm = m if scale_norm is None else scale_norm
    scale = np.kron(np.eye(m, dtype=np.int64), left_matrix(_four_squares(norm)))
    return (2 * denominator * np.eye(4 * m, dtype=np.int64) + v @ twist @ v.T) @ scale


@pytest.mark.parametrize(("a", "b", "h"), [
    (8, 12, 1), (16, 44, 1), (32, 108, 3), (16, 84, 5), (8, 180, 9),
])
def test_odd_residual_with_rank_four_change_in_the_full_join(a, b, h):
    n = a + b
    s = (b - a) // 4
    t = next(t for t in range((s + h - 1) // h, isqrt(n) + 1)
             if (h * t - s) % 8 == 0)
    v = np.ones(s, dtype=np.int64)
    v[:(h * t - s) // 8] = 3
    assert v @ v == h * t and v[-1] == 1

    y, z, w = odd_three_squares(n - t*t)
    if (t + y + z + w) % 4:
        y = -y
    transformed = sylvester(4) @ np.array([t, y, z, w])
    assert np.all(transformed % 4 == 0)
    x = transformed // 4
    assert x.sum() == t and x @ x == n // 4

    base = np.kron(2 * left_matrix(x), np.eye(s, dtype=np.int64))
    change = np.kron(left_matrix((1, 1, 1, 1)), np.outer(v, v))
    twist = h * base - change
    identity = np.eye(4*s, dtype=np.int64)
    assert np.array_equal(base @ base.T, n * identity)
    assert np.array_equal(twist @ twist.T, n * h*h * identity)
    # The four coordinates at an index with v_i=1 give an invertible
    # minor modulo every odd prime dividing the denominator.
    minor = change[s-1::s, s-1::s]
    assert np.array_equal(minor @ minor.T, 4 * np.eye(4, dtype=np.int64))
    if twist[0].sum() % 4:
        twist[:, 0] *= -1
    if twist[:, 0].sum() % 4:
        twist[0] *= -1

    large = np.array([[2 * ((row >> j) & 1) - 1 for j in range(b)]
                      for row in symmetric_paley(b - 1)], dtype=np.int64)
    other = np.roll(large, 1, axis=0)
    small = sylvester(a)
    numerator = other[a:].T @ twist @ large[a:] - h * other[:a].T @ small.T @ large[:a]
    assert np.all(numerator % 8 == 4)
    denom = h * b // 4
    full = np.block([[denom * small, denom * large[:a]],
                     [denom * other[:a].T, numerator // 4]])
    gram = n * denom**2 * np.eye(n, dtype=np.int64)
    assert np.all(full % 2 == 1)
    assert np.array_equal(full @ full.T, gram)
    assert np.array_equal(full.T @ full, gram)


@pytest.mark.parametrize(("m", "x", "prime"), [
    (41, (0, 0, 4, 5), 3), (26, (2, 2, 3, 3), 5),
    (44, (1, 3, 3, 5), 3), (88, (0, 4, 6, 6), 5),
    (48, (-2, 2, 2, 6), 3), (32, (0, 0, 4, 4), 5),
])
def test_full_square_with_only_four_denominator_directions(m, x, prime):
    t = sum(x)
    assert sum(value * value for value in x) == m
    assert t % 8 == m % 8 and m <= t*t <= 4*m
    h = 1
    while h * t < m:
        h *= prime**2
    v = np.ones(m, dtype=np.int64)
    v[:3] = odd_three_squares(h*t - m + 3)
    assert v @ v == h*t
    n = 4*m
    identity = np.eye(n, dtype=np.int64)
    base = np.kron(2 * left_matrix(x), np.eye(m, dtype=np.int64))
    correction = np.kron(left_matrix((1, 1, 1, 1)), np.outer(v, v))
    numerator = h * base - correction
    assert np.all(numerator % 2 == 1) and np.all(base % 2 == 0)
    assert np.array_equal(base @ base.T, n * identity)
    gram = n * h**2 * identity
    assert np.array_equal(numerator @ numerator.T, gram)
    assert np.array_equal(numerator.T @ numerator, gram)
    assert rank_mod_prime(numerator.tolist(), prime) == 4


@pytest.mark.parametrize(("a", "b", "h"), [(8, 12, 1), (8, 20, 3), (16, 20, 5)])
def test_odd_rational_join_with_three_sign_blocks(a, b, h):
    n, d = a + b, b - a
    small = sylvester(a)
    packed = symmetric_paley(b - 1)
    large = np.array([[2 * ((row >> j) & 1) - 1 for j in range(b)]
                      for row in packed], dtype=np.int64)
    upper, remaining = large[:a], large[a:]
    other = np.roll(large, 1, axis=0)
    left, tail = other[:a], other[a:]

    twist = frame_numerator(d // 4, h, scale_norm=n // 4)
    if twist[0].sum() % 4:
        twist[:, 0] *= -1
    if twist[:, 0].sum() % 4:
        twist[0] *= -1
    assert np.all(twist.sum(axis=0) % 4 == 0)
    assert np.all(twist.sum(axis=1) % 4 == 0)
    assert twist.sum() % 8 == 4
    assert np.array_equal(twist @ twist.T, n * h**2 * np.eye(d, dtype=np.int64))

    corner = tail.T @ twist @ remaining - h * left.T @ small.T @ upper
    assert np.all(corner % 8 == 4)
    denominator = b * h // 4
    numerator = np.block([[denominator * small, denominator * upper],
                          [denominator * left.T, corner // 4]])
    assert np.all(numerator % 2 == 1)
    expected = n * denominator**2 * np.eye(n, dtype=np.int64)
    assert np.array_equal(numerator @ numerator.T, expected)
    assert np.array_equal(numerator.T @ numerator, expected)
    assert np.any(corner % (b * h) != 0)


def test_order_twenty_transfer_needs_the_prime_five():
    n, denominator = 20, 9
    numerator = frame_numerator(5, denominator)
    target = np.array([[2 * ((row >> j) & 1) - 1 for j in range(n)] for row in symmetric_paley(19)])
    if (target @ numerator.T)[0, 0] % 4:
        target[:, 0] *= -1
    mixer = target @ numerator.T
    assert n * denominator // gcd(n * denominator, int(np.gcd.reduce(np.abs(mixer).ravel()))) == 45
    assert np.array_equal(mixer @ mixer.T, (n * denominator)**2 * np.eye(n, dtype=np.int64))
    assert np.array_equal(mixer @ numerator, n * denominator**2 * target)


def test_order_twenty_two_sided_transfer_uses_only_three():
    n = 20
    identity = np.eye(n, dtype=np.int64)
    source = frame_numerator(5, 9)
    target = np.array([[2 * ((row >> j) & 1) - 1 for j in range(n)]
                       for row in symmetric_paley(19)])
    # The reflected source and target row spaces modulo five gain one
    # common dimension per step. The last two normals have squared norm 18.
    normals = [
        {2: 1},
        {0: 1, 10: 1},
        {12: 1, 14: -1},
        {0: 1, 4: 1, 16: 1},
        {1: 1, 2: 1, 16: 1},
        {0: 1, 1: 1, 2: 1, 8: -1, 17: -1, 18: 1},
        {0: 1, 1: -1, 2: -1, 11: -1, 14: -1, 18: -1},
        {0: -2, 3: 1, 9: -1, 10: 2, 12: -1, 13: 1, 15: 1, 16: 2, 19: 1},
        {6: -1, 7: -1, 10: -1, 12: 2, 14: 2, 15: 1, 17: 1, 18: 1, 19: 2},
    ]
    right = identity.copy()
    right_denominator = 1
    assert rank_mod_prime(np.vstack((source, target)), 5) == 19
    for step, coefficients in enumerate(normals, start=1):
        z = np.zeros(n, dtype=np.int64)
        for index, value in coefficients.items():
            z[index] = value
        norm = int(z @ z)
        divisor = gcd(norm, 2)
        reflection = (norm * identity - 2 * np.outer(z, z)) // divisor
        right = right @ reflection
        right_denominator *= norm // divisor
        assert rank_mod_prime(np.vstack((source @ right, target)), 5) == 19 - step

    assert right_denominator == 3**8
    assert gcd(right_denominator, int(np.gcd.reduce(np.abs(right).ravel()))) == 1
    # L = H R^T Y^T / n. Alignment removes five; the selected normals
    # also give the required divisibility by four.
    product = target @ right.T @ source.T
    assert np.all(product % n == 0)
    left = product // n
    left_denominator = 9 * right_denominator
    assert gcd(left_denominator, int(np.gcd.reduce(np.abs(left).ravel()))) == 1
    assert np.array_equal(right @ right.T, right_denominator**2 * identity)
    assert np.array_equal(left @ left.T, left_denominator**2 * identity)
    assert np.array_equal(left @ source @ right,
                          left_denominator * 9 * right_denominator * target)
