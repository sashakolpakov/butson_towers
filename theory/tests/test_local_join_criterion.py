from itertools import product

import numpy as np
import pytest
from sympy import Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form

from search.code.dyadic_partial_lift import sylvester
from search.code.paley_sextic_operator import rank_mod_prime
from theory.code.dyadic_modular_orders import symmetric_paley, symmetric_paley_ii


CORRELATED_ROWS = (268, 3613, 598, 1840, 2385, 3172, 3914, 3478, 1407, 2855, 1027, 1989)


def unpack(rows):
    return np.array([[2 * ((row >> j) & 1) - 1 for j in range(len(rows))]
                     for row in rows], dtype=np.int64)


@pytest.mark.parametrize(("a", "b", "prime", "rank", "combined_rank"), [
    (8, 12, 3, 6, 8),
    (8, 20, 5, 8, 8),
    (16, 20, 5, 10, 16),
    (64, 68, 17, 34, 64),
])
def test_prescribed_join_column_spaces(a, b, prime, rank, combined_rank):
    small = sylvester(a)
    large = unpack(symmetric_paley(b - 1))
    assert np.array_equal(large @ large.T, b * np.eye(b, dtype=np.int64))
    assert np.array_equal(small @ small.T, a * np.eye(a, dtype=np.int64))
    assert b % prime == 0 and b % (prime**2) and a % prime
    rows = large[:a]
    transformed = small @ rows
    assert rank_mod_prime(rows, prime) == rank_mod_prime(transformed, prime) == rank
    assert rank_mod_prime(np.column_stack((rows, transformed)), prime) == combined_rank


def test_equal_first_layer_can_fail_modulo_nine():
    a = 20
    small = unpack(symmetric_paley(19))
    small[[0, 5, 6, 7, 8, 12, 16]] *= -1
    rows = unpack(symmetric_paley_ii(17))[:a]
    signed_indices = np.array([3, 4, -5, -7, 6, 2, -8, 9, 19, 1, -12,
                               -10, -13, -14, -11, -16, -20, -15, -17, 18])
    other = np.sign(signed_indices)[:, None] * rows[np.abs(signed_indices) - 1]
    transformed = small @ other
    combined = np.column_stack((rows, transformed))
    assert [rank_mod_prime(m, 3) for m in (rows, transformed, combined)] == [18, 18, 18]

    # Adjoin the multiples of nine to compute each module's full preimage
    # in Z^20. The determinant of its Hermite basis is its lattice index.
    indices = [hermite_normal_form(Matrix(m).row_join(9 * eye(a))).det()
               for m in (rows, transformed, combined)]
    assert indices == [81, 81, 9]


def test_even_switches_of_order_eight_fail_the_ternary_test():
    small = sylvester(8)
    rows = unpack(symmetric_paley(11))[:8]
    relations = np.array([[2, 2, 0, 1, 2, 1, 1, 0],
                          [0, 1, 2, 2, 2, 1, 0, 1]])
    assert rank_mod_prime(rows, 3) == 6 and rank_mod_prime(relations, 3) == 2
    assert np.all(relations @ rows % 3 == 0)
    switches = np.array([s for s in product((1, -1), repeat=8) if s.count(-1) % 2 == 0])
    assert len(switches) == 128
    for row_signs in switches:
        switched = (row_signs[:, None] * small) * switches[:, None, :]
        numerators = rows.T @ switched.transpose(0, 2, 1) @ rows
        assert np.all(np.abs(numerators).sum(axis=(1, 2)) >= 12 * 8**2)
        local = np.all(relations @ switched @ rows % 3 == 0, axis=(1, 2))
        assert not np.any(local)


def test_correlated_order_twenty_has_two_exact_corners():
    small = sylvester(8)
    small[6] *= -1
    first = unpack(symmetric_paley(11))
    second = unpack(CORRELATED_ROWS)
    assert np.array_equal(second @ second.T, 12 * np.eye(12, dtype=int))
    rows, tail = first[:8], first[8:]
    other, other_tail = second[:8], second[8:]
    numerators = other.T @ small.T @ rows
    assert np.abs(numerators).sum() == 832
    witness = np.array([[3, 3, -1, 1], [3, -3, 1, 1], [1, -1, -3, -3], [1, 1, 3, -3]])
    corner = other_tail.T @ witness @ tail - numerators
    assert np.all(np.abs(corner) == 12)
    full = np.block([[small, rows], [other.T, corner // 12]])
    assert np.array_equal(full @ full.T, 20 * np.eye(20, dtype=int))

    # The first four columns of either tail are nonsingular. Thus the
    # first sixteen corner signs determine the auxiliary matrix uniquely.
    left, right = Matrix(other_tail[:, :4].T), Matrix(tail[:, :4])
    denominator = int(left.det() * right.det())
    assert abs(denominator) == 64
    left_inv = np.array(left.adjugate(), dtype=int)
    right_inv = np.array(right.adjugate(), dtype=int)
    grams = 20 * denominator**2 * np.eye(4, dtype=int)
    matches = 0
    for start in range(0, 1 << 16, 4096):
        labels = np.arange(start, start + 4096)[:, None]
        signs = (1 - 2 * ((labels >> np.arange(16)) & 1)).reshape(-1, 4, 4)
        auxiliary = left_inv @ (12 * signs + numerators[:4, :4]) @ right_inv
        ok = np.all(auxiliary @ auxiliary.transpose(0, 2, 1) == grams, axis=(1, 2))
        corners = other_tail.T @ auxiliary[ok] @ tail - denominator * numerators
        matches += np.all(np.abs(corners) == 12 * abs(denominator), axis=(1, 2)).sum()
    assert matches == 2


def test_order_2396_sparse_modulo_seventeen_relation():
    q, a = 1223, 1172
    squares = {x * x % q for x in range(1, q)}
    weights = [8, 1, 3, 10, 10, 1, 7, 2, 12, 12, 1, 9, 6, 4, 4, 7, 12, 9,
               2, 8, 9, 14, 6, 5, 12, 9, 16, 0, 0, 14, 3, 8, 6, 8, 6, 13,
               0, 6, 9, 9, 10, 5, 15, 0, 8, 11, 11, 16, 5, 15, 5, 12, 15]
    assert (q + 1) % 17 == 0 and a % 17 == 16
    assert len(weights) == 53 and sum(weights) % 17 == 1
    for i in range(a, q + 1):
        signs = [1 if j == 0 or (2 - i - j) % q in squares else -1 for j in range(53)]
        assert sum(sign * w for sign, w in zip(signs, weights)) % 17 == 0


def test_prime_paley_support_on_signed_inputs():
    paley = unpack(symmetric_paley(7))
    vectors = np.array(list(product((-1, 0, 1), repeat=8)), dtype=np.int64)
    finite_support = np.count_nonzero(vectors[:, 1:], axis=1)
    finite_outputs = (vectors @ paley.T)[:, 1:]
    combined = finite_support + np.count_nonzero(finite_outputs, axis=1)
    assert np.all(combined[finite_support > 0] >= 4)


@pytest.mark.parametrize("correlated", [False, True])
def test_integer_sphere_finds_exactly_the_sign_row_extensions(correlated):
    small = sylvester(8)
    first = unpack(symmetric_paley(11))
    rows, tail = first[:8], first[8:]
    other = unpack(CORRELATED_ROWS)[:8] if correlated else rows
    if correlated:
        small[6] *= -1

    # u=Dz is even because z and each row of D have twelve signs.
    grid = np.array(list(product(range(-8, 9, 2), repeat=4)))
    sphere = grid[(grid**2).sum(axis=1) == 80]
    words = np.array(list(product((1, -1), repeat=12)))
    counts = []
    for column in other.T:
        target = small @ column
        matches = sphere[np.all((sphere @ tail - rows.T @ target) % 24 == 12, axis=1)]
        extensions = words[np.all(words @ rows.T == -target, axis=1)]
        assert set(map(tuple, matches)) == set(map(tuple, extensions @ tail.T))
        counts.append(len(matches))
    assert counts == ([2] * 12 if correlated else [0] * 11 + [2])
