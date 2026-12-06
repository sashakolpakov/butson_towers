"""Exact endpoint and matching examples for the entrywise rounding bounds."""

import numpy as np
import pytest
from sympy import Matrix, Rational, eye, ones, sign, simplify, sqrt

from theory.code.theta_determinant_gap import block_pair


@pytest.mark.parametrize("n", [4, 8, 16])
def test_one_error_at_two_over_n(n):
    donor = Matrix([[(-1) ** (i & j).bit_count() for j in range(n)] for i in range(n)])
    kernel = donor[1:, 1:]
    eps = Rational(2, n)
    t = sqrt(1 + eps**2)
    top = Matrix([[-1 + eps]]).row_join(t * ones(1, n - 1))
    bottom = (t * ones(n - 1, 1)).row_join(kernel + eps * ones(n - 1))
    frame = top.col_join(bottom)
    assert frame.is_symmetric()
    assert frame.trace() == 0
    assert (frame**2 - n * eye(n)).applyfunc(simplify).is_zero_matrix
    rounded = frame.applyfunc(sign)
    assert {x - y for x, y in zip(frame, rounded)} == {eps, t - 1}
    assert 1 < t**2 < (1 + eps)**2
    differences = [(i, j) for i in range(n) for j in range(n)
                   if rounded[i, j] != donor[i, j]]
    assert differences == [(0, 0)]
    assert (rounded**2 - n * eye(n)).norm() ** 2 == 8 * (n - 1)


def symmetric_seeds():
    c = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                  [-1, -1, 0, 1], [-1, 1, -1, 0]])
    h2 = np.array([[-1, -1], [-1, 1]])
    j = np.array([[0, 1], [1, 0]])
    identity = np.eye(4, dtype=int)
    a = block_pair(c, identity)
    h = block_pair(np.kron(j, h2), np.kron(np.eye(2, dtype=int), h2))
    order = [2, 3, 4, 5, 6, 7, 0, 1]
    multiplier = [1, 1, -1, -1, 1, 1, -1, -1]
    u, v = a[:, order] * multiplier, h[:, order] * multiplier
    for matrix in (u, v):
        np.testing.assert_array_equal(matrix.T, matrix)
    np.testing.assert_array_equal(u @ v, v @ u)
    return u, v, np.kron(j, identity)


def reflected_conference(prime):
    q = prime + 1
    residues = {x * x % prime for x in range(1, prime)}
    conference = np.zeros((q, q), dtype=int)
    conference[0, 1:] = 1
    conference[1:, 0] = -1
    reflection = np.zeros_like(conference)
    reflection[0, 0] = -1
    for x in range(prime):
        reflection[x + 1, (-x) % prime + 1] = 1
        for y in range(prime):
            if x != y:
                conference[x + 1, y + 1] = 1 if (y - x) % prime in residues else -1
    outer = conference @ reflection
    np.testing.assert_array_equal(outer, outer.T)
    np.testing.assert_array_equal(reflection @ outer, -outer @ reflection)
    return reflection, outer


@pytest.mark.parametrize("prime", [3, 7, 11, 19])
def test_symmetric_matching_polar_and_repair_lower_bound(prime):
    q = prime + 1
    n = 8 * q
    reflection, outer = reflected_conference(prime)
    u, v, inner_matching = symmetric_seeds()
    rounded = np.kron(reflection, u) + np.kron(outer, v)
    matching = np.kron(np.eye(q, dtype=int), inner_matching)
    identity = np.eye(n, dtype=int)
    np.testing.assert_array_equal(abs(rounded), np.ones_like(rounded))
    np.testing.assert_array_equal(rounded.T, rounded)
    defect = rounded @ rounded.T - n * identity
    np.testing.assert_array_equal(defect, 4 * matching)
    np.testing.assert_array_equal(np.count_nonzero(defect, axis=1), np.ones(n, dtype=int))
    assert np.abs(np.triu(defect, 1)).sum() // 2 == n

    # Separate the two radical terms of the exact polar factor. Its
    # coefficients on these disjoint signs are sqrt(n/(n+4)), sqrt(n/(n-4)).
    permuted = rounded @ matching
    plus = (rounded + permuted) // 2
    minus = (rounded - permuted) // 2
    np.testing.assert_array_equal(abs(plus) + abs(minus), np.ones_like(rounded))
    np.testing.assert_array_equal(plus + minus, rounded)
    assert np.count_nonzero(plus) and np.count_nonzero(minus)
    np.testing.assert_array_equal(plus @ minus, np.zeros_like(rounded))
    np.testing.assert_array_equal(2 * (plus @ plus), (n + 4) * (identity + matching))
    np.testing.assert_array_equal(2 * (minus @ minus), (n - 4) * (identity - matching))
    assert plus.trace() == minus.trace() == 0
    repair = np.kron(reflection + outer, v)
    assert np.count_nonzero(repair != rounded) == 4 * n
    np.testing.assert_array_equal(repair @ repair.T, n * identity)


@pytest.mark.parametrize("prime", [3, 7, 11, 19])
def test_balanced_cycle_and_exact_invariant_sign_bank(prime):
    masks = (0x1E, 0x55, 0x87, 0x99, 0x7B, 0x30, 0x12, 0x0C)
    u = np.array([[2 * ((row >> j) & 1) - 1 for j in range(8)] for row in masks])
    v = np.array([[(-1) ** (i & j).bit_count() for j in range(8)] for i in range(8)])
    inner = u @ u - 8 * np.eye(8, dtype=int)
    np.testing.assert_array_equal(u, u.T)
    np.testing.assert_array_equal(u @ v, v @ u)
    kernel_basis = np.eye(4, dtype=int)[[0, 1, 2, 3, 0, 0, 2, 2]]
    kernel_basis[[5, 7]] *= -1
    assert Matrix(inner).rank() == 4
    np.testing.assert_array_equal(inner @ kernel_basis, np.zeros_like(kernel_basis))
    np.testing.assert_array_equal(u @ kernel_basis, v @ kernel_basis)
    assert set((inner @ u).flat) == set((inner @ v).flat) == {-8, 0, 8}
    edges = {(i, j): inner[i, j] for i in range(8) for j in range(i + 1, 8)
             if inner[i, j]}
    assert edges == {(0, 6): 4, (0, 7): 4, (2, 4): -4,
                     (2, 5): -4, (4, 7): -4, (5, 6): 4}

    q = prime + 1
    n = 8 * q
    identity = np.eye(n, dtype=int)
    reflection, outer = reflected_conference(prime)
    c = reflection + outer
    z = np.kron(reflection, u) + np.kron(outer, v)
    inner_panel = np.array([[1, 1, 1, 1, 1, -1, 1, -1],
                            [1, 1, -1, -1, 1, -1, -1, 1]]).T
    bank = np.kron(c, inner_panel)
    w = np.kron(c, [[2, 2], [2, -2]])
    assert z.trace() == w.trace() == 0
    np.testing.assert_array_equal(abs(bank), np.ones_like(bank))
    np.testing.assert_array_equal(bank.T @ bank, n * np.eye(2 * q, dtype=int))
    np.testing.assert_array_equal(w @ w, bank.T @ bank)
    np.testing.assert_array_equal(w, w.T)
    np.testing.assert_array_equal(w % 4, 2 * np.ones_like(w))
    np.testing.assert_array_equal(z @ bank, bank @ w)
    np.testing.assert_array_equal(z @ z - n * identity, np.kron(np.eye(q, dtype=int), inner))

    gauge = bank[:, 0]
    switched = gauge[:, None] * z * gauge
    defect = switched @ switched.T - n * identity
    assert not np.any(defect.sum(axis=1))
    assert not np.any(defect % 4)
    assert set((defect @ switched).flat) == {-8, 0, 8}
    assert np.count_nonzero(np.triu(defect, 1)) == 6 * q
    assert np.max(np.abs(defect).sum(axis=1)) == 8
