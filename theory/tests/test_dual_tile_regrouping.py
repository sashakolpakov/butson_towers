"""Exact block duals before regrouping, after regrouping and after the border."""

import numpy as np
import pytest

from search.code.dyadic_partial_lift import sylvester
from theory.tests.test_dyadic_miyamoto_lift import borders, check_hadamard


def walsh_sign(x, y):
    return (-1) ** (x & y).bit_count()


def enlarged_basis(r, base):
    outer = np.array([[walsh_sign(v, y) * walsh_sign(y ^ u, z)
                       for y in range(r) for z in range(r)]
                      for u in range(r) for v in range(r)], dtype=np.int64)
    return np.kron(outer, base)


def encode(a, d, r):
    """Select old d-tiles using the gauge indices, without matrix products."""
    rows, cols = a.shape
    assert rows % (r*d) == cols % (r*d) == 0
    encoded = np.empty((r*rows, r*cols), dtype=np.int64)
    for row, col in np.ndindex(r*rows//d, r*cols//d):
        i, uv = divmod(row, r*r)
        j, yz = divmod(col, r*r)
        u, v = divmod(uv, r)
        y, z = divmod(yz, r)
        old_row = (i*r + (z ^ u))*d
        old_col = (j*r + y)*d
        tile = a[old_row:old_row+d, old_col:old_col+d]
        encoded[row*d:(row+1)*d, col*d:(col+1)*d] = walsh_sign(v, z ^ u)*tile
    return encoded


def exact_dual(a, base):
    """Use the two literal block diagonal matrices, including for rectangular a."""
    d = len(base)
    left = np.kron(np.eye(a.shape[1]//d, dtype=np.int64), base)
    right = np.kron(np.eye(a.shape[0]//d, dtype=np.int64), base)
    numerator = left @ a.T @ right
    assert np.all(numerator % d == 0)
    return numerator//d


def base_four():
    return sylvester(4)[[1, 2, 0, 3]]


@pytest.mark.parametrize("r", [2, 4])
def test_rectangular_array_with_mixed_tile_ranks(r):
    base = base_four()
    d = len(base)
    assert not np.array_equal(base, base.T)
    # Bent sign vectors have a flat Walsh transform; their outer products
    # need not be Hadamard tiles, but they and their duals are sign tiles.
    bent = np.array([1, 1, 1, -1])
    rank_one = np.outer(bent[[1, 2, 0, 3]], np.roll(bent, 1))
    assert np.all(abs(exact_dual(rank_one, base)) == 1)
    choices = [rank_one, np.roll(base, 1, axis=0), -rank_one, -base]
    matrix = np.block([[choices[(i*i + 3*j + i*j) % len(choices)]
                        for j in range(3*r)] for i in range(2*r)])
    old_dual = exact_dual(matrix, base)
    assert np.all(abs(old_dual) == 1)
    assert not np.array_equal(old_dual, matrix.T)

    encoded = encode(matrix, d, r)
    basis = enlarged_basis(r, base)
    assert len(basis) == r*r*d
    check_hadamard(basis)
    assert np.all(abs(encoded) == 1)
    actual = exact_dual(encoded, basis)
    assert np.array_equal(actual, encode(old_dual, d, r))
    assert np.array_equal(exact_dual(actual, basis), encoded)


def test_full_border_remains_dual_flat_and_can_be_regrouped():
    r, q = 2, 3
    base = base_four()
    d = len(base)
    outer = sylvester(r*(q-1))
    # Independent row permutations in each outer row and Walsh translations
    # in each outer column preserve the donor Gram and vary its tile duals.
    donor = np.block([[outer[i, j] * np.roll(base, i+1, axis=0)[:, np.arange(d) ^ j]
                       for j in range(len(outer))] for i in range(len(outer))])
    check_hadamard(donor)
    assert not np.array_equal(exact_dual(donor, base), donor.T)
    basis = enlarged_basis(r, base)
    k = encode(donor, d, r)
    expected_dual = encode(exact_dual(donor, base), d, r)
    assert np.array_equal(exact_dual(k, basis), expected_dual)
    check_hadamard(expected_dual)
    output = borders(q, basis, k)
    assert len(output) == 4*q*r*r*d == 192
    check_hadamard(output)

    output_dual = exact_dual(output, basis)
    check_hadamard(output_dual)
    second_basis = enlarged_basis(r, basis)
    second = encode(output, len(basis), r)
    assert np.array_equal(exact_dual(second, second_basis),
                          encode(output_dual, len(basis), r))
    check_hadamard(second)
