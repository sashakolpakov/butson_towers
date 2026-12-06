"""Exact graph and four-sign residue checks for the quaternion bank."""

from itertools import product

import numpy as np
import sympy as sp


def incidence(components, rows, *, stars):
    cols = sum(components)
    w = np.zeros((rows, cols), dtype=np.int64)
    vertex = edge = 0
    independent_rows = []
    for length in components:
        if stars:
            for j in range(length):
                w[[vertex, vertex + j + 1], edge + j] = 1
            independent_rows.extend(range(vertex + 1, vertex + length + 1))
            vertex += length + 1
        elif length == 1:
            w[vertex:vertex + 2, edge] = 1
            independent_rows.append(vertex)
            vertex += 2
        else:
            for j in range(length):
                w[[vertex + j, vertex + (j + 1) % length], edge + j] = 1
            # Two identical tags leave the Gram unchanged in characteristic
            # two. One tag and all but one cycle vertex give a unit minor.
            w[vertex + length:vertex + length + 2, edge] = 1
            independent_rows.append(vertex + length)
            independent_rows.extend(range(vertex + 1, vertex + length))
            vertex += length + 2
        edge += length
    assert not np.any(w[-1])
    assert set(w.sum(axis=0)) <= {2, 4}
    assert abs(sp.Matrix(w[independent_rows]).det()) == 1
    return w


def residue_gram(w):
    # F4 in polynomial coordinates little-endian: 2 denotes x,
    # 3 denotes x+1, and x squared is x+1. Field addition is xor.
    mul = np.array([[0, 0, 0, 0], [0, 1, 2, 3],
                    [0, 2, 3, 1], [0, 3, 1, 2]])
    conj = np.array([0, 1, 3, 2])
    u = 2 ^ w
    gram = np.bitwise_xor.reduce(mul[conj[u][:, :, None], u[:, None, :]], axis=0)
    assert np.array_equal(gram, (w.T @ w) % 2)
    return gram


def check_physical_parity(w, gram, expected):
    # Actual right multiplication by 1+i+j+k. Flip its real coefficient
    # on the graph, and change the overall signs of a selection of blocks.
    plus = np.array([[1, 1, 1, 1], [-1, 1, -1, 1],
                     [-1, 1, 1, -1], [-1, -1, 1, 1]], dtype=np.int64)
    r, h = w.shape
    block_signs = 1 - 2 * (np.indices(w.shape).sum(axis=0) % 3 == 0)
    bank = np.kron(block_signs, plus) - 2 * np.kron(block_signs * w,
                                                    np.eye(4, dtype=np.int64))
    assert bank.shape == (4 * r, 4 * h)
    assert np.all(np.abs(bank) == 1)
    numerator = bank.T @ bank
    assert np.all(numerator % 4 == 0)
    a = numerator // 4
    assert np.array_equal(a.sum(axis=1) % 2, np.repeat(gram.sum(axis=1) % 2, 4))
    ones = np.ones_like(a)
    assert np.array_equal((ones @ a) % 2, (a @ ones) % 2)
    assert np.all(a.sum(axis=1) % 2 == expected)


def test_tagged_dyadic_cycles_have_nilpotent_gram_and_even_physical_row_sums():
    sizes = [8, 4, 2, 1]
    w = incidence(sizes, 24, stars=False)
    assert set(w.sum(axis=0)) == {2, 4}
    gram = residue_gram(w)
    offset = 0
    for size in sizes:
        shift = np.roll(np.eye(size, dtype=np.int64), 1, axis=1)
        assert np.array_equal(gram[offset:offset + size, offset:offset + size],
                              (shift + shift.T) % 2)
        offset += size
    assert np.any(np.linalg.matrix_power(gram, 3) % 2)
    assert not np.any(np.linalg.matrix_power(gram, 4) % 2)
    check_physical_parity(w, gram, 0)


def test_even_width_star_gram_is_unipotent_of_index_two():
    sizes = [6, 8, 4]
    w = incidence(sizes, 22, stars=True)
    gram = residue_gram(w)
    residual = gram ^ np.eye(sum(sizes), dtype=np.int64)
    offset = 0
    for size in sizes:
        assert np.all(residual[offset:offset + size, offset:offset + size] == 1)
        offset += size
    assert not np.any((residual @ residual) % 2)
    check_physical_parity(w, gram, 1)


def test_each_four_sign_parity_class_is_antipodal_and_spans_at_every_odd_prime():
    for parity in [0, 1]:
        words = {w for w in product([1, -1], repeat=4)
                 if w.count(-1) % 2 == parity}
        basis = sorted(w for w in words if w[0] == 1)
        assert words == set(basis) | {tuple(-x for x in w) for w in basis}
        matrix = sp.Matrix(basis)
        assert matrix * matrix.T == 4 * sp.eye(4)
        assert abs(matrix.det()) == 16
