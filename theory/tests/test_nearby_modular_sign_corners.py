from itertools import product
from math import gcd, lcm

import numpy as np
import pytest
from sympy import Matrix

from theory.code.dyadic_modular_orders import symmetric_paley


def menon_block():
    plane = tuple(product(range(3), repeat=2))
    labels = tuple(product(range(4), plane))

    def belongs(label, x, y):
        if label == 3:
            return x != 0  # Complement of the vertical line.
        return (y - label * x) % 3 == 0

    return np.array([
        [2 * belongs(a ^ b, (x - z) % 3, (y - w) % 3) - 1
         for b, (z, w) in labels]
        for a, (x, y) in labels
    ], dtype=np.int64)


def tournament_block(w, q):
    def adjacency(p):
        residues = {i * i % p for i in range(1, p)}
        return np.array([[(j-i) % p in residues for j in range(p)]
                         for i in range(p)], dtype=np.int64)

    ones = np.ones((w, w), dtype=np.int64)
    design = (np.kron(adjacency(q), ones) +
              np.kron(np.eye(q, dtype=np.int64),
                      adjacency(w) + np.eye(w, dtype=np.int64)))
    return 2 * design - 1


def fibre(residue):
    if residue == 0:
        return np.ones((8, 8), dtype=np.int64)
    if residue == 1:
        return menon_block()
    if residue == 2:
        return np.array([[2 * ((x & y).bit_count() % 2) - 1
                          for y in range(1, 16)] for x in range(1, 16)],
                        dtype=np.int64)
    if residue == 4:
        return 2 * np.eye(8, dtype=np.int64) - 1
    w, q = {3: (23, 11), 5: (11, 23), 6: (47, 3)}[residue]
    return tournament_block(w, q)


def ordinary_donor(residue):
    if residue == 1:
        hadamard = np.array([[1 if (i & j).bit_count() % 2 == 0 else -1
                              for j in range(64)] for i in range(64)],
                            dtype=np.int64)
    else:
        prime = {0: 83, 2: 43, 3: 23, 4: 31, 5: 11, 6: 19}[residue]
        packed = symmetric_paley(prime)
        hadamard = np.array([[2 * ((row >> j) & 1) - 1
                              for j in range(prime + 1)] for row in packed],
                            dtype=np.int64)
    # Different sign changes on the two axes include negative diagonal sites.
    hadamard[1::2, :] *= -1
    hadamard[:, ::3] *= -1
    return hadamard


@pytest.mark.parametrize("residue", range(7))
def test_all_fibres_two_grams_and_singular_subspace(residue):
    block = fibre(residue)
    s = len(block)
    assert set(np.unique(block)) <= {-1, 1}
    assert s % 7 == 1 and 4 % gcd(256, s - 1) == 0
    expected = residue * np.eye(s, dtype=np.int64) + 1 - residue
    for axis in (block, block.T):
        assert np.all((axis.sum(axis=1) - 1) % 7 == 0)
        assert np.all((axis @ axis.T - expected) % 7 == 0)

    donor = ordinary_donor(residue)
    h = len(donor)
    assert np.array_equal(donor @ donor.T, h * np.eye(h, dtype=np.int64))
    # This many distinct sites give an admissible target at every residue.
    u = 4 // gcd(4, s - 1)
    labels = np.repeat(np.arange(h), [s] * u + [1] * (h - u))
    expanded = donor[np.ix_(labels, labels)].copy()
    for i in range(u):
        part = slice(i * s, (i + 1) * s)
        expanded[part, part] = donor[i, i] * block

    n = len(expanded)
    assert n % 4 == 0 and n % 7 == residue
    for axis in (expanded, expanded.T):
        gram = axis @ axis.T
        assert np.all((gram - n * np.eye(n, dtype=np.int64)) % 7 == 0)
        assert gram[0, 1] >= n - 2 * s

    # Take exact basis vectors on the unexpanded rows, perpendicular to the
    # donor columns at all expanded sites. Check their eigenvalue literally.
    nullspace = Matrix(donor[u:, :u].T).nullspace()
    assert len(nullspace) >= h - 2 * u > 0
    vectors = np.zeros((n, len(nullspace)), dtype=np.int64)
    for column, vector in enumerate(nullspace):
        denominator = lcm(*(int(value.q) for value in vector))
        vectors[u*s:, column] = [int(value * denominator) for value in vector]
    assert np.array_equal(expanded @ (expanded.T @ vectors), h * vectors)
