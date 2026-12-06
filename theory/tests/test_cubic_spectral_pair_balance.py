"""Literal amicable cubic square with unequal Hadamard border banks."""

import numpy as np
from flint import nmod_mat


def walsh(size):
    return np.array([[(-1)**((i & j).bit_count()) for j in range(size)]
                     for i in range(size)], dtype=np.int64)


def paley_skew(prime):
    residues = {i*i % prime for i in range(1, prime)}
    matrix = np.zeros((prime+1, prime+1), dtype=np.int64)
    matrix[0, 1:], matrix[1:, 0] = 1, -1
    for i in range(prime):
        for j in range(prime):
            if i != j:
                matrix[i+1, j+1] = 1 if (j-i) % prime in residues else -1
    return matrix


def test_native_cross_pairs_and_unequal_bank_singular_directions():
    m, v, size, t = 8, 4, 8, 4
    g, fibers = m*size, t-1
    conference = paley_skew(7)
    p0 = np.eye(2, dtype=int)
    q0 = np.array([[0, 1], [-1, 0]], dtype=int)
    m0 = p0 + q0
    hv = np.array([[(-1)**(int(i ^ j == 3)) for j in range(v)] for i in range(v)])
    assert np.array_equal(hv @ hv.T, v * np.eye(v, dtype=int))
    assert np.all(hv.sum(axis=1) == 2)
    hk = np.kron(walsh(2), hv)
    p, q = np.kron(p0, np.eye(v, dtype=int)), np.kron(q0, np.eye(v, dtype=int))
    grouped = np.kron(m0, np.ones((v, v), dtype=int))
    complement = grouped - p - q
    assert np.array_equal(abs(complement), (p == 0) & (q == 0))
    for matrix in (p, q, complement):
        assert np.array_equal(matrix @ hk.T, hk @ matrix.T)
        assert np.array_equal(matrix.T @ hk, hk.T @ matrix)

    identity = np.eye(m, dtype=int)
    core = walsh(t)[1:, 1:]
    ones = np.ones_like(core)
    u = np.kron(conference, hk) + np.kron(identity, p)
    native = (np.kron(u, core)
              + np.kron(np.kron(identity, q), ones-2*np.eye(fibers, dtype=int))
              + np.kron(np.kron(identity, complement), ones))
    donors = [walsh(8), walsh(8)] + [np.eye(12, dtype=int) + paley_skew(11)]*2
    words = walsh(size)[:, [1, 2, 3, 5]]
    border = np.hstack([np.kron(h[:m], words[:, j, None])
                        for j, h in enumerate(donors)])
    ell = border.shape[1]
    expected = sum(len(h)*np.outer(words[:, j], words[:, j]) for j, h in enumerate(donors))
    assert np.array_equal(border @ border.T, np.kron(identity, expected))
    ideal = np.kron(identity, grouped)
    assert np.all(ideal @ border == 0)
    assert np.all(ideal.T @ border == 0)
    small_count = g + ell - g//v - 2*m*len(donors)
    reduced = np.block([[fibers*ideal, border],
                        [fibers*border.T, np.zeros((ell, ell), dtype=int)]])
    assert g + ell - nmod_mat(reduced.tolist(), 1009).rank() == small_count == 24

    right = np.repeat(border, fibers, axis=0)
    corner = walsh(64)[:ell, :ell].copy()
    square = np.block([[native, right], [right.T, corner]])
    order = square.shape[0]
    assert order == t*((m-1)*size+1)+4
    assert np.all(abs(square) == 1)
    assert nmod_mat(square.tolist(), 1009).rank() == order
    contrasts = np.kron(np.eye(g, dtype=int), [[1, 0], [-1, 1], [0, -1]])
    contrasts = np.vstack([contrasts, np.zeros((ell, contrasts.shape[1]), dtype=int)])
    macros = np.repeat(np.arange(m), fibers*size)
    for gram in (square @ square.T, square.T @ square):
        assert np.array_equal(gram @ contrasts, order * contrasts)
        assert np.all(gram[:len(macros), :len(macros)][macros[:, None] != macros] == 0)
