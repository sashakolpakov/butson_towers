"""Literal signs for the paired-core theorem, including an even quarter-order."""
import numpy as np
import pytest


def character_table(prime):
    character = np.full(prime, -1, dtype=np.int64)
    character[0] = 0
    character[list({i*i % prime for i in range(1, prime)})] = 1
    labels = np.arange(prime)
    return character[(labels[None, :] - labels[:, None]) % prime]


@pytest.mark.parametrize("outer, sizes, modulus", [
    (7, (23, 7, 7, 7), 16),
    (11, (67, 3, 3, 3, 3, 3), 32),
])
def test_ordinary_and_modular_grams(outer, sizes, modulus):
    # Outer labels are infinity, then 0,1,...,Q-1.
    partners = [0] + [1+(-j) % outer for j in range(outer)]
    group_sizes = [sizes[0], sizes[0]] + [
        sizes[min(j, outer-j)] for j in range(1, outer)
    ]
    offsets = np.cumsum([0] + group_sizes)
    n = int(offsets[-1])
    assert n == 2*sum(sizes)
    assert all(s % modulus == (n-1) % modulus for s in group_sizes)
    conference = np.zeros((outer+1, outer+1), dtype=np.int64)
    conference[0, 1:] = 1
    conference[1:, 0] = -1
    conference[1:, 1:] = character_table(outer)

    sites = np.repeat(np.arange(outer+1), group_sizes)
    matrix = conference[sites[:, None], sites[None, :]]
    columns = np.empty(n, dtype=np.int64)
    for i, size in enumerate(group_sizes):
        interval = slice(offsets[i], offsets[i+1])
        matrix[interval, interval] = character_table(size) - np.eye(size, dtype=np.int64)
        columns[interval] = offsets[partners[i]] + (-np.arange(size)) % size

    signs = np.where(sites == 0, -1, 1)
    symmetric = matrix[:, columns] * signs
    identity = np.eye(n, dtype=np.int64)
    assert np.array_equal(matrix + matrix.T, -2*identity)
    assert np.array_equal(symmetric, symmetric.T)
    assert set(np.unique(symmetric)) == {-1, 1}
    gram = symmetric @ symmetric
    assert np.array_equal(gram, matrix @ matrix.T)
    assert np.array_equal(gram, matrix.T @ matrix)
    assert np.all((gram - n*identity) % modulus == 0)
    for i, size in enumerate(group_sizes):
        first = offsets[i]
        assert gram[first, first+1] == n-size-1
        difference = identity[:, first] - identity[:, first+1]
        assert np.array_equal(gram @ difference, (size+1)*difference)
