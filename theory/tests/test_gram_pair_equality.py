"""Literal equality cases for the count of failed row and column pairs."""

from itertools import combinations

import numpy as np


def walsh(n):
    return np.array([[(-1) ** ((i & j).bit_count()) for j in range(n)]
                     for i in range(n)], dtype=int)


def check_compressed_repair(group_size, original, replacement):
    m = len(original)
    d = group_size
    n = m * d * d
    background = np.kron(walsh(d * d), replacement)
    rows = [i * m + j for i in range(d) for j in range(m)]
    cols = [i * m + j for i in range(0, d * d, d) for j in range(m)]
    # The two Walsh subgroups annihilate each other, giving a constant
    # block for every pair of compressed coordinates.
    active = np.ix_(rows, cols)
    np.testing.assert_array_equal(background[active], np.tile(replacement, (d, d)))
    x = background.copy()
    x[active] = np.tile(original, (d, d))
    for gram in (x @ x.T, x.T @ x):
        defect = gram - n * np.eye(n, dtype=int)
        assert set(abs(defect).flat) == {0, 8}
        assert np.count_nonzero(defect) == n
        assert (defect ** 2).sum() == 64 * n
        degrees = np.count_nonzero(defect, axis=0)
        assert set(degrees) == {0, d}
        assert np.count_nonzero(degrees) == n // d
    x[active] = np.tile(replacement, (d, d))
    np.testing.assert_array_equal(x @ x.T, n * np.eye(n, dtype=int))


def test_two_by_two_block_repair():
    c = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                  [-1, -1, 0, 1], [-1, 1, -1, 0]])
    unit = np.eye(4, dtype=int)
    t = np.block([[c + unit, c - unit], [c - unit, c + unit]])
    check_compressed_repair(2, t, walsh(8))


def test_four_by_four_singular_exception():
    check_compressed_repair(4, np.ones((2, 2), dtype=int), walsh(2))


def test_regular_design_energy():
    residues = {i * i % 11 for i in range(1, 11)}
    paley = np.ones((12, 12), dtype=int)
    paley[1:, 1:] = [[1 if (i - j) % 11 in residues else -1
                      for j in range(11)] for i in range(11)]
    for h, expected in ((walsh(8), 8), (paley, 16)):
        n = len(h)
        unit = np.eye(n, dtype=int)
        np.testing.assert_array_equal(h @ h.T, n * unit)
        pattern = np.array([[1, -1], [-1, 1]])
        checker = next(np.ix_(rows, cols)
                       for rows in combinations(range(1, n), 2)
                       for cols in combinations(range(1, n), 2)
                       if np.array_equal(h[np.ix_(rows, cols)], pattern))
        x = h.copy()
        x[checker] *= -1
        g = (1 + x[1:, 1:]) // 2
        np.testing.assert_array_equal(g.sum(axis=0), np.full(n - 1, n // 2 - 1))
        np.testing.assert_array_equal(g.sum(axis=1), np.full(n - 1, n // 2 - 1))
        core_defect = g @ g.T - n // 4 * np.eye(n - 1, dtype=int) - (n // 4 - 1)
        assert (core_defect ** 2).sum() == expected
        assert ((x @ x.T - n * unit) ** 2).sum() == 16 * expected
