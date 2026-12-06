"""Physical and integer-margin replay for two prescribed fibres on each axis."""

from itertools import product

import numpy as np


def test_two_row_and_two_column_fibres_from_type_margins():
    # This small native square uses the core of H(4) and J_3 - 2 I_3.
    # The remaining border has order four. Its two type partitions differ.
    eye = np.eye(4, dtype=np.int64)
    conference = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                           [-1, -1, 0, 1], [-1, 1, -1, 0]], dtype=np.int64)
    walsh = np.array([[(-1) ** (i & j).bit_count() for j in range(4)]
                      for i in range(4)], dtype=np.int64)
    labels = np.kron(eye, np.ones((3, 1), dtype=np.int64))
    native = (np.kron(conference, walsh[1:, 1:])
              + np.kron(eye, np.ones((3, 3), dtype=np.int64)
                         - 2 * np.eye(3, dtype=np.int64)))
    leading = eye - conference
    assert np.array_equal(native @ labels, labels @ leading)
    assert np.array_equal(native.T @ labels, labels @ leading.T)
    row_fibres, col_fibres = [0, 1], [1, 3]
    b = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                  [-1, -1, 1, 1], [-1, -1, 1, 1]], dtype=np.int64)
    e = np.array([[-1, 1, -1, 1], [1, 1, 1, 1],
                  [-1, 1, -1, 1], [1, 1, -1, -1]], dtype=np.int64)
    a, c = b[row_fibres], e[col_fibres]
    assert np.array_equal((leading @ leading.T + 3 * b @ b.T)[:, row_fibres],
                          16 * eye[:, row_fibres])
    assert np.array_equal((leading.T @ leading + 3 * e @ e.T)[:, col_fibres],
                          16 * eye[:, col_fibres])
    r = -(leading @ e)[row_fibres].T
    s = -(leading.T @ b)[col_fibres]
    z = c @ r
    assert np.array_equal(z, s @ a.T)
    # Keep denominator 16 throughout the real-corner projection.
    numerator = 4 * r @ a + 4 * c.T @ s - c.T @ z @ a
    assert np.array_equal(numerator @ a.T, 16 * r)
    assert np.array_equal(c @ numerator, 16 * s)

    row_classes = [np.flatnonzero(c[1] == sign) for sign in [1, -1]]
    col_classes = [np.flatnonzero(a[1] == sign) for sign in [1, -1]]
    possible_tiles = np.array(list(product([0, 1], repeat=4))).reshape(-1, 2, 2)
    positions, choices = [], []
    for i, rows in enumerate(row_classes):
        for j, cols in enumerate(col_classes):
            # Signed class sums are (score_0 ± score_1)/2. Each class
            # has two positions, so its plus degree has denominator four.
            row_num = 4 + r[rows, 0] + (-1) ** j * r[rows, 1]
            col_num = 4 + s[0, cols] + (-1) ** i * s[1, cols]
            assert np.all(row_num % 4 == 0) and np.all(col_num % 4 == 0)
            row_degrees, col_degrees = row_num // 4, col_num // 4
            assert row_degrees.sum() == col_degrees.sum()
            allowed = (np.all(possible_tiles.sum(axis=2) == row_degrees, axis=1)
                       & np.all(possible_tiles.sum(axis=1) == col_degrees, axis=1))
            positions.append(np.ix_(rows, cols))
            choices.append(possible_tiles[allowed])

    differences = np.kron(eye, [[1, 0], [-1, 1], [0, -1]])
    contrasts = np.vstack((differences, np.zeros((4, 8), dtype=np.int64)))
    full_identity = np.eye(16, dtype=np.int64)
    count = 0
    for tiles in product(*choices):
        count += 1
        corner = np.empty((4, 4), dtype=np.int64)
        for position, tile in zip(positions, tiles):
            corner[position] = 2 * tile - 1
        assert np.array_equal(corner @ a.T, r)
        assert np.array_equal(c @ corner, s)
        square = np.block([[native, labels @ b], [e.T @ labels.T, corner]])
        assert np.all(np.abs(square) == 1)
        for selected, gram in [(row_fibres, square @ square.T),
                               (col_fibres, square.T @ square)]:
            axes = [3 * fibre + offset for fibre in selected for offset in range(3)]
            assert np.array_equal(gram[axes], 16 * full_identity[axes])
            assert np.array_equal(gram @ contrasts, 16 * contrasts)
            assert not np.array_equal(gram, 16 * full_identity)
    assert count == 8
