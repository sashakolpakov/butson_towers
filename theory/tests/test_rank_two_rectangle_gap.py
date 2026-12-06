"""Exact finite controls for the rank-two pair gap and its local estimate."""

from collections import Counter
from itertools import product

import numpy as np
import pytest
from sympy import Matrix


def parts(defect):
    active = np.flatnonzero(np.any(defect, axis=1))
    right = np.flatnonzero(defect[active[0]])
    left = np.setdiff1d(active, right)
    assert np.all(defect[np.ix_(left, right)] != 0)
    assert not np.any(defect[np.ix_(left, left)])
    assert not np.any(defect[np.ix_(right, right)])
    return left, right


def test_all_dephased_order_four_inputs():
    n = 4
    target = n * np.eye(n, dtype=int)
    counts = Counter()
    for tail in product((-1, 1), repeat=9):
        y = np.ones((n, n), dtype=int)
        y[1:, 1:] = np.reshape(tail, (3, 3))
        row_defect = y @ y.T - target
        if Matrix(row_defect).rank() != 2:
            continue
        rows = parts(row_defect)
        cols = parts(y.T @ y - target)
        area = sum(map(len, rows)) * sum(map(len, cols))
        successes = 0
        for row_part in rows:
            for col_part in cols:
                changed = y.copy()
                changed[np.ix_(row_part, col_part)] *= -1
                if np.array_equal(changed @ changed.T, target):
                    np.testing.assert_array_equal(changed.T @ changed, target)
                    successes += 1
        counts[area, successes] += 1
    assert counts == {(8, 4): 72, (16, 4): 96}


def test_unequal_rectangles_against_literal_grams():
    n = 16
    y = np.array([[1 - 2 * ((i & j).bit_count() % 2) for j in range(n)]
                  for i in range(n)])
    y[np.ix_([0, 1], [0, 2, 4])] *= -1
    target = n * np.eye(n, dtype=int)
    row_gram = y @ y.T - target
    col_gram = y.T @ y - target
    assert Matrix(row_gram).rank() == Matrix(col_gram).rank() == 2
    row_parts, col_parts = parts(row_gram), parts(col_gram)
    assert tuple(map(len, row_parts)) == (2, 14)
    assert tuple(map(len, col_parts)) == (3, 5)

    losses = []
    for rows in row_parts:
        for cols in col_parts:
            a = y[np.ix_(rows, cols)]
            neighbor = np.flatnonzero(col_gram[cols[0]])[0]
            b = col_gram[cols, neighbor]
            ab = a @ b
            square, remainder = divmod(int(ab @ ab), int(b @ b))
            assert remainder == 0
            np.testing.assert_array_equal(a.T @ ab, square * b)
            loss = a.size - square
            losses.append(loss)
            if loss == 0:
                changed = y.copy()
                changed[np.ix_(rows, cols)] *= -1
                np.testing.assert_array_equal(changed @ changed.T, target)
                np.testing.assert_array_equal(changed.T @ changed, target)
    assert losses == [0, 0, 32, 64]
    assert sum(losses) == 16 * 8 - 2 * n


def test_count_above_n_and_small_kernels():
    n = 16
    y = np.array([[1 - 2 * ((i & j).bit_count() % 2) for j in range(n)]
                  for i in range(n)])
    y[np.ix_([0, 1], [0, 2, 4, 6])] *= -1
    target = n * np.eye(n, dtype=int)
    row_parts = parts(y @ y.T - target)
    col_parts = parts(y.T @ y - target)
    assert tuple(map(len, row_parts)) == (2, 2)
    assert tuple(map(len, col_parts)) == (4, 4)
    assert sum(np.count_nonzero(np.triu(g, 1)) for g in (y @ y.T, y.T @ y)) == 20
    rows = np.concatenate(row_parts)
    cols = np.concatenate(col_parts)
    clean_rows = np.setdiff1d(np.arange(n), rows)
    clean_cols = np.setdiff1d(np.arange(n), cols)
    assert len(rows) - Matrix(y[np.ix_(rows, clean_cols)]).rank() == 2
    assert len(cols) - Matrix(y[np.ix_(clean_rows, cols)]).rank() == 2
    for row_part in row_parts:
        for col_part in col_parts:
            changed = y.copy()
            changed[np.ix_(row_part, col_part)] *= -1
            np.testing.assert_array_equal(changed @ changed.T, target)
            np.testing.assert_array_equal(changed.T @ changed, target)


@pytest.mark.parametrize("height", [5, 6, 7, 8])
def test_sharp_local_nonconstant_vector_on_odd_and_even_parts(height):
    # Four rows each contain a single negative sign. Other rows are positive.
    width = 4
    block = np.ones((height, width), dtype=int)
    block[-4:] -= 2 * np.eye(width, dtype=int)
    left = np.array([2] * (height - 4) + [1] * 4)
    right = np.ones(width, dtype=int)
    np.testing.assert_array_equal(block @ right, 2 * left)
    np.testing.assert_array_equal(block.T @ left, 2 * (height - 3) * right)
    assert block.size - 4 * (height - 3) == 3 * width

    # Sign restrictions really span the full perpendicular hyperplane.
    clean = np.array([v for v in product((-1, 1), repeat=height) if v @ left == 0])
    assert Matrix(clean).rank() == height - 1
