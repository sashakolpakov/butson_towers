from collections import Counter
from itertools import product
from math import isqrt

import numpy as np
import pytest

from search.code.ambient_field_candidates import _four_squares
from theory.code.dyadic_modular_orders import symmetric_paley
from theory.tests.test_odd_denominator_frames import left_matrix


def literal_paley(p):
    return np.array([[2*((r >> j) & 1)-1 for j in range(p+1)]
                     for r in symmetric_paley(p)], dtype=np.int64)


@pytest.mark.parametrize("p", [3, 7, 11, 23, 31])
def test_paley_principal_corner_has_balanced_diagonal_and_exact_square(p):
    corner = literal_paley(p)
    assert np.array_equal(corner, corner.T)
    assert np.array_equal(corner @ corner, (p+1)*np.eye(p+1, dtype=np.int64))
    assert corner.trace() == 0
    assert corner[0, 0] == 1 and corner[1, 1] == -1
    assert np.array_equal(corner[1:, 1:].diagonal()[1:], [
        1 if pow(-2*x % p, (p-1)//2, p) == 1 else -1 for x in range(1, p)
    ])


def walsh_entry(v, w):
    return 1-2*((v & w).bit_count() % 2)


@pytest.mark.parametrize("target", [
    literal_paley(3),
    np.array([[-1, -1, 1, -1], [-1, -1, 1, 1],
              [1, 1, -1, -1], [-1, 1, -1, 1]], dtype=np.int64),
])
def test_greedy_principal_placement_splits_every_class(target):
    size, d = 1024, len(target)
    labels = list(range(size))
    span = {0, size-1}
    cells = [[v for v in labels if walsh_entry(v, v) == a] for a in (-1, 1)]
    chosen = []
    for j in range(d):
        next_v = next(v for v in labels
                      if v not in span and walsh_entry(v, v) == target[j, j]
                      and all(walsh_entry(v, w) == target[j, k] for k, w in enumerate(chosen)))
        chosen.append(next_v)
        span |= {v ^ next_v for v in span}
        cells = [[v for v in cell if walsh_entry(next_v, v) == a]
                 for cell in cells for a in (-1, 1)]
        assert all(len(cell) == size//len(cells) for cell in cells)
    assert np.array_equal([[walsh_entry(v, w) for w in chosen] for v in chosen], target)
    retained = [v for v in labels if v not in chosen]
    panel = np.array([[walsh_entry(v, w) for w in chosen] for v in retained])
    orient = panel[:, :1]
    diagonals = [walsh_entry(v, v) for v in retained]
    for signatures, centers in ((panel, size//2**(d+1)), (panel*orient, size//2**d)):
        counts = Counter((tuple(row), a) for row, a in zip(signatures, diagonals))
        assert len(counts) == size//centers
        assert all(centers-d <= num <= centers for num in counts.values())

    # Check the sharper crop formulas exactly when the requested corner is Hadamard.
    if np.array_equal(target @ target, d*np.eye(d)):
        assert np.array_equal(panel.T @ panel, (size-d)*np.eye(d))
        crop_rows = np.array([[walsh_entry(v, w) for w in retained] for v in retained[:35]])
        assert np.array_equal(crop_rows @ panel, -panel[:35] @ target)
        assert np.array_equal(crop_rows @ crop_rows.T,
                              size*np.eye(35)-panel[:35] @ panel[:35].T)
        assert sum(diagonals) == 0


def repeated_coordinates(m):
    for b in range(isqrt(2*m)//2+1):
        for odd in range(1, isqrt(2*m-4*b*b)+1, 2):
            leftover = 2*m-4*b*b-odd*odd
            other = isqrt(leftover)
            if other % 2 and other*other == leftover:
                return (odd+other)//2, b, b, (odd-other)//2
    raise AssertionError(f"missing three squares at {2*m}")


@pytest.mark.parametrize("m", [1, 7, 31, 47, 2, 14, 28, 56])
def test_symmetric_action_and_all_weighted_parity_residues(m):
    if m % 2:
        perm = np.array([[1, 0, 0, 0], [0, 0, -1, 0],
                         [0, -1, 0, 0], [0, 0, 0, -1]], dtype=np.int64)
        block = 2*left_matrix(repeated_coordinates(m)) @ perm
        copies = 3
    else:
        left = 2*left_matrix(_four_squares(m))
        zeros = np.zeros_like(left)
        block = np.block([[zeros, left], [left.T, zeros]])
        copies = 2
    action = np.kron(np.eye(copies, dtype=np.int64), block)
    assert np.all(action % 2 == 0)
    assert action.trace() == 0
    assert np.array_equal(action, action.T)
    assert np.array_equal(action @ action, 4*m*np.eye(len(action)))
    for v in product((-1, 1), repeat=len(block)):
        assert np.all(block @ np.array(v) % 4 == 2*m % 4)
