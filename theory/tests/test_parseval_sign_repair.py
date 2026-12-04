import numpy as np
import pytest
from sympy import Matrix, Quaternion, Rational

from theory.code.parseval_sign_repair import repair_sign_matrix
from theory.code.theta_linear_multiplier import _prime_starter


def sylvester(n):
    return np.array([[1 - 2*((i & j).bit_count() % 2) for j in range(n)] for i in range(n)])


def turyn_switch(q, count):
    rows = _prime_starter(q)
    r = rows.shape[1]
    blocks = [np.asarray(Quaternion(*col).product_matrix_right, dtype=int) for col in rows.T]
    original = np.block([[blocks[(j-i) % r] for j in range(r)] for i in range(r)])
    changed = original.copy()
    for first in range(0, 3*count, 3):
        for i in range(first, first + 3):
            for j in range(first, first + 3):
                if i != j:
                    changed[4*i:4*i+2, 4*j+2:4*j+4] *= -1
    return original, changed


@pytest.mark.parametrize('anchor', [False, True])
def test_identify_unknown_rows_and_repair_general_corruption(anchor):
    h = sylvester(32)
    x = h.copy()
    x[2, [1, 5, 12]] *= -1
    x[9, [3, 5]] *= -1
    x[17, [0, 13, 19]] *= -1
    before = x.copy()
    assert np.array_equal(repair_sign_matrix(x, anchor_certificate=anchor), h)
    assert np.array_equal(x, before)
    assert np.array_equal(repair_sign_matrix(x.T, anchor_certificate=anchor), h.T)


def test_switch_determinant_and_both_source_congruences():
    h, x = turyn_switch(5, 1)
    n = len(h)
    assert np.count_nonzero(x != h) == 24
    assert np.array_equal(h @ h.T, n * np.eye(n, dtype=int))
    assert np.all((x @ x.T - n*np.eye(n, dtype=int)) % 8 == 0)
    assert np.all((x.T @ x - n*np.eye(n, dtype=int)) % 8 == 0)
    ratio = (1 - Rational(32, n) + Rational(320, n*n)) * (1 - Rational(8, n) + Rational(32, n*n))**2
    assert abs(Matrix(x).det()) == 512000 == ratio * abs(Matrix(h).det())


@pytest.mark.parametrize('q,count', [(29, 1), (53, 2)])
def test_repair_disjoint_source_switches(q, count):
    h, x = turyn_switch(q, count)
    n = len(h)
    assert n > 48*count
    assert np.count_nonzero(x != h) == 24*count
    assert np.all((x @ x.T - n*np.eye(n, dtype=int)) % 8 == 0)
    assert np.all((x.T @ x - n*np.eye(n, dtype=int)) % 8 == 0)
    for anchor in (False, True):
        assert np.array_equal(repair_sign_matrix(x, anchor_certificate=anchor), h)


def test_inconclusive_and_invalid_inputs():
    h = sylvester(8)
    assert np.array_equal(repair_sign_matrix(h), h)
    assert repair_sign_matrix(h) is not h
    for anchor in (False, True):
        assert repair_sign_matrix(np.ones((8, 8), dtype=int), anchor_certificate=anchor) is None
        x = h.copy()
        x[0] = x[1]
        assert repair_sign_matrix(x, anchor_certificate=anchor) is None
    for x in ([], [[1, 1]], [[2]], [[True]], [[1.0]], np.array([[np.nan]])):
        with pytest.raises(ValueError):
            repair_sign_matrix(x)
