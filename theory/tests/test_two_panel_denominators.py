"""Exact tests of the two-panel denominator criterion and its local obstructions."""

import numpy as np
import pytest
from sympy import Matrix, ZZ, eye, ones
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form

from search.code.dyadic_partial_lift import sylvester
from theory.code.dyadic_modular_orders import symmetric_paley_ii


def panel_matrix(panel):
    return np.vstack([panel[0], (panel[1:]-panel[0])//2])


def row_lattice(matrix):
    rows = np.unique(matrix, axis=0)
    return hermite_normal_form(Matrix(rows).T).T


def check_unique_recovery(hadamard, missing):
    kept = sorted(set(range(len(hadamard)))-set(missing))
    b = Matrix(hadamard[np.ix_(kept, missing)])
    a = Matrix(hadamard[np.ix_(kept, kept)])
    f = Matrix(hadamard[np.ix_(missing, kept)])
    basis_rows = list(b.T.rref()[1])
    recovered = -b[basis_rows, :].inv() * a[basis_rows, :] * f.T
    assert recovered.T == Matrix(hadamard[np.ix_(missing, missing)])


def test_growing_walsh_corner_with_no_single_coordinate_to_start():
    c = 10
    hadamard = sylvester(512)
    missing = [0, *(1 << j for j in range(c-2)), (1 << (c-2))-1]
    kept = sorted(set(range(len(hadamard)))-set(missing))
    panel = hadamard[np.ix_(kept, missing)]
    assert np.array_equal(panel, hadamard[np.ix_(missing, kept)].T)
    lattice = row_lattice(panel_matrix(panel))
    assert abs(lattice.det()) == 2
    assert (lattice*ones(c, 1)) % 2 == Matrix.zeros(c, 1)
    assert c % 4 == 2
    # The full-support binary word spans the kernel. No doubled coordinate
    # is in the lattice of the original sign rows on either axis.
    original = row_lattice(panel)
    for j in range(c):
        assert any(not x.is_Integer for x in original.T.inv()*(2*eye(c)[:, j]))
    check_unique_recovery(hadamard, missing)


def test_fourteen_by_fourteen_corner_with_a_shared_odd_prime():
    bits = symmetric_paley_ii(13)
    hadamard = np.array([[2*((row >> j) & 1)-1 for j in range(28)] for row in bits])
    assert np.array_equal(hadamard, hadamard.T)
    assert np.array_equal(hadamard @ hadamard.T, 28*np.eye(28, dtype=int))
    missing = [1, 5, 6, 7, 9, 10, 13, 14, 16, 17, 18, 21, 22, 26]
    kept = sorted(set(range(28))-set(missing))
    panel = Matrix(panel_matrix(hadamard[np.ix_(kept, missing)]))
    assert abs(panel.det()) == 3
    generator = Matrix([2, 2, 0, 0, 0, 0, 0, 1, 2, 1, 2, 1, 0, 1])
    assert (panel*generator) % 3 == Matrix.zeros(14, 1)
    assert generator.dot(generator) % 3 == 2
    check_unique_recovery(hadamard, missing)


def test_corank_one_has_two_sign_completions():
    h = sylvester(16)
    rows = list(range(1, 16, 2))
    cols = [0, 1, 2, 4]
    kept = sorted(set(range(16))-set(rows))
    m = Matrix(panel_matrix(h[np.ix_(kept, cols)]))
    assert m.nullspace() == [Matrix([-1, 1, 0, 0])]
    d = smith_normal_form(m, domain=ZZ)
    assert [abs(d[i, i]) for i in range(len(cols))] == [1, 1, 1, 0]
    # Norm two eliminates every odd prime. Weight two eliminates the
    # remaining prime on the row side despite its nontrivial binary kernel.
    other = h.copy()
    other[np.ix_(rows, [0, 1])] = h[np.ix_(rows, [1, 0])]
    assert np.any(h != other)
    for square in (h, other):
        assert np.array_equal(square @ square.T, 16*np.eye(16, dtype=int))
        assert np.array_equal(square.T @ square, 16*np.eye(16, dtype=int))


@pytest.mark.parametrize("entries,denominator", [
    ([1, -1, 2, -2], 5), ([1, 1, -1, -1], 2), ([1]*4+[-1]*4, 4),
])
def test_genuine_rational_defects_have_the_required_residues(entries, denominator):
    h = Matrix(sylvester(16))
    v = Matrix([0, *entries, *([0]*(15-len(entries)))])
    moved = (eye(16)-2*v*v.T/v.dot(v))*h
    assert moved*moved.T == 16*eye(16) == moved.T*moved
    assert moved[:1, :] == h[:1, :] and moved[:, :1] == h[:, :1]
    t = (moved[1:, 1:]-ones(15))/2
    assert np.lcm.reduce([int(x.q) for x in t]) == denominator
    p = 2 if denominator % 2 == 0 else denominator
    w = (denominator*t) % p
    assert w != Matrix.zeros(15)
    assert (w*w.T) % p == Matrix.zeros(15) == (w.T*w) % p
    assert (h[:1, 1:]*w.T) % p == Matrix.zeros(1, 15)
    assert (h[1:, :1].T*w) % p == Matrix.zeros(1, 15)
    if p == 2:
        assert all(sum(direction) % 4 == 0 for direction in [*w.tolist(), *w.T.tolist()])
