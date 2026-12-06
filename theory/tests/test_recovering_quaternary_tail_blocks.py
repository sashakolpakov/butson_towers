from itertools import product

import numpy as np
from sympy import I, Matrix, diag, eye, kronecker_product, ones, zeros

from theory.code.finite_mod128 import paley_exponents


ROOTS = (1, I, -1, -I)


def block_lists(fixed, t):
    h = fixed.rows // t
    lists = []
    for w in range(h):
        row = []
        for z in range(h):
            values = set(fixed[w*t:(w+1)*t, z*t:(z+1)*t])
            row.append(set.intersection(*[{root - v for root in ROOTS} for v in values]))
        lists.append(row)
    return lists


def interpolate_row(lists, unused):
    singleton = [j for j, pool in enumerate(lists) if len(pool) == 1]
    restriction = unused[:, singleton].T
    if restriction.rank() < unused.rows:
        return None
    rhs = Matrix(len(singleton), 1, [next(iter(lists[j])) for j in singleton])
    coeff, _ = restriction.gauss_jordan_solve(rhs)
    return coeff.T * unused


def test_unique_complex_balanced_square():
    walsh = Matrix([[1, 1], [1, -1]])
    B = diag(1, I, -1, -I) * kronecker_product(walsh, walsh)
    A = B
    G = (-B.H * A.H * B / 4).expand()
    lists = block_lists(G, 2)
    recovered = Matrix.vstack(*(interpolate_row(row, zeros(0, 2)) for row in lists))
    Y = G + kronecker_product(recovered, ones(2))
    assert Y == -B.H and set(Y) <= set(ROOTS)
    H = A.row_join(B).col_join(B.H.row_join(Y))
    assert H * H.H == 8 * eye(8)


def test_width_62_uniqueness_certificate_and_exact_rejection():
    a, b, t, d = 30, 32, 8, 2
    k = (2 * (d * t + a)) // t**2
    walsh = np.array([[(-1) ** ((i & j).bit_count()) for j in range(b)] for i in range(b)])
    V = Matrix(walsh[[0, 8], ::t])
    assert k == 1
    for j in range(b // t):
        assert V[:, [c for c in range(b // t) if c != j]].rank() == d
    B = np.delete(walsh, [0, 8], axis=0)
    raw = paley_exponents(29)
    conference = np.where(raw == 3, -1, raw)
    real = -B[:, :t].T @ conference @ B[:, :t]
    imag = B[:, :t].T @ B[:, :t]
    assert (real[0, 1] - real[0, 2], imag[0, 1] - imag[0, 2]) == (56, 0)
    G_block = (Matrix(real) + I * Matrix(imag)) / b
    assert block_lists(G_block, t) == [[set()]]


def test_width_14_has_two_completions_and_recovers_a_prescribed_diagonal():
    small = [0, 1, 2, 3, 7, 10]
    labels = small + [j for j in range(14) if j not in small]
    phases = (1 - paley_exponents(13)) % 4  # C_14 + iI
    Q = Matrix(14, 14, lambda i, j: ROOTS[phases[labels[i], labels[j]]])
    A, B = Q[:6, :6], Q[:6, 6:]
    missing_gram = 8 * eye(8) - B.T * B
    groups = [[j for j in range(8) if missing_gram[0, j] != 0],
              [j for j in range(8) if missing_gram[0, j] == 0]]
    signs = [missing_gram[group[0], j] / 2 for group in groups for j in group]
    order = groups[0] + groups[1]
    switching = diag(*signs)
    B = B[:, order] * switching
    known = switching * Q[6:, 6:].extract(order, order) * switching
    unused = Matrix([[1, 1, 1, 1], [1, 1, -1, -1]])
    D = kronecker_product(unused, ones(1, 2))
    assert B.T * B + D.T * D == 8 * eye(8)
    G = -B.T * A.H * B / 8

    # At the coarser scale the two ambiguous diagonal blocks have four
    # joint assignments. Orthogonality admits exactly two of them.
    coarse = block_lists(G, 4)
    assert [[len(pool) for pool in row] for row in coarse] == [[2, 1], [1, 2]]
    solutions = []
    for values in product(*(pool for row in coarse for pool in row)):
        Y = G + kronecker_product(Matrix(2, 2, values), ones(4))
        H = A.row_join(B).col_join(B.T.row_join(Y))
        if H * H.H == 14 * eye(14):
            solutions.append(Y)
    assert len(solutions) == 2 and known in solutions

    # At the finer scale a prescribed imaginary diagonal fixes one of the
    # two same-class translations on each coarse row. The other follows
    # from the rank-two row space. All unspecified entries are recovered.
    lists = block_lists(G, 2)
    for w, row in enumerate(lists):
        assert interpolate_row(row, unused) is None
        assert len(row[w]) == 2
        row[w].intersection_update({I - G[2*w, 2*w]})
    correction = Matrix.vstack(*(interpolate_row(row, unused) for row in lists))
    assert G + kronecker_product(correction, ones(2)) == known
