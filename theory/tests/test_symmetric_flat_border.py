"""Exact finite controls for the real symmetric sign-border construction."""

from itertools import permutations, product

import numpy as np
from sympy import Matrix, Rational, diag, eye, ones, simplify, sqrt, zeros


def walsh(n):
    return Matrix([[(-1) ** (i & j).bit_count() for j in range(n)] for i in range(n)])


def test_real_border_with_four_full_sign_rows_and_columns():
    k, d = 16, 4
    n = k + d
    basis = walsh(k) / 4
    l = basis[:, :d]
    partner = basis[:, d:2*d]
    positive = basis[:, 2*d:2*d+4]
    negative = basis[:, 2*d+4:]
    reservoir = positive[:, :2].row_join(negative[:, :2])
    # C=0, so the dilation swaps the partner and reservoir exactly.
    u = (l * partner.T + partner * l.T
         + positive * positive.T - negative * negative.T)
    assert u.T == u and u**2 == eye(k) and u.trace() == 0
    assert l.T * u * l == zeros(d)
    j = (partner * reservoir.T + reservoir * partner.T
         + positive[:, 2:] * positive[:, 2:].T - negative[:, 2:] * negative[:, 2:].T)
    assert j**2 == eye(k) - l*l.T and j*l == zeros(k, d)

    t = 4 * l
    corner = walsh(d)
    x = sqrt(n)*j - l*corner*l.T
    full = corner.row_join(t.T).col_join(t.row_join(x))
    assert set(full[:d, :]) == {-1, 1}
    assert full == full.T and full.trace() == 0
    assert (full**2 - n*eye(n)).applyfunc(simplify) == zeros(n)


def test_padded_endpoint_and_exact_reservoir_mean_with_nonzero_trace():
    # k=16,d=2. One singular mode of the compression equals +1.
    k, d = 16, 2
    s = k//2 - d
    plus = ones(d) / 2
    minus = eye(d) - plus
    c = plus - minus / 2
    incoming = sqrt(3) * minus / 2
    canonical = c.row_join(incoming).col_join(incoming.row_join(-c))
    assert c * plus == plus and incoming * plus == zeros(d)
    assert canonical**2 == eye(2*d)
    fraction = Rational(1, s)
    a = 1 - fraction
    b = fraction * a * c.trace() / (d * (1 + fraction))
    assert b != 0
    compressed = a*c - b*eye(d)
    cross = sqrt(1-(a-b)**2)*plus + sqrt(1-(-a/2-b)**2)*minus
    dilation = (-compressed).row_join(cross).col_join(cross.row_join(compressed))
    assert (dilation**2 - eye(2*d)).applyfunc(simplify) == zeros(2*d)

    # Uniform signed coordinate axes have the same first two moments as
    # one Haar column in each space. Average the compressed blocks exactly.
    ambient = 2*s
    old = diag(*([1]*s + [-1]*s))
    action = diag(1, -1)
    denominator = int(np.lcm.reduce([int(x.q) for x in compressed]))
    update = np.array(denominator * (compressed-action), dtype=int)
    linear_sum = np.zeros((ambient, d), dtype=int)
    quadratic_sum = np.zeros((ambient, ambient), dtype=int)
    count = 0
    for i, j, sign_i, sign_j in product(range(s), range(s), (-1, 1), (-1, 1)):
        h = np.zeros((ambient, d), dtype=int)
        h[i, 0], h[s+j, 1] = sign_i, sign_j
        linear_sum += h
        quadratic_sum += h @ update @ h.T
        count += 1
    assert not linear_sum.any()
    mean = old + Matrix(quadratic_sum) / (denominator * count)
    assert mean == a*old + b*eye(ambient)
    assert -compressed == a*(-c) + b*eye(d)


def test_exact_mean_gram_law_with_no_endpoint_passing_the_class_test():
    n = 8
    square = np.array(walsh(n), dtype=int)
    # Switch the alternating rectangle with rows 1,3 and columns 2,7,
    # together with its transpose. The first row and its Gram stay fixed.
    for i, j in [(1, 2), (1, 7), (3, 2), (3, 7)]:
        square[i, j] *= -1
        square[j, i] *= -1
    assert np.array_equal(square, square.T) and square.trace() == 0
    assert np.all(square[0] == 1) and np.all(np.abs(square) == 1)
    error = square @ square.T - n * np.eye(n, dtype=int)
    assert not error[0].any() and error[1:, 1:].any()

    classes = np.zeros((n - 1, 3), dtype=int)
    classes[:2, 0] = 1
    classes[2:4, 1] = 1
    classes[4:, 2] = 1
    gram_sum = np.zeros_like(error[1:, 1:])
    retained = indefinite = 0
    for order in permutations(range(n - 1)):
        permuted = error[1:, 1:][np.ix_(order, order)]
        compressed = classes.T @ permuted @ classes
        if not compressed.any():
            continue
        retained += 1
        gram_sum += permuted
        if compressed[0, 0] * compressed[1, 1] < compressed[0, 1] ** 2:
            indefinite += 1
    # All retained class errors are nonzero, including indefinite ones.
    # The uniform law on these retained permutations has full mean Gram 8I.
    assert (retained, indefinite) == (4224, 3024)
    assert not gram_sum.any()
