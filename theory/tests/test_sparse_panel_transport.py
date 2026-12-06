from fractions import Fraction
from itertools import combinations, product
from math import prod

import numpy as np
from sympy import Matrix, Rational, diag, eye, zeros


def derivative_weights(nodes):
    weights = []
    for index, node in enumerate(nodes):
        others = [x for j, x in enumerate(nodes) if j != index]
        denominator = prod(node - x for x in others)
        derivative = sum(prod(-y for j, y in enumerate(others) if j != omitted)
                         for omitted in range(len(others)))
        weights.append(derivative / denominator)
    return weights


def kernel(word, nodes, weights):
    return sum(w * prod(1+t*x for x in word) for t, w in zip(nodes, weights))


def test_cube_kernel_against_direct_walsh_transform():
    cube = list(product((-1, 1), repeat=6))
    for k, numerators in [(1, [2, -2]), (3, [2, 1, -1, -2])]:
        nodes = [Fraction(x, 4) for x in numerators]
        weights = derivative_weights(nodes)
        values = [kernel(word, nodes, weights) for word in cube]
        assert sum(abs(x) for x in weights) == 2*k
        assert sum(abs(x) for x in values) <= 2*k*len(cube)
        assert [kernel(tuple(-s for s in word), nodes, weights)
                for word in cube] == [-x for x in values]
        for degree in range(7):
            for subset in combinations(range(6), degree):
                coefficient = sum(value * prod(word[j] for j in subset)
                                  for word, value in zip(cube, values)) / len(cube)
                assert coefficient == sum(w * t**degree for w, t in zip(weights, nodes))
                if degree <= k or degree % 2 == 0:
                    assert coefficient == (degree == 1)
                else:
                    assert abs(coefficient) <= Fraction(k, 2**k)


def donor_and_quaternion():
    h = 32
    full = np.array([[1 if (i & j).bit_count() % 2 == 0 else -1
                      for j in range(h)] for i in range(h)])
    deleted_rows, deleted_columns = [0, 3, 5, 26], [12, 14, 15, 26]
    rows = [i for i in range(h) if i not in deleted_rows]
    cols = [j for j in range(h) if j not in deleted_columns]
    a = full[np.ix_(rows, cols)]
    b = full[np.ix_(rows, deleted_columns)]
    c = full[np.ix_(deleted_rows, cols)]
    d = full[np.ix_(deleted_rows, deleted_columns)]
    row_signs, column_signs = b[:, :1], c[:1, :]
    a, b, c = a*row_signs*column_signs, b*row_signs, c*column_signs

    coefficients = [4, 2, 2, 2]
    units = []
    for i in range(4):
        q = [int(i == j) for j in range(4)]
        e, f, g, k = q
        units.append(np.array([[e, -f, -g, -k], [f, e, -k, g],
                               [g, k, e, -f], [k, -g, f, e]]))
    w = sum(x*y for x, y in zip(coefficients, units))
    return a, b, c, d, coefficients, units, w


def test_signature_rectangles_and_exact_projected_panel_scores():
    a, b, c, d, coefficients, units, w = donor_and_quaternion()
    n = len(a)
    assert len(set(map(tuple, b))) == len(set(map(tuple, c.T))) == 8
    nodes = [Fraction(1, 2), Fraction(-1, 2)]
    weights = derivative_weights(nodes)
    values = {word: kernel(word, nodes, weights) for word in product((-1, 1), repeat=4)}
    filtered = zeros(n)
    for amplitude, unit in zip(coefficients, units):
        oriented = unit @ c
        filtered += Rational(amplitude, n) * Matrix([
            [values[tuple(row * column)] for column in oriented.T] for row in b])
    a, b, c, d, w = map(Matrix, (a, b, c, d, w))
    p, q = b*b.T/n, c.T*c/n
    j0 = b*(w+d.T)*c/n
    j = filtered + b*d.T*c/n
    r = j-j0
    assert r != zeros(n) and p*p == p and q*q == q
    assert a*q == p*a == -b*d.T*c/n
    shrink = a.multiply_elementwise(j.applyfunc(abs))
    sq, ps = shrink*q, p*shrink
    for i in range(n):
        for t in range(n):
            assert sq[i, t]**2 <= q[t, t] * sq.row(i).dot(sq.row(i))
            assert ps[i, t]**2 <= p[i, i] * ps.col(t).dot(ps.col(t))
    u = [max(abs(x) for x in sq.row(i)) for i in range(n)]
    v = [max(abs(x) for x in ps.col(i)) for i in range(n)]
    inward = diag(*u)*a + a*diag(*v) + 2*a/n
    y = a + j0 + (eye(n)-p)*(r-shrink-inward)*(eye(n)-q)
    assert y*c.T == b*w and b.T*y == w*c


def test_sign_endpoint_and_necessary_edit_count_on_each_axis():
    a, b, c, d, _, _, w = donor_and_quaternion()
    n = len(a)
    gap = len(d)
    # Row bit j is one at a negative entry. The witness is replayed directly.
    negative_masks = [
        140800139, 154776862, 24302688, 177439224, 166334080, 101721688,
        59118861, 129166497, 190955551, 22606868, 40772999, 70740245,
        25901063, 176459314, 174864609, 162838616, 90859649, 42091299,
        219222948, 137408251, 52233019, 70883428, 109415845, 12652024,
        203784266, 135848852, 200480545, 106760595]
    x = np.array([[1-2*((mask >> j) & 1) for j in range(n)] for mask in negative_masks])
    assert np.array_equal(w @ w.T, n*np.eye(gap, dtype=int))
    assert np.array_equal(x @ c.T, b @ w)
    assert np.array_equal(b.T @ x, w @ c)
    assert np.array_equal(x @ x.T @ b, n*b)
    assert np.array_equal(c @ x.T @ x, n*c)
    for axis, scores in [(1, (x-a) @ c.T), (0, ((x-a).T @ b))]:
        edits = np.count_nonzero(a != x, axis=axis)
        assert np.all(4*gap*edits**2 >= (scores**2).sum(axis=1))
        # d=4 makes the row estimate expressible in integer arithmetic.
        assert gap == 4 and np.all((2*edits+2)**2 >= n)


def test_concentrated_kernel_and_maximum_quaternion_coordinate_census():
    _, _, _, _, coefficients, _, w = donor_and_quaternion()
    cube = list(product((-1, 1), repeat=4))
    for subset_size in range(5):
        for subset in combinations(range(4), subset_size):
            coefficient = Fraction(sum(
                8*(int(all(x == 1 for x in word)) - int(all(x == -1 for x in word)))
                *prod(word[i] for i in subset) for word in cube), len(cube))
            assert coefficient == subset_size % 2
    successful = sum(abs(int((np.array(word) @ w)[0])) == sum(abs(x) for x in coefficients)
                     for word in cube)
    assert successful == 2
    bad_one_block = len(cube)-successful
    bad_double = sum(all(abs(int((np.array(word) @ w)[0])) < sum(coefficients)
                         for word in words) for words in product(cube, repeat=2))
    assert bad_double == bad_one_block**2
