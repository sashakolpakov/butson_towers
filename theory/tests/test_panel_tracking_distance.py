from fractions import Fraction
from itertools import product
from math import comb

import numpy as np


def chebyshev(degree, x):
    previous, current = 1, x
    for _ in range(1, degree):
        previous, current = current, 2 * x * current - previous
    return current


def test_bounded_test_has_the_predicted_quaternion_pairing():
    # Twice an orthogonal quaternion map, with all four coefficients nonzero.
    twice_rotation = np.array([[1, -1, -1, -1], [1, 1, -1, 1],
                               [1, 1, 1, -1], [1, -1, 1, 1]])
    permutation = np.array([[0, -1, 0, 0], [1, 0, 0, 0],
                            [0, 0, 0, -1], [0, 0, 1, 0]])
    assert np.array_equal(twice_rotation @ twice_rotation.T, 4 * np.eye(4))
    assert np.trace(twice_rotation @ permutation.T) == 4
    words = list(product((-1, 1), repeat=4))
    for degree in (1, 3, 5):
        def weighted_average(left, right):
            total = 0
            for b in left:
                for c in right:
                    score = int(b @ (twice_rotation @ c))
                    t = int(b @ (permutation @ c))
                    total += score * chebyshev(degree, Fraction(t, 4))
            return total / (len(left) * len(right))

        expected = sum(sum(x) * chebyshev(degree, Fraction(sum(x), 4))
                       for x in words) / len(words)
        assert weighted_average(words, words) == expected
        representatives = [x for x in words if x[0] == 1]
        assert weighted_average(representatives, representatives) == expected


def test_chebyshev_correlation_bound_against_exact_binomial_moments():
    for d in (32, 64, 128, 256):
        for degree in (1, 3, 5, 7):
            signed_sum = 0
            for j in range(d + 1):
                t = d - 2 * j
                signed_sum += comb(d, j) * t * chebyshev(degree, Fraction(t, d))
            correlation = (-1) ** ((degree - 1) // 2) * signed_sum / 2 ** d
            assert correlation >= degree - Fraction(6 * degree ** 3, d)


def test_edit_bound_from_signature_rectangles():
    words = np.array(list(product((-1, 1), repeat=3)))
    b = np.repeat(words, 2, axis=0)
    c = np.tile(words[::-1], (2, 1)).T
    j = (b @ c) / 4
    n = len(j)
    a = np.fromfunction(lambda i, k: 1 - 2 * ((i + k) % 2), j.shape)
    test = np.sign(j)
    upper_nuclear = n * np.sqrt(len(words))
    assert np.linalg.svd(test, compute_uv=False).sum() <= upper_nuclear
    for x in (a, -a, np.where(j > 0, 1, -1)):
        errors = np.count_nonzero(x != a)
        error_norm = np.linalg.norm(x - a - j, ord=2)
        assert 2 * errors >= np.abs(j).sum() - upper_nuclear * error_norm

    # A correction constant on matching rectangles attains equality.
    matching = (b[:, None, :] == c.T[None, :, :]).all(axis=2)
    j = 2 * matching.astype(int)
    a = -np.ones_like(j)
    x = a + j
    assert np.all(np.abs(x) == 1)
    assert 2 * np.count_nonzero(x != a) == np.abs(j).sum()
