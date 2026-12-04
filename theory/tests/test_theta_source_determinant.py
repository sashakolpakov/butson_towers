from itertools import product
from math import factorial, prod

import numpy as np
import pytest
from sympy import Matrix
from sympy.utilities.iterables import partitions

from theory.code.scarpis_extension import paley_core
from theory.code.theta_kernel import theta_kernel_matrix


def signed_permutation_sum(weights):
    # Append rows in order. A column j introduces one inversion for each
    # already assigned column strictly greater than j.
    n = len(weights)
    totals = [0] * (1 << n)
    totals[0] = 1
    for used in range((1 << n) - 1):
        i = used.bit_count()
        for j in range(n):
            if not (used >> j) & 1:
                sign = (-1) ** ((used >> (j + 1)).bit_count() % 2)
                totals[used | (1 << j)] += sign * weights[i][j] * totals[used]
    return totals[-1]


@pytest.mark.parametrize('switch,expected_det,expected_energy', [
    (False, -2985984, 0), (True, 512000, 768),
])
def test_order_twelve_full_permutation_trace_transform(switch, expected_det, expected_energy):
    # The Paley element, optionally followed by a six-coordinate reflection.
    slots = [738, 858, 619, 576, 183, 95, 17, 12, 6, 3] + ([63] if switch else [])
    label = sum(slot << (10*i) for i, slot in enumerate(slots))
    source = theta_kernel_matrix(12, label, odd_component=switch)
    signs = np.array(source.tolist(), dtype=np.int64)
    d = 10
    polar = np.ones((d, d), dtype=int) - np.eye(d, dtype=int)
    # The first d roots form a basis, the next is their sum, the last is 0.
    roots = np.vstack((np.eye(d, dtype=int), np.ones(d, dtype=int), np.zeros(d, dtype=int)))
    g = polar @ ((1 - signs[:d, :d].T) // 2) % 2

    # For p the inverse permutation, column h<d of its action on V is
    # v_p(h)+v_p(11). Separate tr(g p) by assignment h -> p(h).
    trace_rows = np.vstack((g, np.zeros(d, dtype=int), g.sum(axis=0) % 2))
    weights = 1 - 2 * ((trace_rows @ roots.T) % 2)
    p = [5, 11, 1, 10, 4, 9, 8, 2, 0, 7, 3, 6]
    perm = (roots[p[:d]] + roots[p[-1]]).T % 2
    assert np.prod(weights[np.arange(12), p]) == (-1)**int(np.trace(g @ perm) % 2)
    assert np.prod(signs[p, np.arange(12)]) == np.prod(weights[np.arange(12), p])
    assert signed_permutation_sum(weights.tolist()) == source.det() == expected_det
    for gram in (signs @ signs.T, signs.T @ signs):
        defect = gram - 12*np.eye(12, dtype=int)
        assert np.all(defect % 8 == 0)
        assert int(np.sum(defect**2)) == expected_energy
    assert (expected_det**2 == 12**12) == (expected_energy == 0)


def test_order_twelve_additive_zero_frequency_of_determinant_squared():
    # A pair of permutation frequencies sums to zero iff their quotient
    # acts trivially on V. One representative per cycle type suffices.
    n = 12
    roots = [1 << i for i in range(10)] + [1023, 0]
    permutations = surviving = 0
    for cycle_type in partitions(n):
        p = []
        for length, copies in cycle_type.items():
            for _ in range(copies):
                first = len(p)
                p.extend([*range(first + 1, first + length), first])
        weight = factorial(n) // prod(k**m * factorial(m) for k, m in cycle_type.items())
        permutations += weight
        if all(roots[p[i]] ^ roots[p[-1]] == roots[i] for i in range(10)):
            surviving += (-1)**(n-sum(cycle_type.values())) * weight
    assert permutations == factorial(n)
    assert factorial(n) * surviving == 479001600


def test_gram_and_determinant_gap_in_its_stated_order_range():
    n = 132
    core, _ = paley_core(n - 1)
    hadamard = np.ones((n, n), dtype=np.int64)
    hadamard[:-1, :-1] = core
    assert np.array_equal(hadamard.T @ hadamard, n*np.eye(n, dtype=int))
    block = hadamard[:, :6]
    multiplier = np.prod(block, axis=1)
    switched = hadamard.copy()
    switched[:, :6] *= multiplier[:, None]
    defect = switched @ switched.T - n*np.eye(n, dtype=int)
    energy = int(np.sum(defect**2))
    assert np.all(defect % 8 == 0)
    assert energy >= 32*n
    assert max(0, 64*n-energy)**2 <= 64**2 * energy

    # The determinant lemma on the six changed columns gives det(switched) /
    # det(hadamard) = det(block.T diag(multiplier) block) / n**6.
    minor = Matrix((block.T @ switched[:, :6]).tolist()).det()
    assert 0 < n * minor**2 < (n-2) * n**12


def test_all_quadratic_multipliers_in_three_vector_variables():
    # Three independent labels on a four-dimensional hyperbolic space.
    tuples = np.array(list(product(range(16), repeat=3)))
    vectors = (tuples[:, :, None] >> np.arange(4)) % 2
    polar = np.eye(4, dtype=int)[[1, 0, 3, 2]]
    linear = np.einsum('sic,ic->s', vectors, polar[:3])
    values = vectors[:, :, 0]*vectors[:, :, 1] + vectors[:, :, 2]*vectors[:, :, 3]
    pairings = np.einsum('sic,cd,sjd->sij', vectors, polar, vectors)
    pairs = [(0, 1), (0, 2), (1, 2)]
    nonzero = np.array(list(product((0, 1), repeat=3))[1:])
    singular_count = 0
    for bits in product((0, 1), repeat=6):
        matrix = np.diag(bits[:3])
        exponent = linear + values @ bits[:3]
        for (i, j), bit in zip(pairs, bits[3:]):
            matrix[i, j] = matrix[j, i] = bit
            exponent += bit * pairings[:, i, j]
        singular = bool(np.any(np.all((nonzero @ matrix) % 2 == 0, axis=1)))
        singular_count += singular
        gauss = int(np.sum(1 - 2*(exponent % 2)))
        assert abs(gauss) == (0 if singular else 64)
    assert singular_count == 36
