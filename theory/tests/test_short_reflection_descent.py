"""Independent checks for the short-reflection denominator descent."""

from itertools import combinations, combinations_with_replacement, product
from math import gcd, isqrt

import pytest
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form


def prime_height(matrix, prime):
    denominator = sp.ilcm(*(x.q for x in matrix))
    integer_matrix = (denominator * matrix).applyfunc(int)
    smith = smith_normal_form(integer_matrix, domain=sp.ZZ)
    return sum(max(0, sp.multiplicity(prime, denominator)
                   - sp.multiplicity(prime, abs(entry))) for entry in smith.diagonal())


def test_a_shallower_direction_can_reduce_total_height():
    order = 8

    def reflect(triple):
        vector = sp.Matrix([int(i in triple) for i in range(order)])
        return sp.eye(order) - 2 * vector * vector.T / 3

    walsh = sp.Matrix([[(-1) ** (row & col).bit_count() for col in range(order)]
                       for row in range(order)])
    shallow = reflect((0, 1, 2))
    deep = reflect((3, 4, 5)) * reflect((3, 4, 6))
    for matrix, height in [(shallow * deep * walsh, 3), (deep * walsh, 2)]:
        assert matrix * matrix.T == order * sp.eye(order)
        assert all(entry.p % 2 and entry.q % 2 for entry in matrix)
        assert sp.ilcm(*(entry.q for entry in matrix)) == 9
        assert prime_height(matrix, 3) == height
    assert shallow * (shallow * deep * walsh) == deep * walsh


def neighbors(vector):
    """Generate each odd Walsh neighbor up to sign and permutation."""
    for indices in combinations(range(len(vector)), 4):
        values = tuple(vector[i] for i in indices)
        for last_signs in product((1, -1), repeat=3):
            signs = (1, *last_signs)
            projection = sum(x * sign for x, sign in zip(values, signs))
            if projection % 4:
                continue
            candidate = list(vector)
            for i, sign in zip(indices, signs):
                candidate[i] = abs(candidate[i] - sign * (projection // 2))
            yield tuple(sorted(candidate))


@pytest.mark.parametrize(("width", "norm"), [(6, 54), (7, 135), (9, 153), (9, 225), (14, 54)])
def test_minimum_support_in_every_primitive_walsh_component(width, norm):
    # Exhaust the undirected graph independently of the proof's digit choices.
    alphabet = range(1, isqrt(norm - width + 1) + 1, 2)
    states = {v for v in combinations_with_replacement(alphabet, width)
              if sum(x*x for x in v) == norm and gcd(*v) == 1}
    minimum = max(3, (9*width - norm) // 8)
    seen = {v for v in states if sum(x % 3 != 0 for x in v) == minimum}
    assert seen and seen != states
    for v in seen:
        if minimum > 3:
            assert set(v) <= {1, 3}
            continue
        lift = [0 if x % 3 == 0 else (1 if x % 3 == 1 else -1) for x in v]
        pairing = sum(x*y for x, y in zip(v, lift))
        numerator = [3*x - 2*pairing*y for x, y in zip(v, lift)]
        assert all(x % 9 == 0 for x in numerator)
        descended = tuple(x // 9 for x in numerator)
        assert gcd(*descended) == 1 and all(x % 2 for x in descended)
        assert sum(x*x for x in descended) == norm // 9
    pending = list(seen)
    while pending:
        new = set(neighbors(pending.pop())) - seen
        assert new <= states
        seen.update(new)
        pending.extend(new)
    assert seen == states


def test_second_quaternion_direction_beyond_terminal_level():
    import numpy as np

    def left(coeffs):
        a, b, c, d = coeffs
        return np.array([[a, -b, -c, -d], [b, a, -d, c],
                         [c, d, a, -b], [d, -c, b, a]], dtype=np.int64)

    x = (-2, 1, 4, -2)
    eta = (1, 1, 1, -2)
    m, h, k = 25, 81, 18
    assert h * sum(x) < 9*m
    v = np.array([1]*k + [3]*(m-k))
    z = np.array([-2]*6 + [1]*12 + [0]*7)
    for j, square_root in enumerate((2, 1, 1, 1)):
        z[6+2*j] += 3*square_root
        z[7+2*j] -= 3*square_root
    assert v @ z == 0 and z @ z == 162 and np.all((z-v) % 3 == 0)
    full = 2*h*np.kron(left(x), np.eye(m, dtype=np.int64))
    full -= np.kron(left((1, 1, 1, 1)), np.outer(v, v))
    corrected = full - 2*np.kron(left(eta), np.outer(z, z))
    expected = 4*m*h*h*np.eye(4*m, dtype=np.int64)
    for matrix, content in [(full, 1), (corrected, 3)]:
        assert np.all(matrix % 2 == 1)
        assert np.gcd.reduce(np.abs(matrix).ravel()) == content
        assert np.array_equal(matrix @ matrix.T, expected)
        assert np.array_equal(matrix.T @ matrix, expected)


def test_cubic_blocks_supply_four_simultaneous_directions():
    import numpy as np

    q = 7
    logarithm = {pow(3, j, q): j % 3 for j in range(q-1)}
    sites = list(product(range(q), range(3), range(3)))
    incidence = []
    for i in range(q):
        row = [int((logarithm.get((i-t) % q, zero) + phase) % 3 == 0)
               for t, zero, phase in sites]
        incidence.append(row + [1]*3 + [0]*6)
    events = np.array(incidence, dtype=np.int64)
    assert np.all(events.sum(axis=1) == 24)
    assert np.array_equal(events @ events.T, 16*np.eye(q, dtype=np.int64) + 8)

    m, k, h, count = 127, 72, 81, 4
    x = np.array([2, 5, 7, -7])
    eta = np.array([1, 1, 1, -2])
    v = np.array([1]*k + [3]*(m-k))
    vectors = np.zeros((count, m), dtype=np.int64)
    vectors[:, :k] = 1 - 3*events[:count]
    for i in range(count):
        for j, b in enumerate((1, 3, 3, 3, 0)):
            start = k + 10*i + 2*j
            vectors[i, start:start+2] = [3*b, -3*b]
    assert np.array_equal(vectors @ vectors.T, h*8*np.eye(count, dtype=np.int64))
    assert np.all(vectors @ v == 0)
    assert np.all((vectors-v) % 3 == 0)

    patterns = np.outer(v, v)
    change = vectors.T @ vectors
    identity = np.eye(m, dtype=np.int64)
    a, b, c, d = [2*h*xi*identity-patterns-2*yi*change for xi, yi in zip(x, eta)]
    full = np.block([[a, -b, -c, -d], [b, a, -d, c],
                     [c, d, a, -b], [d, -c, b, a]])
    assert np.gcd.reduce(np.abs(full).ravel()) == 3
    assert np.all(full % 2 == 1)
    target = 4*m*h*h*np.eye(4*m, dtype=np.int64)
    assert np.array_equal(full @ full.T, target)
    assert np.array_equal(full.T @ full, target)
