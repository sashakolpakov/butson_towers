from itertools import combinations

import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.quaternion_bridge_exact import hamilton, qconj


def monomial(images):
    """Columns e_j map to the indicated signed, one-based unit vectors."""
    m = np.zeros((len(images), len(images)), dtype=int)
    for j, s in enumerate(images):
        m[abs(s) - 1, j] = 1 if s > 0 else -1
    return m


I2 = np.eye(2, dtype=int)
K = monomial([2, -1])
H2 = np.array([[1, 1], [1, -1]])
LEFT = [np.eye(4, dtype=int), monomial([2, -1, 4, -3]),
        monomial([3, -4, -1, 2]), monomial([4, 3, -2, -1])]
RIGHT_I = monomial([2, -1, -4, 3])
RIGHT_J = monomial([3, 4, -1, -2])


def design(weights):
    g = sum(weights)
    if g == 4:
        co = [np.zeros((4, 4), dtype=int) for _ in weights]
        start = 0
        for coeff, weight in zip(co, weights):
            for left in LEFT[start:start + weight]:
                coeff += left
            start += weight
        return co, RIGHT_I
    if all(w % 2 == 0 for w in weights):
        co, pairing = design([w // 2 for w in weights])
        return [np.kron(v, H2) for v in co], np.kron(pairing, I2)
    i, j = sorted((s for s, w in enumerate(weights) if w % 2), key=lambda s: weights[s])
    k = 3 - i - j
    a, b, c = weights[i], weights[j], weights[k]
    (u, v, w), pairing = design([a, (b - a) // 2, c // 2])
    co = [None] * 3
    co[i] = np.kron(u, I2)
    co[j] = np.kron(u, K) + np.kron(v, H2)
    co[k] = np.kron(w, H2)
    return co, np.kron(pairing, I2)


@pytest.mark.parametrize('g', [4, 8, 16, 32])
def test_all_types_share_both_quaternion_actions(g):
    eye = np.eye(g, dtype=int)
    common = np.kron(RIGHT_I, np.eye(g // 4, dtype=int))
    right_j = np.kron(RIGHT_J, np.eye(g // 4, dtype=int))
    np.testing.assert_array_equal(common @ common, -eye)
    np.testing.assert_array_equal(right_j @ right_j, -eye)
    np.testing.assert_array_equal(common @ right_j, -right_j @ common)
    for a in range(g + 1):
        for b in range(g + 1 - a):
            weights = (a, b, g - a - b)
            coeffs, pairing = design(weights)
            np.testing.assert_array_equal(common, pairing)
            np.testing.assert_array_equal(sum(abs(v) for v in coeffs), np.ones((g, g), dtype=int))
            for v, weight in zip(coeffs, weights):
                np.testing.assert_array_equal(v @ v.T, weight * eye)
                np.testing.assert_array_equal(v @ pairing, pairing @ v)
                np.testing.assert_array_equal(v @ right_j, right_j @ v)
            for left, right in combinations(coeffs, 2):
                assert not (left @ right.T + right @ left.T).any()


def pairs(pairing):
    remaining = set(range(len(pairing)))
    while remaining:
        i = min(remaining)
        j = np.flatnonzero(pairing[:, i]).item()
        yield i, j, pairing[j, i]
        remaining.difference_update((i, j))


def realify(rows):
    # Real matrix of multiplication by (1+i) times each fourth root.
    first = np.array([1, -1, -1, 1])[rows]
    second = np.array([1, 1, -1, -1])[rows]
    result = np.empty((2 * len(rows), 2 * rows.shape[1]), dtype=int)
    result[::2, ::2] = result[1::2, 1::2] = first
    result[1::2, ::2] = second
    result[::2, 1::2] = -second
    return result


def scalar_bulk(weights):
    # Conference and involution at p=3. Use t=4 and the symmetric Walsh core.
    conf = np.array([[0, 1, 1, 1], [-1, 0, -1, 1], [-1, 1, 0, -1], [-1, -1, 1, 0]])
    eye = np.eye(4, dtype=int)
    spatial = (eye + conf) @ monomial([-1, 2, 4, 3])
    core = np.kron(H2, H2)[1:, 1:]
    ell = len(core)
    ones = np.ones_like(core)
    (u, v, w), pairing = design(weights)
    group_pairing = np.kron(pairing, eye)
    group_count = len(group_pairing)
    bulk = (np.kron(np.kron(u, spatial), core) + np.kron(np.kron(v, spatial), ones)
            + np.kron(w, np.kron(eye, ones - 2 * np.eye(ell, dtype=int)) + np.kron(conf, ones)))
    n = 16 * weights[0] + 4 * weights[2]
    m = n - ell * group_count
    return bulk, group_pairing, ell, m


@pytest.mark.parametrize(('weights', 'tail_rows', 'shape'), [
    ((7, 0, 1), 10, (30, 58)),
    ((29, 2, 1), 42, (126, 234)),
    ((29, 2, 1), 5, (15, 234)),
])
def test_quaternary_scalar_transfer(weights, tail_rows, shape):
    bulk, group_pairing, ell, m = scalar_bulk(weights)
    group_count = len(group_pairing)
    tail = realify(paley_quaternary_donor(m - 1)[:tail_rows])
    group_pairs = list(pairs(group_pairing))
    raw = []
    for k, (i, j, sign) in enumerate(group_pairs[:tail_rows]):
        for x in range(ell):
            # Signed row basis (e_i, J e_i) fixes the orientation on the tail.
            raw.extend((np.r_[bulk[ell * i + x], tail[2 * k]],
                        np.r_[sign * bulk[ell * j + x], tail[2 * k + 1]]))
    raw = np.stack(raw)
    col_pairs = [(ell * i + x, ell * j + x, sign)
                 for i, j, sign in group_pairs for x in range(ell)]
    col_pairs.extend((ell * group_count + k, ell * group_count + k + 1, 1)
                     for k in range(0, m, 2))
    first, partner, orientation = np.array(col_pairs).T
    a = raw[::2, first]
    b = raw[1::2, first]
    np.testing.assert_array_equal(raw[::2, partner] * orientation, -b)
    np.testing.assert_array_equal(raw[1::2, partner] * orientation, a)
    # Divide a+ib by 1+i and check the compressed Gram directly in integers.
    real = (a + b) // 2
    imag = (b - a) // 2
    assert real.shape == shape
    assert np.all(abs(real) + abs(imag) == 1)
    np.testing.assert_array_equal(real @ real.T + imag @ imag.T,
                                  shape[1] * np.eye(shape[0], dtype=int))
    assert not (imag @ real.T - real @ imag.T).any()


def quaternion_quartets(right_i, right_j):
    """Use (e, ei, ej, (ei)j) as the signed basis of each orbit."""
    size = len(right_i)
    eye = np.eye(size, dtype=int)
    np.testing.assert_array_equal(right_i @ right_i, -eye)
    np.testing.assert_array_equal(right_j @ right_j, -eye)
    np.testing.assert_array_equal(right_i @ right_j, -right_j @ right_i)
    actions = [eye, right_i, right_j, right_j @ right_i]
    used = set()
    result = []
    for column in range(size):
        if column + 1 in used:
            continue
        quartet = []
        for action in actions:
            row = np.flatnonzero(action[:, column]).item()
            quartet.append((row + 1) * action[row, column])
        indices = set(abs(i) for i in quartet)
        assert len(indices) == 4 and used.isdisjoint(indices)
        used.update(indices)
        result.append(quartet)
    return np.array(result)


def paired_coordinates(matrix, labels):
    labels = labels.ravel()
    indices = abs(labels) - 1
    return matrix[np.ix_(indices, indices)] * np.outer(np.sign(labels), np.sign(labels))


def check_quaternion_blocks_and_gram(real):
    """Independently compute the quaternion Gram from the four signed coordinates."""
    rows, width = real.shape[0] // 4, real.shape[1] // 4
    blocks = real.reshape(rows, 4, width, 4).transpose(0, 2, 1, 3)
    doubled = blocks[..., 0]
    assert np.all(np.abs(doubled) == 1)
    np.testing.assert_array_equal(np.einsum("ijq,qab->ijab", doubled, LEFT), blocks)
    conjugates = qconj(doubled.transpose(2, 0, 1))
    for i, word in enumerate(doubled):
        products = np.asarray(hamilton(word.T[:, None, :], conjugates)).sum(axis=-1)
        expected = np.zeros((4, rows), dtype=int)
        expected[0, i] = 4 * width
        np.testing.assert_array_equal(products, expected)


def paley_quaternion_blocks(p):
    """Build the signed projective-line actions directly over the prime field."""
    points = np.array([(1, 0), *((i, 1) for i in range(p))])
    character = np.full(p, -1, dtype=int)
    character[[i * i % p for i in range(1, p)]] = 1
    character[0] = 0
    x, y = points.T
    paley = np.eye(p + 1, dtype=int) + character[(np.outer(x, y) - np.outer(y, x)) % p]

    def signed_action(transform):
        images = []
        for u, v in (points @ np.asarray(transform).T) % p:
            if v:
                label, scalar = 1 + int(u) * pow(int(v), -1, p) % p, v
            else:
                label, scalar = 0, u
            images.append((label + 1) * character[scalar])
        return monomial(images)

    a, b = next((a, b) for a in range(p) for b in range(p) if (a*a + b*b + 1) % p == 0)
    right_i = signed_action([[0, -1], [1, 0]])
    right_j = signed_action([[a, b], [b, -a]])
    for action in (right_i, right_j):
        np.testing.assert_array_equal(action @ paley, paley @ action)
    quartets = quaternion_quartets(right_i, right_j)
    return paired_coordinates(paley, quartets)


@pytest.mark.parametrize("prime", [3, 7, 11, 19, 83])
def test_paley_signed_quaternion_quartets(prime):
    check_quaternion_blocks_and_gram(paley_quaternion_blocks(prime))


@pytest.mark.parametrize(("tail_rows", "shape"), [(21, (63, 117)), (5, (15, 117))])
def test_quaternion_scalar_transfer_with_rectangular_tails(tail_rows, shape):
    weights = (29, 2, 1)
    bulk, right_i, ell, m = scalar_bulk(weights)
    right_j = np.kron(RIGHT_J, np.eye(len(right_i) // 4, dtype=int))
    groups = quaternion_quartets(right_i, right_j)
    # Visit a quartet's four group labels at each physical coordinate.
    labels = np.sign(groups)[:, None, :] * (
        (np.abs(groups)[:, None, :] - 1) * ell + np.arange(1, ell + 1)[None, :, None])
    oriented_bulk = paired_coordinates(bulk, labels)
    tail = paley_quaternion_blocks(m - 1).reshape(m // 4, 4, m)
    # Visit the tail rows in reverse order; the partial test uses a proper subset.
    assigned = np.repeat(tail[::-1][:tail_rows], ell, axis=0).reshape(tail_rows * ell * 4, m)
    real = np.column_stack((oriented_bulk[:len(assigned)], assigned))
    assert real.shape == (4 * shape[0], 4 * shape[1])
    check_quaternion_blocks_and_gram(real)
