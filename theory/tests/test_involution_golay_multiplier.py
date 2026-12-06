from itertools import product

import numpy as np


def nine_donor():
    x, y = np.indices((3, 3))
    lines = (y == 0, x == 0, y == x, y == -x % 3)
    signs = np.array([np.where(line, -1, 1) for line in lines])
    signs[-1] *= -1
    return signs.reshape(2, 2, 3, 3)


def ten_pair():
    words = ((1, 1, -1, 1, -1, 1, -1, -1, 1, 1),
             (1, 1, -1, 1, 1, 1, 1, 1, -1, -1))
    # The cyclic index with residues (e,x) modulo (2,5) is 5e + 6x.
    e, x = np.indices((2, 5))
    return np.array(words)[:, (5*e + 6*x) % 10]


def assert_complementary(words):
    axes = tuple(range(1, words.ndim))
    shape = words.shape[1:]
    assert set(np.unique(words)) <= {-1, 1}
    for lag in np.ndindex(shape):
        shifted = np.roll(words, shift=lag, axis=axes)
        assert (words * shifted).sum() == (0 if any(lag) else words.size)


def lift_pair(words, donor):
    first, second = words[:, 0, ..., None, None], words[:, 1, ..., None, None]
    return np.stack([
        np.where(donor[0, side] == donor[1, side], first, second) * donor[0, side]
        for side in range(2)
    ], axis=1)


def test_donor_and_all_correlations_after_two_multiplications():
    donor = nine_donor()
    assert_complementary(donor[None])
    for x, y in product(range(3), repeat=2):
        assert np.array_equal(donor[:, :, x, y], donor[:, :, -x, -y])
    pair = ten_pair()
    assert_complementary(pair)
    for _ in range(2):
        pair = lift_pair(pair, donor)
        assert_complementary(pair)
    assert pair.shape == (2, 2, 5, 3, 3, 3, 3)


def test_complete_matrix_with_free_involution():
    words = ten_pair()
    layers = np.indices((2, 5)).reshape(2, -1).T
    difference = (layers[None, :, :] - layers[:, None, :]) % (2, 5)
    p, q = words[:, difference[:, :, 0], difference[:, :, 1]]
    ordinary = np.block([[p, q], [-q.T, p.T]])
    # Put the free C2 coordinate first, then make independent signed
    # changes of basis within each pair of banks.
    seed = ordinary.reshape(2, 2, 5, 2, 2, 5).transpose(1, 0, 2, 4, 3, 5)
    seed = seed.reshape(2, 10, 2, 10)
    seed = seed[:, [3, 1, 5, 9, 2, 6, 8, 7, 4, 0]]
    seed[:, 0, :, :] *= -1
    seed[:, :, :, -1] *= -1
    assert np.array_equal(seed[0, :, 0], seed[1, :, 1])
    assert np.array_equal(seed[0, :, 1], seed[1, :, 0])
    full_seed = seed.reshape(20, 20)
    assert np.array_equal(full_seed @ full_seed.T, 20*np.eye(20, dtype=int))
    a, b = seed[0, :, 0], seed[0, :, 1]
    donor = nine_donor()
    points = list(np.ndindex(2, 3, 3))
    blocks = []
    for e, x, y in points:
        row = []
        for f, z, t in points:
            side, u, v = e ^ f, (z-x) % 3, (t-y) % 3
            sign_a, sign_b = donor[:, side, u, v]
            row.append(((a+b)*sign_a + (a-b)*sign_b)//2)
        blocks.append(row)
    matrix = np.block(blocks)
    assert set(np.unique(matrix)) == {-1, 1}
    expected = 180*np.eye(180, dtype=int)
    assert np.array_equal(matrix @ matrix.T, expected)
    assert np.array_equal(matrix.T @ matrix, expected)
    assert np.array_equal(matrix[:90, :90], matrix[90:, 90:])
    assert np.array_equal(matrix[90:, :90], matrix[:90, 90:])
