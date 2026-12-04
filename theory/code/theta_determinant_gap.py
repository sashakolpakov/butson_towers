"""Check the matching Gram examples and the unextendible half at order 28."""

from itertools import combinations, product

import numpy as np
from sympy import Matrix

from theory.code.spectral_rigidity import skew_conference


def block_pair(u, v):
    return np.block([[u + v, u - v], [u - v, u + v]])


def check_sharp_examples():
    c = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                  [-1, -1, 0, 1], [-1, 1, -1, 0]])
    s = np.array([[-1, -1], [-1, 1]])
    swap = np.array([[0, 1], [1, 0]])
    h2 = np.array([[1, 1], [1, -1]])
    a = block_pair(c, np.eye(4, dtype=int))
    h = block_pair(np.kron(swap, s), np.kron(np.eye(2, dtype=int), s))
    r = np.kron(swap, np.eye(4, dtype=int))
    target = 8 * np.eye(8, dtype=int)
    np.testing.assert_array_equal(a @ a.T, target + 4 * r)
    np.testing.assert_array_equal(a.T @ a, target + 4 * r)
    np.testing.assert_array_equal(h @ h.T, target)
    np.testing.assert_array_equal(a @ h.T, h @ a.T)
    np.testing.assert_array_equal(a.T @ h, h.T @ a)
    for q in (1, 2, 4, 8):
        k = np.array(skew_conference(q), dtype=int)
        unit = np.eye(q, dtype=int)
        x = np.kron(np.kron(unit, a) + np.kron(k, h), h2)
        n = len(x)
        expected = n * np.eye(n, dtype=int) + 8 * np.kron(
            np.kron(unit, r), np.eye(2, dtype=int))
        np.testing.assert_array_equal(np.abs(x), np.ones_like(x))
        np.testing.assert_array_equal(x @ x.T, expected)
        np.testing.assert_array_equal(x.T @ x, expected)
        if n <= 32:
            actual_det = Matrix(x.tolist()).det(method="domain-ge")
            if actual_det ** 2 != (n * n - 64) ** (n // 2):
                raise ArithmeticError("integer determinant check failed")
        repaired = np.kron(np.kron(unit + k, h), h2)
        np.testing.assert_array_equal(repaired @ repaired.T, n * np.eye(n, dtype=int))
        if np.count_nonzero(x != repaired) != 8 * n:
            raise ArithmeticError("unexpected number of repaired cells")
        print(f"Order {n}: both Gram matchings and the {8 * n}-cell repair verified.")


def weighing_pair_28():
    def circulant(word):
        return np.array([np.roll(word, offset) for offset in range(7)])

    def double(a, b):
        a, b = circulant(a), circulant(b)
        return np.block([[a, b], [-b.T, a.T]])

    u = double((0, 0, 1, 1, 0, 1, 0), (0, 1, 1, -1, 1, -1, -1))
    v = double((1, -1, 0, 0, 1, 0, 1), (1, 0, 0, 0, 0, 0, 0))
    row_signs = np.array([1 - 2 * ((13331 >> i) & 1) for i in range(14)])
    return u, row_signs[:, None] * v


def check_unextendible_half():
    u, v = weighing_pair_28()
    unit = np.eye(14, dtype=int)
    np.testing.assert_array_equal(u @ u.T, 9 * unit)
    np.testing.assert_array_equal(v @ v.T, 5 * unit)
    np.testing.assert_array_equal(abs(u) + abs(v), np.ones_like(u))
    x = block_pair(u, v)
    matching = np.block([[28 * unit, 8 * unit], [8 * unit, 28 * unit]])
    np.testing.assert_array_equal(x @ x.T, matching)
    np.testing.assert_array_equal(x.T @ x, matching)

    # Check directly whether any of the 2^28 sign words is perpendicular
    # to the prescribed rows. Sum over the two halves independently.
    signs = np.array(list(product((-1, 1), repeat=14)), dtype=int)
    left, right = x[:14, :14], x[:14, 14:]
    left_sums = {tuple(total) for total in signs @ left.T}
    if any(tuple(-total) in left_sums for total in signs @ right.T):
        raise ArithmeticError("a perpendicular sign row survived the full search")

    # Independently check the reduction to signed five-subsets up to sign.
    half_signs = [(1,) + tail for tail in product((-1, 1), repeat=4)]
    transfer = u.T @ v
    for support in combinations(range(14), 5):
        p = np.zeros((16, 14), dtype=int)
        p[:, support] = half_signs
        numerators = -p @ transfer
        survives = (abs(numerators) == 5 * (1 - abs(p))).all(axis=1)
        if survives.any():
            raise ArithmeticError("a signed five-subset admits a complementary row")
    print("Order 28: both exact enumerations exclude every additional sign row.")

    # Choose the other partner in row pairs 0 and 3. The same reduction
    # now gives exactly a basis of 14 sign rows up to sign.
    switched_v = v.copy()
    switched_v[[0, 3]] *= -1
    survivors = []
    for support in combinations(range(14), 5):
        p = np.zeros((16, 14), dtype=int)
        p[:, support] = half_signs
        numerators = -p @ (u.T @ switched_v)
        keep = (abs(numerators) == 5 * (1 - abs(p))).all(axis=1)
        z = numerators[keep] // 5
        survivors.extend(np.column_stack((p[keep] + z, p[keep] - z)))
    completed = np.vstack((np.column_stack((u + switched_v, u - switched_v)), survivors))
    np.testing.assert_array_equal(np.abs(completed), np.ones((28, 28), dtype=int))
    np.testing.assert_array_equal(completed @ completed.T, 28 * np.eye(28, dtype=int))
    print("Order 28: changing the selected rows in pairs 0 and 3 gives a full completion.")


if __name__ == "__main__":
    check_sharp_examples()
    check_unextendible_half()
