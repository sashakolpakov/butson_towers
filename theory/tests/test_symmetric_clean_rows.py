"""Literal sign scores, parity, and the symmetric free-interior correction."""

from collections import Counter

import numpy as np
from sympy import Matrix


def symmetric_trade(signs, rows, cols):
    forward = np.ix_(rows, cols)
    reverse = np.ix_(cols, rows)
    block = signs[forward]
    assert np.all(block.sum(axis=0) == 0)
    assert np.all(block.sum(axis=1) == 0)
    signs[forward] *= -1
    signs[reverse] *= -1


def test_frozen_columns_and_exact_target_after_a_nonzero_score_repair():
    base = np.ones((4, 4), dtype=int) - 2 * np.eye(4, dtype=int)
    swap = np.eye(4, dtype=int)[[1, 0, 2, 3]]
    h = np.kron(base @ swap, np.kron(base, np.kron(base, base)))
    n = len(h)
    b = np.column_stack((np.ones(n, dtype=int), 1 - 2 * (np.arange(n) % 2)))
    w = np.diag([16, -16])
    np.testing.assert_array_equal(h @ b, b @ w)
    assert h.trace() == 0
    labels = [0, 1, 4]
    free = np.setdiff1d(np.arange(n), labels)
    target = n * np.eye(n, dtype=int)

    # A literal sign endpoint that keeps the marks and has a nonzero residual.
    endpoint = h.copy()
    symmetric_trade(endpoint, [23, 39], [99, 83])
    start = endpoint.copy()
    symmetric_trade(start, [1, 5], [2, 6])
    np.testing.assert_array_equal(start @ b, b @ w)
    assert start.trace() == endpoint.trace() == 0

    s = start[:, labels].copy()
    assert abs(s[:, 0] @ s[:, 1]) == 4
    changed = [2, 6]
    assert np.array_equal(b[changed[0]], b[changed[1]])
    assert s[2, 0] == -s[6, 0] and s[2, 1] == -s[6, 1]
    s[changed, 1] *= -1
    np.testing.assert_array_equal(s.T @ s, n * np.eye(3, dtype=int))
    np.testing.assert_array_equal(s.T @ b, b[labels] @ w)
    np.testing.assert_array_equal(s[labels], start[np.ix_(labels, labels)])
    assert s[labels].tolist() == [[-1, 1, 1], [1, -1, -1], [1, -1, -1]]

    eye_columns = np.eye(n, dtype=int)[:, labels]
    full_panel = np.column_stack((b, s))
    full_target = np.column_stack((b @ w, n * eye_columns))
    np.testing.assert_array_equal(endpoint @ full_panel, full_target)
    assert np.any(endpoint @ endpoint - target)
    np.testing.assert_array_equal((endpoint @ endpoint - target)[:, labels], 0)
    np.testing.assert_array_equal((endpoint @ endpoint - target) @ full_panel, 0)
    keys = np.column_stack((full_panel[free, 1:], np.diag(start)[free]))
    counts = Counter(map(tuple, keys))
    assert len(counts) == 32 and min(counts.values()) == 4

    frozen = start.copy()
    frozen[:, labels] = s
    frozen[labels, :] = s.T
    residual = full_target - frozen @ full_panel
    np.testing.assert_array_equal(residual[labels], 0)
    k = residual[free]
    t = full_panel[free]
    np.testing.assert_array_equal(t.T @ k, k.T @ t)
    assert np.any(k[:, :2]) and np.any(k[:, 2:])
    assert np.all(k % 2 == 0)
    parity = (k // 2) % 2
    assert np.any(parity) and np.all(parity == parity[:, :1])
    assert Matrix(t.T @ t).rank() == t.shape[1]

    # Verify the rational correction through integer numerator identities.
    gram = Matrix(t.T @ t)
    denominator = int(gram.det())
    dual_numerator = t.astype(object) @ np.array(gram.adjugate(), dtype=object)
    linear = k @ dual_numerator.T
    correction = (denominator * (linear + linear.T)
                  - dual_numerator @ (t.T @ k) @ dual_numerator.T)
    np.testing.assert_array_equal(correction, correction.T)
    np.testing.assert_array_equal(correction @ t, denominator**2 * k.astype(object))
