"""Exact tensor and deleted-layer identities in a bounded Paley example."""

import numpy as np
import pytest


def test_complete_layers_and_singular_action():
    h, q, b = 4, 4, 12
    two = np.eye(2, dtype=np.int64)
    swap = np.array([[0, 1], [1, 0]], dtype=np.int64)
    phase = np.diag([1, -1])
    high = np.kron(swap, two)
    sparse = np.kron(phase, swap)
    dense = np.kron(phase, phase)
    empty = np.kron(swap, swap)

    # The form pairs the two binary coordinates in opposite order.
    def alternating(i, j):
        return ((i & 1)*(j >> 1) + (i >> 1)*(j & 1)) % 2

    hq = np.array([[(-1)**alternating(i, j) for j in range(q)] for i in range(q)])
    parts = []
    for g in range(q):
        part = np.zeros_like(hq)
        for i in range(q):
            part[i, i ^ g] = (-1)**alternating(i, g)
        assert np.array_equal(part, part.T)
        assert np.array_equal(part @ part, np.eye(q))
        for other in parts:
            assert np.array_equal(part @ other, other @ part)
            assert not np.any(part * other)
        parts.append(part)
    assert np.array_equal(sum(parts), hq)
    assert np.array_equal(hq @ hq, q*np.eye(q))

    skew = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                     [-1, -1, 0, 1], [-1, 1, -1, 0]])
    reverser = np.eye(h, dtype=np.int64)[[0, 1, 3, 2]]
    reverser[0] *= -1
    hh = (np.eye(h, dtype=np.int64) + skew) @ reverser
    m = (np.kron(np.kron(high, hq), hh) + np.kron(np.kron(dense, hq), skew))
    low = np.kron(np.kron(sparse, np.eye(q, dtype=np.int64)), hh)
    nu = q*(h + h-1)
    assert np.array_equal(m @ m.T, nu*np.eye(len(m)))
    assert np.array_equal(low @ low.T, h*np.eye(len(m)))
    assert np.all(m @ low.T + low @ m.T == 0)
    assert np.all(m.T @ low + low.T @ m == 0)
    n = b*nu+h

    # Symmetric Paley order 12; these four deleted indices have a
    # Hadamard principal corner, giving an exact common bank scale.
    conference = np.ones((6, 6), dtype=np.int64)
    conference[0, 0] = 0
    for i in range(5):
        for j in range(5):
            conference[i+1, j+1] = [0, 1, -1, -1, 1][(i-j) % 5]
    plus = conference + np.eye(6, dtype=np.int64)
    minus = conference - np.eye(6, dtype=np.int64)
    hb = np.block([[plus, minus], [minus, -plus]])
    removed = [0, 1, 6, 7]
    kept = [i for i in range(b) if i not in removed]
    gmat = hb[np.ix_(kept, kept)]
    tmat = hb[np.ix_(kept, removed)]
    corner = hb[np.ix_(removed, removed)]
    assert np.array_equal(tmat.T @ tmat, (b-q)*np.eye(q))
    assert np.array_equal(gmat @ tmat, -tmat @ corner)
    assert np.array_equal(gmat @ gmat + tmat @ tmat.T, b*np.eye(b-q))

    retained = np.kron(m, gmat) + np.kron(low, np.eye(b-q, dtype=np.int64))
    fill = np.zeros_like(retained)
    for j, part in enumerate(parts):
        outside = np.kron(np.kron(dense, part), np.eye(h, dtype=np.int64))
        fill += np.kron(outside, np.outer(tmat[:, j], tmat[:, j]))
    id_outer = np.eye(len(m), dtype=np.int64)
    # T Tᵀ/(b−q) is the orthogonal projector onto the lost directions.
    compressed = np.kron(id_outer, tmat @ tmat.T)
    assert np.array_equal(fill @ fill.T, (b-q)*compressed)
    assert np.array_equal(fill.T @ fill, (b-q)*compressed)
    assert np.array_equal(retained @ retained.T, n*np.eye(len(retained)) - nu*compressed)
    assert np.array_equal(retained.T @ retained, n*np.eye(len(retained)) - nu*compressed)
    assert np.array_equal(retained @ compressed, compressed @ retained)

    ones = np.ones((h, h), dtype=np.int64)
    hq_off = hq - np.diag(np.diag(hq))
    g_off = gmat - np.diag(np.diag(gmat))
    holes = (np.kron(np.kron(empty, hq), np.kron(ones, gmat))
             + np.kron(np.kron(sparse, hq_off), np.kron(ones, gmat))
             + np.kron(np.kron(sparse, np.eye(q, dtype=np.int64)), np.kron(ones, g_off)))
    assert np.array_equal(np.abs(fill) + np.abs(holes), retained == 0)
    assert np.all(np.abs(retained + fill + holes) == 1)


def test_mean_of_smallest_squared_singular_values_meets_crop_bound():
    # A Hadamard corner in the Walsh matrix makes the trace bound an equality.
    size = 16
    parent = np.array([[(-1)**((i & j).bit_count()) for j in range(size)]
                       for i in range(size)], dtype=np.int64)
    n, e = 12, 4
    retained = parent[e:, e:]
    deleted = parent[e:, :e]
    residual = retained @ retained.T - n*np.eye(n, dtype=np.int64)
    assert np.array_equal(deleted.T @ deleted, n*np.eye(e))
    assert np.array_equal(residual + deleted @ deleted.T, e*np.eye(n))
    # On the e-dimensional column space the squared singular value is e;
    # the preceding identity gives n+e on its orthogonal complement.
    assert np.array_equal(retained @ retained.T @ deleted, e*deleted)


def tensor_list(factors):
    result = np.array([[1]], dtype=np.int64)
    for factor in factors:
        result = np.kron(result, factor)
    return result


@pytest.mark.parametrize("q", [4, 8, 16])
def test_commuting_weighing_masks_and_all_odd_layer_counts(q):
    order_bits = q.bit_length()-1
    f = np.array([[1, 1], [1, -1]], dtype=np.int64)
    jmat = np.array([[0, 1], [-1, 0]], dtype=np.int64)
    eye2 = np.eye(2, dtype=np.int64)
    twist = tensor_list([jmat] + [eye2]*(order_bits-2) + [jmat])
    hq = tensor_list([f]*order_bits) @ twist
    generators = [tensor_list([f]*(i-1) + [jmat] + [eye2]*(order_bits-i))
                  for i in range(2, order_bits+1)]
    assert np.array_equal(hq, hq.T)
    assert np.array_equal(hq @ hq, q*np.eye(q))

    skew = np.array([[0, 1, 1, 1], [-1, 0, 1, -1],
                     [-1, -1, 0, 1], [-1, 1, -1, 0]])
    reverse = np.eye(4, dtype=np.int64)[[0, 1, 3, 2]]
    reverse[0] *= -1
    full_h = (np.eye(4, dtype=np.int64)+skew) @ reverse
    high = np.kron(hq, full_h)
    sparse = np.kron(np.eye(q, dtype=np.int64), full_h)
    for k in range(1, q, 2):
        j = q-k
        base = (j % 2)*np.eye(q, dtype=np.int64)
        for bit, generator in enumerate(generators, 1):
            if (j >> bit) & 1:
                base += generator
        block = base @ twist
        assert np.array_equal(block, block.T)
        assert np.array_equal(block @ block, j*np.eye(q))
        assert np.array_equal(block @ hq, hq @ block)
        missing_shifts = np.flatnonzero(block[0] == 0)
        assert len(missing_shifts) == k
        holes = np.zeros_like(block)
        for shift in missing_shifts:
            holes[np.arange(q), np.arange(q) ^ shift] = 1
        assert np.array_equal(holes, block == 0)

        dense = np.kron(hq, skew) + np.kron(block, np.eye(4, dtype=np.int64))
        assert np.array_equal(np.abs(dense)+np.kron(holes, np.eye(4)), np.ones_like(dense))
        assert np.array_equal(dense @ dense.T, (4*q-k)*np.eye(4*q))
        assert np.array_equal(dense.T @ dense, (4*q-k)*np.eye(4*q))
        for other in (high, sparse):
            assert np.array_equal(dense @ other.T, other @ dense.T)
            assert np.array_equal(dense.T @ other, other.T @ dense)


def test_arbitrary_odd_k_allocation_and_grid_free_rounding():
    from math import gcd

    q, h, b, k, r = 8, 28, 2048, 5, 1 << 32
    g, a, r0, t = r*h, h*b, r//q, b-k
    p0 = 1 << (2*b*q-1).bit_length()
    assert gcd(b*k, h//4) == 1
    for e in (g, g+4, 2*g-4, 3*g-4):
        n = g*t-e
        assert n % 4 == 0 and t % 2 == 1
        assert g*(t-2) < n+g <= g*t  # t is the first odd integer at or above b*+1
        assert g <= e < 3*g and r*a-n == g*k+e
        delta = (r0-3)*q*a-n
        u = next(u for u in range(2*b*q) if (delta-(q*a-h)*u) % (8*q*b) == 0)
        remaining = (delta-(q*a-h)*u)//b
        w = next(w for w in range(k*p0//(4*q)) if (remaining-q*h*w) % (k*p0) == 0)
        x = (remaining-q*h*w)//k
        assert 0 <= w < p0//4 and w % 2 == 0
        assert 0 <= x < r0//4 and x % p0 == 0
        assert not (x & u) and not (x & w)
        z = r0-3-u-w-x
        assert n == q*a*z + (q*h-k)*b*x + h*u
