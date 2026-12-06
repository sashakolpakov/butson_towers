from itertools import combinations

import numpy as np

from theory.code.dyadic_modular_orders import symmetric_paley
from theory.code.finite_mod128 import paley_exponents


def gram(phases):
    real = np.array([1, 0, -1, 0], dtype=np.int64)[phases]
    imag = np.array([0, 1, 0, -1], dtype=np.int64)[phases]
    return real @ real.T + imag @ imag.T, imag @ real.T - real @ imag.T


def walsh(n):
    return np.array([[2 * ((i & j).bit_count() % 2) for j in range(n)] for i in range(n)], dtype=np.int8)


def matching_panel(group_order, matching):
    """A planar group matching, lifted along the internal Walsh column zero."""
    g = len(group_order)
    endpoints = {v for edge in matching for v in edge}
    leftover = [v for v in range(g) if v not in endpoints]
    groups = matching + list(zip(leftover[::2], leftover[1::2]))
    K = paley_exponents(5).astype(int)
    K[K == 3] = -1
    u = len(K)
    result = []
    for sigma in (1, -1):
        signs = np.where(sigma * K == -1, 2, 0)
        p = signs.copy()
        np.fill_diagonal(p, 1)
        for tau in (1, -1):
            panel = np.empty((g, 2*u), dtype=np.int8)
            for s, (i, j) in enumerate(groups):
                panel[i] = np.r_[p[s], signs[s]]
                panel[j] = (np.r_[signs[s], p[s]] + (2 if tau == -1 else 0)) % 4
            lifted = (panel[:, None, :, None] + group_order[None, :, None, :]) % 4
            if (sigma, tau) == (1, -1):
                for s, (_, j) in enumerate(matching):
                    left = lifted[j, :, s, 0].copy()
                    lifted[j, :, s, 0] = lifted[j, :, u+s, 0]
                    lifted[j, :, u+s, 0] = left
            result.append(lifted.reshape(g*g, -1))
    return np.hstack(result)


def test_repeated_heads_with_grouped_active_markers():
    a, b, g = 6, 65536, 4
    k, Q = g*g, 8
    width = a + b
    patterns = [0, 21, 42, 0, 1, 32, 3, 63, 63, 63, 9, 0, 13, 14, 15, 63]
    signs = np.array([[1 - 2*((mask >> r) & 1) for r in range(a)] for mask in patterns])
    heads = np.where(signs == 1, 0, 2)
    small = paley_exponents(5)
    conference = np.where(small == 3, -1, small).astype(int)
    donor = np.array([2*((np.arange(b//2) >> r) & 1) for r in range(a)], dtype=np.int8)
    sites = {mask: np.arange(mask, b//2, 2**a) for mask in range(2**a)}
    corrections = [z for block in sites.values() for z in block[:2*a]]
    reserved = set(corrections)
    marker = []
    tail = np.tile(np.array([0, 2], dtype=np.int8), (k, b//2))
    next_marker = [2*a] * 2**a
    for j, (mask, word) in enumerate(zip(patterns, signs)):
        marker.append(sites[mask][next_marker[mask]])
        next_marker[mask] += 1
        reserved.add(marker[-1])
        target = (word @ conference - word) // 2
        count = 2*a - mask.bit_count()
        offsets = [0] * 2**a
        for i in range(count):
            label = sum(int(i >= (count + h)//2) << r for r, h in enumerate(target))
            tail[j, 2*sites[label][offsets[label]]] = 2
            offsets[label] += 1
    available = iter(sorted(set(range(b//2)) - reserved))

    def install(phases, locations=None):
        if locations is None:
            locations = np.fromiter(available, dtype=int, count=phases.shape[1])
        tail[:, 2*locations] = phases
        tail[:, 2*locations + 1] = (phases + 2) % 4

    # The symplectic form on two bits interchanges their roles in the ordinary dot product.
    outer = walsh(4)[[0, 2, 1, 3]]
    inner = walsh(g)
    labels = list(np.ndindex(g, g))
    columns = list(np.ndindex(g, g, g))
    Z = np.array([[(outer[s, v] + inner[r, z]) % 4 for v, _, z in columns] for s, r in labels])
    marked = {columns.index((s, r, 0)): marker[j] for j, (s, r) in enumerate(labels)}
    locations = np.array([marked[j] if j in marked else next(available) for j in range(g**3)])
    install(Z, locations)
    tail[np.arange(k), 2*np.array(marker)] = 1
    measured = tail[:, np.column_stack((2*locations, 2*locations+1)).ravel()]
    real, imag = gram(measured)
    group_sign = (1-outer).repeat(g, axis=0).repeat(g, axis=1)
    expected = -2 * group_sign.astype(int)
    np.fill_diagonal(expected, 2*g**3)
    np.testing.assert_array_equal(real, expected)
    assert not imag.any()

    # The three negative group edges form a triangle, one matching per edge.
    edges = [(i, j) for i, j in combinations(range(g), 2) if outer[i, j] == 2]
    assert len(edges) == 3
    A0 = g**3
    for edge in edges:
        packet = matching_panel(inner, [edge])
        install(packet)
        A0 += packet.shape[1]
    x = np.column_stack((heads, tail[:, 2*np.array(corrections)])) // 2
    assert np.all(x.sum(axis=1) == 2*a)
    wk = walsh(k)
    for column in x.T:
        packet = (wk + column[:, None]) % 4
        packet[:, 0] = 0
        install(packet)
        A0 += k
    real, imag = gram(np.column_stack((heads, tail)))
    T = width//2 - A0 - 1
    assert np.all(real[~np.eye(k, dtype=bool)] == 2*T) and not imag.any()

    # Here the grid fill uses both orders 16 and 24, plus order 30 for the residue.
    u0 = 30
    j = next(i for i in range(Q//2) if (T-i*u0) % Q == 0)
    n, r = divmod(T-j*u0, k)
    assert j > 0 and r == 8 and n > 1
    complex_donor = (1-paley_exponents(29)[:k]) % 4
    complex_donor = (complex_donor - complex_donor[:, :1]) % 4
    install(np.tile(complex_donor[:, 1:], (1, j)))
    install(np.tile(wk[:, 1:], (1, n-1)))
    order24 = np.array([[0 if row >> c & 1 else 2 for c in range(1, 24)] for row in symmetric_paley(23)[:k]])
    install(order24)
    old = np.column_stack(((1-small) % 4, donor.repeat(2, axis=1)))
    rows = np.vstack((old, np.column_stack((heads, tail))))
    real, imag = gram(rows)
    np.testing.assert_array_equal(real, width * np.eye(a+k, dtype=np.int64))
    assert not imag.any()
