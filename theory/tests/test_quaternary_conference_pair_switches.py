from itertools import combinations

import numpy as np
import pytest

from theory.code.dyadic_modular_orders import symmetric_paley
from theory.code.finite_mod128 import paley_exponents


def gram(phases):
    real = np.array([1, 0, -1, 0], dtype=np.int64)[phases]
    imag = np.array([0, 1, 0, -1], dtype=np.int64)[phases]
    return real @ real.T + imag @ imag.T, imag @ real.T - real @ imag.T


def conference_packet(field_order):
    p = (1 - paley_exponents(field_order)) % 4   # K+iI
    r = np.where(p == 1, 0, p)                  # K+I
    return (p[:, :, None] + r[:, None, :]) % 4


def switch(packet, i, j):
    packet[j, i, j], packet[j, j, i] = packet[j, j, i], packet[j, i, j]


@pytest.mark.parametrize("field_order", [5, 13])
def test_isolated_and_simultaneous_pair_switches(field_order):
    base = conference_packet(field_order)
    u = field_order + 1
    pairs = list(combinations(range(u), 2))
    for switches in ([], [pairs[0]], pairs[1::3], pairs):
        packet = base.copy()
        expected = 2 * u**2 * np.eye(u, dtype=np.int64)
        for i, j in switches:
            switch(packet, i, j)
            expected[i, j] = expected[j, i] = 4
        physical_pairs = np.stack((packet, (packet + 2) % 4), axis=-1)
        real, imag = gram(physical_pairs.reshape(u, -1))
        np.testing.assert_array_equal(real, expected)
        assert not imag.any()


@pytest.mark.parametrize("field_order,k", [(5, 11), (13, 23)])
def test_signed_sparse_graph_with_matching_packets(field_order, k):
    u = field_order + 1
    conference = paley_exponents(field_order).astype(int)
    conference[conference == 3] = -1
    # Overlapping disjoint matchings are needed; a repeated edge models weight two.
    edges = [(i, j, (-1) ** (i + j)) for i, j in combinations(range(k), 2)
             if j - i in (1, 4) and i != 2]
    edges.append((0, 1, -1))
    matchings = []
    for i, j, sign in edges:
        for vertices, matching in matchings:
            if i not in vertices and j not in vertices:
                vertices.update((i, j))
                matching.append((i, j, sign))
                break
        else:
            matchings.append(({i, j}, [(i, j, sign)]))

    baseline_packets, switched_packets = [], []
    for vertices, matching in matchings:
        pairs = [(i, j) for i, j, _ in matching]
        unused = sorted(set(range(k)) - vertices)
        pairs.extend((unused[s], unused[s+1] if s+1 < len(unused) else None)
                     for s in range(0, len(unused), 2))
        assert len(pairs) == (k + 1) // 2 <= u
        for sigma in (1, -1):
            signs = np.where(sigma * conference == -1, 2, 0)
            p = signs.copy()
            np.fill_diagonal(p, 1)
            for tau in (1, -1):
                panel = np.empty((k, 2*u), dtype=np.int8)
                for s, (i, j) in enumerate(pairs):
                    panel[i] = np.r_[p[s], signs[s]]
                    if j is not None:
                        panel[j] = (np.r_[signs[s], p[s]] + (2 if tau == -1 else 0)) % 4
                baseline_packets.append(panel.copy())
                if sigma == 1:
                    for s, (_, j, sign) in enumerate(matching):
                        if sign == tau:
                            panel[j, [s, u+s]] = panel[j, [u+s, s]]
                switched_packets.append(panel)

    for packets, apply_edges in [(baseline_packets, False), (switched_packets, True)]:
        phases = np.hstack(packets)
        physical = np.stack((phases, (phases + 2) % 4), axis=-1).reshape(k, -1)
        real, imag = gram(physical)
        expected = physical.shape[1] * np.eye(k, dtype=np.int64)
        if apply_edges:
            for i, j, sign in edges:
                expected[i, j] += 4 * sign
                expected[j, i] += 4 * sign
        np.testing.assert_array_equal(real, expected)
        assert not imag.any()


@pytest.mark.parametrize("equal_weight", [False, True])
def test_complete_one_position_recipe_with_repeated_heads(equal_weight):
    a, b, ell = 6, 65536, 7
    width = a + b
    # Six independent coordinate characters of W_32768; every pattern occurs 512 times.
    native = np.array([2 * ((np.arange(b // 2) >> r) & 1) for r in range(a)], dtype=np.int8)
    p = paley_exponents(5)
    conference = np.where(p == 3, -1, p).astype(int)
    head_words = np.array([[1 - 2 * ((mask >> r) & 1) for r in range(a)]
                           for mask in [0, 37, 37, 63, 1, 42, 0]], dtype=int)
    bank = 2 * a if equal_weight else 4 * a + 1
    pairs = {mask: np.arange(mask, b // 2, 2**a) for mask in range(2**a)}
    marker_offsets = [bank] * 2**a
    reserved = set(j for positions in pairs.values() for j in positions[:bank])
    tail = np.tile(np.array([0, 2], dtype=np.int8), (ell, b // 2))

    for j, word in enumerate(head_words):
        mask = sum((value == -1) << r for r, value in enumerate(word))
        marker = pairs[mask][marker_offsets[mask]]
        marker_offsets[mask] += 1
        reserved.add(marker)
        tail[j, 2 * marker] = 1
        target = (word @ conference - word) // 2
        used = 2 * a - mask.bit_count() if equal_weight else 4 * a + mask.bit_count() % 2
        offsets = [0] * 2**a
        for k in range(used):
            signs = np.where(k < (used + target) // 2, 1, -1)
            label = sum((value == -1) << r for r, value in enumerate(signs))
            tail[j, 2 * pairs[label][offsets[label]]] = 2
            offsets[label] += 1

    heads = np.where(head_words == 1, 0, 2)
    sign_baseline = np.column_stack((heads, np.where(tail == 1, 0, tail)))
    distances = np.count_nonzero(sign_baseline[:, None] != sign_baseline[None, :], axis=2)
    assert not (distances % 2).any()
    available = np.array(sorted(set(range(b // 2)) - reserved))
    remaining = iter(available)

    def install(phases):
        positions = np.fromiter(remaining, dtype=int, count=phases.shape[1])
        tail[:, 2 * positions] = phases
        tail[:, 2 * positions + 1] = (phases + 2) % 4

    walsh = np.array([[2 * ((i & j).bit_count() % 2) for j in range(8)] for i in range(ell)])
    if equal_weight:
        sites = list(range(a)) + [a + 2*z for group in pairs.values() for z in group[:bank]]
        bits = sign_baseline[:, sites] // 2
        assert np.all(bits.sum(axis=1) == 2*a)
        for column in bits.T:
            phases = (walsh + column[:, None]) % 4
            phases[:, 0] = 0
            install(phases)
        S = (width - 2) // 2 - len(sites) * 8
        real, imag = gram(np.column_stack((heads, tail)))
        assert np.all(real[~np.eye(ell, dtype=bool)] == 2*S) and not imag.any()
        donor = (1 - paley_exponents(9)[:ell]) % 4
        donor = (donor - donor[:, :1]) % 4
    else:
        packet = conference_packet(9)[:ell]
        L = 5 * a + 3
        T = (width - 2) // 2 - L * 10**2
        delta = (-T) % 4
        assert delta in (0, 2) and (distances.max() + delta) // 2 <= L
        for n in range(L):
            switched = packet.copy()
            for i, j in combinations(range(ell), 2):
                if n < (distances[i, j] + delta) // 2:
                    switch(switched, i, j)
            install(switched.reshape(ell, -1))
        S = T + delta
        donor = np.array([[0 if word >> j & 1 else 2 for j in range(12)]
                          for word in symmetric_paley(11)[:ell]])

    v = donor.shape[1]
    n2 = next(n for n in range(1, 9) if (S - v * n) % 8 == 0)
    n1 = (S - v * n2) // 8
    install(np.tile(walsh[:, 1:], (1, n1)))
    install(np.tile(donor[:, 1:], (1, n2)))
    old = np.column_stack(((1 - p) % 4, native.repeat(2, axis=1)))
    rows = np.vstack((old, np.column_stack((heads, tail))))
    real, imag = gram(rows)
    np.testing.assert_array_equal(real, width * np.eye(a + ell, dtype=np.int64))
    assert not imag.any()
