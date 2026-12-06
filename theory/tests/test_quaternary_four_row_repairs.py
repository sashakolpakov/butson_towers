"""Exhaust the ten-edge flows with integer arithmetic in real and imaginary parts."""

from collections import Counter
from itertools import combinations

import numpy as np


def test_complete_flow_and_repair_counts():
    edges = list(combinations(range(5), 2))
    incidence = np.zeros((5, 10), dtype=np.int32)
    for column, (tail, head) in enumerate(edges):
        incidence[tail, column] = 1
        incidence[head, column] = -1
    assert np.array_equal(incidence @ incidence.T, 5 * np.eye(5, dtype=int) - 1)
    projection = 5 * np.eye(10, dtype=np.int32) - incidence.T @ incidence
    real_units = np.array([1, 0, -1, 0], dtype=np.int32)
    imag_units = np.array([0, 1, 0, -1], dtype=np.int32)
    eligible_counts = Counter()
    flow_words = set()
    for start in range(0, 4**9, 4096):
        codes = np.arange(start, start + 4096)
        words = np.zeros((len(codes), 10), dtype=np.uint8)
        for column in range(1, 10):
            words[:, column] = (codes >> (2 * (column - 1))) & 3
        real, imag = real_units[words], imag_units[words]
        flow = np.all(real @ incidence.T == 0, axis=1)
        flow &= np.all(imag @ incidence.T == 0, axis=1)
        flow_words.update(map(tuple, words[flow].tolist()))
        x, y = real @ projection, imag @ projection
        assert not np.any(np.all((x == 0) & (y == 0), axis=1))
        # Divide projectively by x[:,0]+i*y[:,0] without making any fractions.
        x0, y0 = x[:, :1], y[:, :1]
        match = ((x == x0) & (y == y0), (x == -y0) & (y == x0),
                 (x == -x0) & (y == -y0), (x == y0) & (y == -x0))
        keep = np.all(np.logical_or.reduce(match), axis=1) & ((x0 != 0) | (y0 != 0))[:, 0]
        phases = match[1][keep] + 2 * match[2][keep] + 3 * match[3][keep]
        eligible_counts.update(map(tuple, phases.tolist()))

    assert set(eligible_counts) == flow_words
    assert Counter((sum(e % 2 for e in h), n) for h, n in eligible_counts.items()) == {
        (0, 1): 12, (3, 1): 42, (4, 1): 36, (5, 26): 12, (6, 1): 24, (7, 1): 18,
    }

    flows = sorted(flow_words)
    entries = np.asarray(flows)
    real, imag = real_units[entries], imag_units[entries]
    gram_real = real @ real.T + imag @ imag.T
    gram_imag = imag @ real.T - real @ imag.T
    adjacent = (gram_real == 0) & (gram_imag == 0)
    repair_counts = Counter()
    frozen = []

    def bases(chosen, available):
        if len(chosen) == 6:
            r, s = real[chosen], imag[chosen]
            residual = 10 * np.eye(10, dtype=int) - r.T @ r - s.T @ s
            assert np.array_equal(residual, 2 * incidence.T @ incidence)
            assert np.array_equal(r.T @ s, s.T @ r)
            count = sum(eligible_counts[flows[i]] > 1 for i in chosen)
            repair_counts[count] += 1
            if not count:
                frozen.append(chosen)
            return
        if len(chosen) + len(available) < 6:
            return
        for position, index in enumerate(available):
            suffix = available[position + 1:]
            bases(chosen + [index], suffix[adjacent[index, suffix]])

    bases([], np.arange(len(flows)))
    assert repair_counts == {0: 20, 2: 30, 6: 2}

    # Recompute four-row eligibility from the physical Gram, independently of
    # the edge-flow projection. Split the ten sites to share exact pair sums.
    def half_words(width, dephase):
        size = 4**(width - int(dephase))
        phases = np.zeros((size, width), dtype=np.uint8)
        for j in range(int(dephase), width):
            phases[:, j] = (np.arange(size) >> (2 * (j - int(dephase)))) & 3
        return real_units[phases], imag_units[phases]

    left_real, left_imag = half_words(5, True)
    right_real, right_imag = half_words(5, False)

    def half_scores(start, word_real, word_imag):
        r, s = real[:, start:start + 5], imag[:, start:start + 5]
        return (r @ word_real.T + s @ word_imag.T,
                r @ word_imag.T - s @ word_real.T)

    a, b = half_scores(0, left_real, left_imag)
    c, d = half_scores(5, right_real, right_imag)
    eligible = [np.packbits((a[i, :, None] + c[i, None, :] == 0)
                            & (b[i, :, None] + d[i, None, :] == 0))
                for i in range(len(flows))]
    for basis in frozen:
        successful_pairs = 0
        for retained in combinations(basis, 4):
            samples = np.flatnonzero(np.unpackbits(np.bitwise_and.reduce(
                [eligible[i] for i in retained])))
            left, right = np.divmod(samples, len(right_real))
            x = np.column_stack((left_real[left], right_real[right]))
            y = np.column_stack((left_imag[left], right_imag[right]))
            neighbors = (x @ x.T + y @ y.T == 0) & (x @ y.T == y @ x.T)
            successful_pairs += int(np.any(neighbors.sum(axis=1) >= 2))
        assert successful_pairs == 3


def test_prime_divisors_of_two_row_differences():
    from itertools import product

    differences = list(product((-1, 0, 1), repeat=2))

    def multiply(first, second):
        a, b = first
        c, d = second
        return a * c - b * d, a * d + b * c

    norms = set()
    for a, b, c, d in product(differences, repeat=4):
        u, v = multiply(a, d)
        x, y = multiply(b, c)
        norms.add((u - x) ** 2 + (v - y) ** 2)
    assert norms == {0, 1, 2, 4, 5, 8, 9, 10, 16}


def test_gaussian_eight_lattice_obstruction_construction():
    chain = np.array([[2, 0, -2, 0, 0, 0, 0, 0],
                      [-2, 0, 0, 0, -2, 0, 0, 0],
                      [0, 0, 0, 0, 2, 0, 0, -2],
                      [1, -1, 1, -1, -1, 1, -1, 1]])
    triangles = np.array([chain[0], chain[1],
                          [0, 0, 0, 0, 0, 0, -2, -2],
                          [-1, -1, -1, -1, 1, 1, 1, 1]])
    chain_edges = np.array([chain[start:end].sum(axis=0)
                            for start in range(4) for end in range(start + 1, 5)])
    tri_edges = np.array([triangles[0], triangles[1], -triangles[:2].sum(axis=0),
                          triangles[2], triangles[3], -triangles[2:].sum(axis=0)])
    assert np.all(tri_edges[:3].sum(axis=0) == 0)
    for edges, coefficient in [(chain_edges, 5), (tri_edges, 3)]:
        assert np.all(np.sum(edges**2, axis=1) == 8)
        assert np.all((edges % 2) == ((edges[:, :1]) % 2))
        assert np.all(edges.sum(axis=1) % 4 == 0)
        x, y = edges[:, ::2], edges[:, 1::2]
        assert np.array_equal(x.T @ x + y.T @ y, 4 * coefficient * np.eye(4))
        assert np.array_equal(x.T @ y, y.T @ x)
    for a, b in [(4, 1), (3, 2), (2, 3)]:
        m = 3 * a + 5 * b
        edges = np.vstack([tri_edges] * a + [chain_edges] * b)
        x, y = edges[:, ::2], edges[:, 1::2]
        real, imag = x @ x.T + y @ y.T, x @ y.T - y @ x.T
        assert np.all(real % 4 == 0) and np.all(imag % 4 == 0)
        real //= 2
        imag //= 2
        assert np.all(real.diagonal() == 4)
        assert np.array_equal(real @ real - imag @ imag, 2 * m * real)
        assert np.array_equal(real @ imag + imag @ real, 2 * m * imag)
        assert np.all(real[:, :3].sum(axis=1) == 0)
        assert np.all(imag[:, :3].sum(axis=1) == 0)
