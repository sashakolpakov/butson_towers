"""Exact Grams of the four-row border on split Szekeres words."""

from itertools import product

import numpy as np
import pytest

from search.code.quotient_campaign_native.finitefield_helpers import Field


def test_displacement_repairs_preserve_other_lags_and_the_sum():
    # Work directly on the multiplicative cycle, without a dense field table.
    q = 4003
    h = (q - 1) // 2
    squares = [pow(4, i, q) for i in range(h)]
    assert len(set(squares)) == h
    b = np.array([1 if pow(x + 1, h, q) == 1 else -1 for x in squares])
    word = (b + np.roll(b, -8)) // 2
    support = abs(word)
    lags = (1, 3)

    def measurements():
        return [word.sum(), *(word @ np.roll(word, t) for t in lags)]

    for lag in lags:
        for direction in (-1, 1):
            active = word == 1
            neutral = word == -1
            neighbors = (0, 1, -1, 3, -3)
            for t in neighbors[1:]:
                shifted = np.roll(word, -t)
                active &= shifted == (-direction if t == lag else 0)
                neutral &= shifted == 0
            x = int(np.flatnonzero(active)[0])
            forbidden = {(x + s - t) % h for s in neighbors for t in neighbors}
            y = next(int(y) for y in np.flatnonzero(neutral) if y not in forbidden)
            expected = measurements()
            expected[1 + lags.index(lag)] += 2 * direction
            word[[x, y]] *= -1
            assert measurements() == expected
            assert np.array_equal(abs(word), support)


def split_words(q, shift):
    field = Field(q)
    h = (q-1)//2
    for generator in sorted(field.squares):
        cycle = [1]
        current = generator
        while current != 1:
            cycle.append(current)
            current = field.mul(current, generator)
        if len(cycle) == h:
            break
    assert set(cycle) == field.squares
    chi = np.array([0] + [1 if x in field.squares else -1 for x in range(1, q)])
    minus_one = int(np.flatnonzero(field.add[1] == 0)[0])
    p = chi[field.add[cycle, minus_one]]
    b = chi[field.add[cycle, 1]]
    translated = np.roll(b, shift)
    plus, minus = (b+translated)//2, (b-translated)//2
    delta = np.zeros(h, dtype=np.int64)
    delta[0] = 1
    u = np.array([p, 0*delta, plus, minus])
    v = np.array([delta, p+delta, minus, plus])
    assert np.all(abs(u)+abs(v) == 1)
    return u, v


def correlations(rows):
    return np.array([np.sum(rows*np.roll(rows, -t, axis=1))
                     for t in range(rows.shape[1])])


def doubly_split_words(q):
    old, _ = split_words(q, 1)
    p, b = old[0], old[2] + old[3]
    h = len(p)
    square = 2 * np.arange(h) % h
    u = np.array([(p + p[square]) // 2, (p - p[square]) // 2,
                  (b + b[square]) // 2, (b - b[square]) // 2])
    v = u[[1, 0, 3, 2]].copy()
    v[:2, 0] += 1
    return u, v


@pytest.mark.parametrize(("q", "tables"), [
    (19, [(-3, -1, 1), (-1, -2, 0), (0, 0, 0), (-1, -1, 1)]),
    (31, [(-3, -1, -2, 0, 1), (-1, -2, 1, 1, 0),
          (0, -1, -1, 1, -1), (-1, 0, 0, 0, 2)]),
    (43, [(-5, -1, 1), (-1, -2, 0), (-2, 0, 2), (-1, -1, -1)]),
])
def test_doubly_split_words_lift_exact_quotient_grams(q, tables):
    u, v = doubly_split_words(q)
    h = (q - 1) // 2
    delta = np.eye(1, h, dtype=np.int64)[0]
    assert np.array_equal(correlations(u), q * delta - 2)
    assert np.array_equal(correlations(v), (q + 2) * delta - 2)
    assert np.all(abs(u) + abs(v) == 1)

    tables = np.array(tables)
    d = tables.shape[1]
    assert np.array_equal(correlations(tables), q * delta[:d])
    cells = np.arange(h) % d
    for row, target in zip(v, tables):
        for cell, total in enumerate(target):
            indices = np.flatnonzero((row != 0) & (cells == cell))
            assert abs(total) <= len(indices) and (len(indices) + total) % 2 == 0
            row[indices] = -1
            row[indices[:(len(indices) + total) // 2]] = 1
            assert row[indices].sum() == total
    residual = correlations(v) - q * delta
    assert np.all(residual.reshape(-1, d).sum(axis=0) == 0)
    layers = np.stack((u + v, u - v), axis=1)[[2, 0, 1, 3]]
    layers[0] *= -1
    assert np.array_equal(layers.sum(axis=(1, 2)), [2, 0, 0, 0])
    matrix = bordered_matrix(layers)
    assert np.all(abs(matrix) == 1)

    even = np.tile(np.eye(h, dtype=np.int64), (2, 1))
    membership = np.eye(d, dtype=np.int64)[cells]
    odd = np.vstack((membership, -membership))
    inner = np.column_stack((even, odd))
    assert np.array_equal(inner.T @ inner, np.diag([2] * h + [2 * h // d] * d))
    basis = np.zeros((4 * q, 4 + 4 * (h + d)), dtype=np.int64)
    basis[:4, :4] = np.eye(4, dtype=np.int64)
    basis[4:, 4:] = np.kron(np.eye(4, dtype=np.int64), inner)
    for gram in (matrix @ matrix.T, matrix.T @ matrix):
        assert np.array_equal(gram @ basis, 4 * q * basis)


@pytest.mark.parametrize(("q", "sums"), [
    (19, [-3, -3, 0, -1]), (31, [-5, -1, -2, 1]), (43, [-5, -3, 0, -3])
])
def test_full_support_dyadic_lift_in_physical_coordinates(q, sums):
    # Keep the integer augmentations fixed while solving successive binary
    # linear systems for the entire Gram. No Fourier decomposition is used.
    _, initial = doubly_split_words(q)
    h = (q - 1) // 2
    powers = q * np.eye(1, h, dtype=np.int64)[0]
    rows = initial.copy()
    rows[:, 0] += sums - rows.sum(axis=1)
    moves = list(product(range(4), range(1, h)))
    assert np.all((rows - initial) % 2 == 0)
    assert np.all((powers - correlations(rows)) % 2 == 0)
    for exponent in range(1, 7):
        step = 2 ** exponent

        def pack(change):
            return sum(int(bit % 2) << i for i, bit in enumerate(change[1:(h + 1) // 2]))

        gram = correlations(rows)
        pivots = {}
        for j, (word, site) in enumerate(moves):
            trial = rows.copy()
            trial[word, site] += step
            trial[word, 0] -= step
            col = pack((correlations(trial) - gram) // step)
            combination = 1 << j
            while col and col.bit_length() in pivots:
                pivot, mask = pivots[col.bit_length()]
                col ^= pivot
                combination ^= mask
            if col:
                pivots[col.bit_length()] = (col, combination)
        assert len(pivots) == (h - 1) // 2
        rhs = pack((powers - gram) // step)
        combination = 0
        while rhs:
            pivot, mask = pivots[rhs.bit_length()]
            rhs ^= pivot
            combination ^= mask
        for j, (word, site) in enumerate(moves):
            if (combination >> j) & 1:
                rows[word, site] += step
                rows[word, 0] -= step
        assert np.array_equal(rows.sum(axis=1), sums)
        assert np.all((powers - correlations(rows)) % (2 * step) == 0)


@pytest.mark.parametrize("q", [19, 43, 67])
def test_order_three_obstruction_survives_the_margin_repair(q):
    u, v = split_words(q, 1)
    h = (q - 1) // 2
    b = u[2] + u[3]
    parity = [np.count_nonzero(b[j::3] == -1) % 2 for j in range(3)]
    # In F_4, a0+a1*w+a2*w^2 is zero iff the three coefficients agree.
    assert parity[0] == parity[1] == parity[2]
    target = admissible_sums(v, q)[0]
    error = correlations(change_sums(v, target))
    error[0] -= q
    assert error.sum() == error[0] == 0
    for inside_subgroup in (False, True):
        bad_pairs = [j for j in range(1, (h + 1) // 2)
                     if (j % 3 == 0) == inside_subgroup and error[j] % 4 == 2]
        assert len(bad_pairs) % 2 == 1


@pytest.mark.parametrize("q,shift", [(7, 1), (11, 1), (19, 1), (23, 2)])
def test_joint_parity_and_integer_sum_criterion(q, shift):
    _, v = split_words(q, shift)
    h = (q - 1) // 2
    center = shift * pow(2, -1, h) % h
    minus, plus = np.roll(v[2:], -center, axis=1)
    mask = abs(plus)
    rhs = np.ones(h, dtype=int)
    rhs[0] = 0
    pairs = (h - 1) // 2
    predicted = set()
    for bits in product((0, 1), repeat=pairs):
        parity = np.array([0, *bits, *bits[::-1]])
        convolution = sum(np.roll(mask, i) * bit for i, bit in enumerate(parity))
        if not np.array_equal(convolution % 2, rhs):
            continue
        aligned_minus = sum(bit and not mask[i] for i, bit in enumerate(bits, 1))
        aligned_plus = sum(not bit and mask[i] for i, bit in enumerate(bits, 1))
        predicted.update(product(range(-2*aligned_minus, 2*aligned_minus+1, 4),
                                 range(-2*aligned_plus-1, 2*aligned_plus+2, 2)))
    observed = set()
    for signs in product((-1, 1), repeat=h):
        v[2:] = np.stack((minus, plus)) * signs
        if np.all(correlations(v)[1:] % 4 == 0):
            observed.add(tuple(v[2:].sum(axis=1)))
    assert observed == predicted


def admissible_sums(base, q):
    capacities = np.count_nonzero(base[1:], axis=1)
    ranges = [range(-size, size+1, 2) for size in capacities]
    return [z for z in product(*ranges) if sum(x*x for x in z) == q-1]


def change_sums(base, target):
    changed = base.copy()
    for row, desired in zip(changed[1:], target):
        diff = int(row.sum()) - desired
        indices = np.flatnonzero(row == np.sign(diff))[:abs(diff)//2]
        row[indices] *= -1
        assert row.sum() == desired
    assert np.array_equal(abs(base), abs(changed))
    return changed


def bordered_matrix(x):
    # The positions of C_2 x C_h are indexed by (layer, exponent).
    h = x.shape[2]
    g = list(product(range(2), range(h)))
    differences = np.array([[((f-e) % 2)*h+(j-i) % h for f, j in g] for e, i in g])
    inversion = [e*h+(-i) % h for e, i in g]
    a, b, c, d = x.reshape(4, 2*h)[:, differences]
    br, cr, dr = (m[:, inversion] for m in (b, c, d))
    btr, ctr, dtr = (m.T[:, inversion] for m in (b, c, d))
    gs = np.block([[a, br, cr, dr], [-br, a, dtr, -ctr],
                   [-cr, -dtr, a, btr], [-dr, ctr, -btr, a]])
    eye = np.eye(4, dtype=np.int64)
    corner = 2*eye-1
    top = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                    [1, -1, -1, 1], [1, 1, -1, -1]])
    # Theorem 5 in arXiv:2610.27175v2, p. 4. Version 1 interchanges
    # the second and fourth lower-border rows.
    left = np.array([[1, 1, 1, 1], [-1, 1, 1, -1],
                     [-1, -1, 1, 1], [-1, 1, -1, 1]])
    assert np.array_equal(corner @ left.T, -2*top)
    return np.block([[corner, top.repeat(2*h, axis=1)],
                     [left.repeat(2*h, axis=0), gs]])


@pytest.mark.parametrize("q,shift", [(7, 1), (11, 2), (27, 3), (31, 1)])
def test_every_compatible_margin_preserves_the_two_sectors(q, shift):
    u, base = split_words(q, shift)
    h = (q-1)//2
    delta = np.zeros(h, dtype=np.int64)
    delta[0] = 1
    assert np.array_equal(correlations(u), q*delta-2)
    assert np.array_equal(correlations(base), (q+2)*delta-2)
    targets = admissible_sums(base, q)
    assert targets
    exact_count = 0
    for target in targets:
        v = change_sums(base, target)
        x = np.stack([u+v, u-v], axis=1)
        # The third compressed row has sum -1, the other three have zero.
        x = x[[2, 0, 1, 3]]
        x[0] *= -1
        assert np.array_equal(x.sum(axis=(1, 2)), [2, 0, 0, 0])
        matrix = bordered_matrix(x)
        assert np.all(abs(matrix) == 1)
        residual = correlations(v)-q*delta
        assert residual.sum() == 0
        exact_count += int(not np.any(residual))
        if (q, target) == (27, (-5, 0, -1)):
            assert residual.tolist() == [0, -2, 2, 2, -2, -2, 2, 2, -2, -2, 2, 2, -2]
        for e, t in product(range(2), range(h)):
            direct = np.sum(x*np.roll(x, (-e, -t), axis=(1, 2)))
            ideal = 4*q*int(e == 0 and t == 0)-4
            assert direct-ideal == 2*(-1)**e*residual[t]
        lag = (np.arange(h)[None, :]-np.arange(h)[:, None]) % h
        one_block = 2*np.kron([[1, -1], [-1, 1]], residual[lag])
        expected = 4*q*np.eye(4*q, dtype=np.int64)
        expected[4:, 4:] += np.kron(np.eye(4, dtype=np.int64), one_block)
        even = np.tile(np.eye(h, dtype=np.int64), (2, 1))
        odd_constant = np.repeat([1, -1], h)
        inner_basis = np.column_stack([even, odd_constant])
        assert np.array_equal(inner_basis.T @ inner_basis, np.diag([2]*h+[2*h]))
        basis = np.zeros((4*q, 4*h+8), dtype=np.int64)
        basis[:4, :4] = np.eye(4, dtype=np.int64)
        basis[4:, 4:] = np.kron(np.eye(4, dtype=np.int64), inner_basis)
        for gram in (matrix @ matrix.T, matrix.T @ matrix):
            assert np.array_equal(gram, expected)
            assert np.array_equal(gram @ basis, 4*q*basis)
    assert exact_count == {7: 8, 11: 2, 27: 0, 31: 0}[q]


def gf2_remainder(a, b):
    while a and a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a


def gf2_gcd(a, b):
    while b:
        a, b = b, gf2_remainder(a, b)
    return a


def test_mod_four_mask_criterion_for_all_translations():
    # Independent binary elimination checks feasibility of the simultaneous
    # mod-four flip equations against the polynomial gcd, including failures.
    both = set()
    for q in (7, 11, 27, 31):
        h = (q-1)//2
        for shift in range(1, h):
            u, base = split_words(q, shift)
            mask = abs(u[2])
            s = sum(int(v) << i for i, v in enumerate(mask))
            star = sum(int(mask[-i]) << i for i in range(h))
            feasible = gf2_gcd(gf2_gcd(s, star), (1 << h)-1) == 1
            both.add(feasible)
            vectors = {}
            initial = correlations(base)
            for site in range(h):
                trial = base.copy()
                trial[2:, site] *= -1
                change = (correlations(trial)-initial)//2
                column = 0
                for lag in range(1, (h+1)//2):
                    expected = mask[(site-lag) % h] ^ mask[(site+lag) % h]
                    assert change[lag] % 2 == expected
                    column |= int(expected) << (lag-1)
                while column and column.bit_length() in vectors:
                    column ^= vectors[column.bit_length()]
                if column:
                    vectors[column.bit_length()] = column
            rhs = (1 << ((h-1)//2))-1
            while rhs and rhs.bit_length() in vectors:
                rhs ^= vectors[rhs.bit_length()]
            assert (rhs == 0) == feasible
    assert both == {False, True}
