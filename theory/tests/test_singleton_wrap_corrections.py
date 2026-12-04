"""A bounded physical-row replay of the two-band correction steps."""

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from random import Random

import pytest

from theory.code.singleton_wrap_readout import audit, build
from theory.code.symmetric_hadamard_orders import golay_pair


@pytest.mark.parametrize("sums,pivot,start,expected", [
    ((29, 21, 17, 39), 1, 160, 8),
    ((29, 17, 21, 39), 2, 166, 0),
])
def test_interior_positive_run_paired_correlations_modulo_sixteen(sums, pivot, start, expected):
    m = sum(x * x for x in sums) // 4
    word = build(m, sums, first_parity=1, seed=811)
    assert word.pivot == pivot
    reference = [[1 - 2 * ((packed >> t) & 1) for t in range(m)] for packed in word.rows]
    run = 2 * pivot
    mask = [reference[0][t] * reference[0][-t] for t in range(start - run, start + 2 * run)]
    assert mask == [-1] * run + [1] * run + [-1] * run

    residues = [set() for _ in range(pivot)]
    changes = [(), (start - 1, start + run), (8, 17, 35, 162, 217), range(7, 350, 11)]
    changes.extend((t,) for t in range(start, start + run))
    for changed in changes:
        rows = [row.copy() for row in reference]
        for t in changed:
            assert t != pivot
            for row in rows:
                row[t] *= -1
                row[-t] *= -1
        for h in range(pivot):
            pair = []
            for lag in (start + h, start + h + pivot):
                value = sum(x * y for row in rows for x, y in zip(row, row[lag:] + row[:lag]))
                assert value % 8 == 0
                pair.append(value % 16)
            assert sum(pair) % 16 == expected
            residues[h].add(tuple(pair))
    possible = {(0, 8), (8, 0)} if pivot == 1 else {(0, 0), (8, 8)}
    assert all(seen == possible for seen in residues)


def check_middle_lags_against_physical_signs(m, rows, pivot):
    r = m // 2
    first, last = (r + 5) // 6, r // 3
    for s in range(first - pivot, last + pivot + 1):
        assert ((rows[0] >> s) ^ (rows[0] >> (m - s))) & 1 == 0

    for impose_period in (False, True):
        if impose_period:
            flips = 0
            for t in range(first - pivot, last + pivot + 1):
                # Consecutive blocks of 2j carry the same signs for even r and
                # opposite signs for odd r. Keep the four physical rows linked.
                desired_bit = ((t // (2 * pivot)) * r + t % (2 * pivot)) % 2
                if ((rows[0] >> t) & 1) != desired_bit:
                    flips |= (1 << t) | (1 << (m - t))
            rows = tuple(row ^ flips for row in rows)
        correlations = audit(m, rows)[1]  # Direct dot products by binary rotation.
        for s in range(first, last + 1):
            signs_differ = ((rows[0] >> (s - pivot)) ^ (rows[0] >> (s + pivot))) & 1
            assert correlations[s] % 16 == 8 * ((r + signs_differ) % 2)
        residues = {value % 16 for value in correlations[first:last + 1]}
        assert residues == ({0} if impose_period else {0, 8})


@pytest.mark.parametrize("m,sums,first_parity,pivot", [
    (773, (29, 17, 21, 39), 0, 1), (773, (29, 17, 21, 39), 1, 2),
    (8011, (1, 1, 1, 179), 1, 1), (8011, (1, 1, 1, 179), 0, 2),
])
def test_middle_lag_period_for_both_pivots_and_length_parities(m, sums, first_parity, pivot):
    word = build(m, sums, first_parity=first_parity, seed=811)
    assert word.pivot == pivot
    check_middle_lags_against_physical_signs(m, word.rows, pivot)


def test_middle_lag_period_after_four_rotated_mask_sections():
    # Four 224-site sections separated by single extra positive sites.
    r, split, pivot = 8001, 4000, 2
    m = 2 * r + 1
    section = ([False] * 4 + [True] * 4) * 28
    patterned = section + ([True] + section) * 3
    assert r / 9 <= len(patterned) <= r / 8
    mask = [False] + [True] * (split - len(patterned)) + patterned + [False] * (r - split)
    flags = [False] * (r + 1)
    for t in range(1, split + 1):
        if mask[t] and t != pivot:
            for lag in (abs(t - pivot), t + pivot):
                flags[lag] ^= True
    # The centre uses the first axis in both planes; the pivot uses opposite axes.
    rows = [0] * 4
    rng = Random(1204)
    for t in range(1, r + 1):
        s = rng.getrandbits(1)
        second_bit = s ^ (not flags[t])
        positive = (s, second_bit, s, second_bit ^ (t == pivot))
        for i, bit in enumerate(positive):
            rows[i] |= bit << t
            reflected = bit ^ (not mask[t]) ^ (i >= 2)
            rows[i] |= reflected << (m - t)
    check_middle_lags_against_physical_signs(m, rows, pivot)


@pytest.mark.parametrize("first_parity,seed", [(0, 471), (1, 296)])
def test_dense_and_single_shift_corrections(first_parity, seed):
    m = 49999
    target = (1, 1, 95, 437)
    word = build(m, target, first_parity=first_parity, seed=seed)
    rows = list(word.rows)
    r, k, pivot = m // 2, 3, word.pivot
    split = r // 2 - ((r // 2 - first_parity) % 2)
    bits = (1 << m) - 1
    rng = Random(seed + 1)

    def sign(t):
        return 1 - 2 * ((rows[0] >> t) & 1)

    def flip(t):
        pair = (1 << t) | (1 << (m - t))
        for i in range(4):
            rows[i] ^= pair

    def set_sign(t, value):
        if sign(t) != value:
            flip(t)

    def f(s):
        distance = sum((row ^ (((row << s) & bits) | (row >> (m - s)))).bit_count()
                       for row in rows)
        correlation = 4 * m - 2 * distance
        assert correlation % 8 == 0
        return correlation // 8

    def physical_sums():
        return tuple(m - 2 * row.bit_count() for row in rows)

    # Recover which of the four axes supplies the margin at each site.
    groups = [[] for _ in range(4)]
    for t in range(1, r + 1):
        plane = int(sign(t) != sign(m - t))
        axis = ((rows[2 * plane] ^ rows[2 * plane + 1]) >> t) & 1
        groups[2 * plane + axis].append(t)
    totals = [sum(map(sign, group)) for group in groups]
    frozen = set(range(1, k + pivot + 1))
    frozen.update(range(split - 2 * k - 4, split + 2 * k + 5))

    prefix_flips = 0
    for s in range(1, k + 1):
        if f(s) % 2:
            flip(s + pivot)
            prefix_flips += 1
        assert all(f(t) % 2 == 0 for t in range(1, s + 1))

    # Three independent dense directions permit an exact half-integral
    # solution of the small real coefficient system without an LP solver.
    basis = ((1, 1, 1), (1, -1, -1), (-1, 1, -1))
    units = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    available = defaultdict(list)
    centres = iter(range(40, split - 1000, 4 * k + 1))
    for direction, copies in [(v, 55) for v in basis] + [(v, k) for v in units]:
        for polarity in (1, -1):
            effect = tuple(polarity * d for d in direction)
            for _ in range(copies):
                left, right = next(centres), next(centres)
                available[effect].append((left, right))
                for centre in (left, right):
                    frozen.update(range(centre - 2 * k, centre + 2 * k + 1))
                set_sign(left, 1)
                set_sign(right, -1)
                for offset in range(-k, k + 1):
                    if not offset:
                        continue
                    d = effect[offset - 1] if offset > 0 else 0
                    if d:
                        set_sign(left + offset, -d)
                        set_sign(right + offset, d)
                    else:
                        common = rng.choice((-1, 1))
                        set_sign(left + offset, common)
                        set_sign(right + offset, common)

    for group, total in zip(groups, totals):
        error = sum(map(sign, group)) - total
        assert error % 2 == 0
        eligible = [t for t in group if t not in frozen and sign(t) * error > 0]
        for t in rng.sample(eligible, abs(error) // 2):
            flip(t)
    assert physical_sums() == target

    suffix_flips = 0
    for s in range(1, k + 1):
        if f(s) % 4:
            endpoint = r + 1 - s
            other = next(t for t in range(split + pivot + k + 1, r - 2 * k)
                         if sign(t) == -sign(endpoint))
            flip(endpoint)
            flip(other)
            suffix_flips += 1
        assert physical_sums() == target
        assert all(f(t) % 4 == 0 for t in range(1, s + 1))

    def switch(direction, amount):
        effect = tuple(d if amount >= 0 else -d for d in direction)
        for _ in range(abs(amount)):
            before = tuple(f(t) for t in range(1, k + 1))
            left, right = available[effect].pop()
            flip(left)
            flip(right)
            assert tuple(f(t) for t in range(1, k + 1)) == tuple(
                a + 4 * d for a, d in zip(before, effect))

    x, y, z = (-f(s) // 4 for s in range(1, k + 1))
    numerators = (x + y, x - z, y - z)
    dense = [round(Fraction(value, 2)) for value in numerators]
    for direction, count in zip(basis, dense):
        switch(direction, count)
    cleanup = [-f(s) // 4 for s in range(1, k + 1)]
    assert max(map(abs, cleanup)) <= k // 2
    for direction, count in zip(units, cleanup):
        switch(direction, count)
    assert prefix_flips and suffix_flips
    assert sum(count != 0 for count in dense) >= 2 and any(cleanup)
    sums, correlations = audit(m, rows)
    assert sums == target
    assert all(value % 8 == 0 for value in correlations[1:])
    assert correlations[1:k + 1] == (0,) * k
    assert not any(correlations[(r + 1) // 2:])


def test_cyclic_golay_filter_normalization_and_missing_boundary_products():
    g, h = [1], [1]
    while len(g) < 16:
        g, h = g + h, g + [-v for v in h]
    size = len(g)
    # A positive rational square root with unit squared norm, so e[0]=0.
    kernel = [Fraction(0)] * size
    kernel[0] = Fraction(127, 129)
    kernel[1] = kernel[-1] = Fraction(16, 129)

    def convolve(a, b):
        return [sum(a[j] * b[(i - j) % size] for j in range(size)) for i in range(size)]

    squared = convolve(kernel, kernel)
    assert squared[0] == 1
    assert all(squared[s] == 0 for s in range(3, size - 2))
    filtered = [[entry / 4 for entry in convolve(kernel, row)] for row in (g, h)]
    assert all(abs(entry) < Fraction(1, 2) for row in filtered for entry in row)
    for s in range(size):
        cyclic = sum(sum(a * row[(t + s) % size] for t, a in enumerate(row))
                     for row in filtered)
        assert cyclic == Fraction(size, 8) * squared[s]
        aperiodic = sum(sum(a * b for a, b in zip(row, row[s:])) for row in filtered)
        assert abs(cyclic - aperiodic) <= Fraction(2 * s, 4)
    # Only cyclic translations of this nondividing residue class enter its sum.
    for row, result in zip((g, h), filtered):
        for residue in range(3):
            shifted = [sum(row[(t - j) % size] for t in range(residue, size, 3))
                       for j in range(size)]
            assert sum(result[residue::3]) == sum(a * b for a, b in zip(kernel, shifted)) / 4


def test_ordinary_golay_filter_cancels_linear_bias_and_retains_exact_quadratic_error():
    size = 64
    beta = {2: Fraction(3, 4), 5: Fraction(-1, 3), 7: Fraction(5, 6), 11: Fraction(-4, 7)}
    a = {s: -8 * bias / size for s, bias in beta.items()}
    kernel = {0: Fraction(1), **a}
    filtered = []
    for word in golay_pair(size):
        result = [Fraction(0)] * (size + max(beta))
        for shift, coefficient in kernel.items():
            for t, sign in enumerate(word):
                result[t + shift] += sign * coefficient / 4
        filtered.append(result)

    scale = Fraction(size, 8)
    assert max(abs(x) for row in filtered for x in row) < Fraction(1, 2)
    for lag in range(len(filtered[0])):
        observed = sum(x * y for row in filtered for x, y in zip(row, row[lag:]))
        quadratic = scale * sum(value * a.get(t + lag, 0) for t, value in a.items())
        expected = (scale if lag == 0 else -beta.get(lag, 0)) + quadratic
        assert observed == expected
        # Differences between occupied taps contribute both on and off the target set.
        if lag in (2, 3):
            assert quadratic


def test_set_shaped_dense_switches_with_interleaved_windows_on_physical_rows():
    m = 8011
    rows = list(build(m, (1, 1, 1, 179), seed=37).rows)
    shifts = (17, 43, 80)
    support = {0, *shifts, *(-s for s in shifts)}
    twofold = {x + y for x in support for y in support}
    switches = [(600, 624, (1, -1, 1)), (612, 636, (-1, 1, 1))]
    centres = [c for left, right, _ in switches for c in (left, right)]
    windows = [{c + offset for offset in twofold} for c in centres]
    assert len(set(c % 12 for c in centres)) == 1
    for first, second in combinations(windows, 2):
        assert first.isdisjoint(second)
        assert max(min(first), min(second)) < min(max(first), max(second))

    def flip(t):
        pair = (1 << t) | (1 << (m - t))
        for i in range(4):
            rows[i] ^= pair

    def set_sign(t, sign):
        if 1 - 2 * ((rows[0] >> t) & 1) != sign:
            flip(t)

    for left, right, direction in switches:
        set_sign(left, 1)
        set_sign(right, -1)
        for s, d in zip(shifts, direction):
            common = -1 if s % 2 else 1
            set_sign(left - s, common)
            set_sign(right - s, common)
            set_sign(left + s, -d)
            set_sign(right + s, d)

    residue_masks = [sum(1 << t for t in range(h, m, 12)) for h in range(12)]
    for left, right, direction in switches:
        counts = [[(row & mask).bit_count() for mask in residue_masks] for row in rows]
        sums, before = audit(m, rows)
        flip(left)
        flip(right)
        new_sums, after = audit(m, rows)
        assert [after[s] - before[s] for s in shifts] == [32 * d for d in direction]
        assert new_sums == sums
        assert [[(row & mask).bit_count() for mask in residue_masks] for row in rows] == counts
        assert not any(after[(m // 2 + 1) // 2:])


def test_whole_switch_signs_cancel_edges_between_overlapping_guards():
    shifts = (2, 5)
    core_offsets = {0, -2, 2, -5, 5}
    guard_offsets = {u + v for u in core_offsets for v in core_offsets}
    switches = ((20, 60), (28, 100), (140, 180), (220, 260), (300, 340))
    cores = [{c + t for t in core_offsets} for pair in switches for c in pair]
    assert all(first.isdisjoint(second) for first, second in combinations(cores, 2))
    # The +5 neighbour of 20 and the +2 neighbour of 28 make a tested edge.
    assert 25 in cores[0] and 30 in cores[2]
    assert 30 - 20 in guard_offsets and 25 - 28 in guard_offsets

    fixed_directions = ((0, 1), (1, 0), (0, -1), (-1, 0))
    conditional_means = []
    for gauges in product((-1, 1), repeat=len(switches)):
        totals = [0, 0]
        for dense in product((-1, 1), repeat=len(shifts)):
            directions = (*fixed_directions, dense)
            initial = {}
            for (left, right), direction, gauge in zip(switches, directions, gauges):
                initial[left], initial[right] = gauge, -gauge
                for s, d in zip(shifts, direction):
                    if d:
                        initial[left + s], initial[right + s] = -gauge * d, gauge * d
            assert initial[25] * initial[30] == gauges[0] * gauges[1]
            for i, s in enumerate(shifts):
                totals[i] += sum(x * initial.get(t + s, 0) for t, x in initial.items())

            # Fill the agreed offsets in pairs, then check literal sign correlations
            # through every centre swap, including after the neighbouring switch moved.
            word = [initial.get(t, 1 if t % 3 else -1) for t in range(350)]
            for left, right in switches:
                for t in core_offsets - {0}:
                    if left + t not in initial:
                        word[right + t] = word[left + t]
            def correlations():
                return [sum(x * y for x, y in zip(word, word[s:])) for s in shifts]
            before = correlations()
            for (left, right), direction in zip(switches, directions):
                word[left], word[right] = word[right], word[left]
                after = correlations()
                assert [y - x for x, y in zip(before, after)] == [4 * d for d in direction]
                before = after

        mean = tuple(Fraction(total, 4) for total in totals)
        assert mean == (0, gauges[0] * gauges[1])
        conditional_means.append(mean)
    assert set(conditional_means) == {(0, -1), (0, 1)}
    assert tuple(map(sum, zip(*conditional_means))) == (0, 0)


def test_dyadic_rounding_uses_hereditary_discrepancy_for_real_entries():
    matrix = ((1, -1, Fraction(1, 2), 1), (Fraction(1, 3), 1, -1, 1),
              (1, 1, 1, -1), (-1, Fraction(-2, 3), 1, 1))
    weights = (Fraction(1, 8), Fraction(3, 8), Fraction(7, 8), Fraction(1, 2))

    def coloring(columns):
        def discrepancy(signs):
            return max(abs(sum(row[i] * s for i, s in zip(columns, signs))) for row in matrix)
        signs = min(product((-1, 1), repeat=len(columns)), key=discrepancy)
        return discrepancy(signs), signs

    hereditary = max(coloring(subset)[0] for k in range(5)
                     for subset in combinations(range(4), k))
    rounded = list(weights)
    for scale in (8, 4, 2):
        subset = [i for i, w in enumerate(rounded) if int(w * scale) % 2]
        _, signs = coloring(subset)
        for i, sign in zip(subset, signs):
            rounded[i] += Fraction(sign, scale)
    assert set(rounded) <= {0, 1}
    assert all(abs(sum(a * (b - c) for a, b, c in zip(row, rounded, weights)))
               <= Fraction(7, 8) * hereditary for row in matrix)
