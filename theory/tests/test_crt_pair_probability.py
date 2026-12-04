"""Exact algebra and label counting, independently of any search for a matrix."""

from fractions import Fraction
from itertools import permutations, product
from math import prod

import numpy as np
import pytest

from theory.code.crt_pair_probability import (
    KLEIN_HADAMARD,
    NestedSchedule,
    allocate_copies,
    directed_failed_pairs,
    factors_up_to,
    fourth_power_schedule,
    group_widths,
    native_transfer,
    nested_copy_sign,
    nested_multiplicities,
    nested_pair_counts,
    nested_schedule,
)


def test_native_transfer_and_marginalization():
    signs = list(product((-1, 1), repeat=4))
    h = KLEIN_HADAMARD
    # A formal factor with nine signed fibres and marginal 3H.
    fibres = [h] * 3
    for row in signs[:3]:
        fibres.extend((row, tuple(-x for x in row)))
    for left, right in product(signs, repeat=2):
        combined = native_transfer(left, right)
        assert combined in signs
        triplets = [native_transfer(native_transfer(left, f), right) for f in fibres]
        assert tuple(map(sum, zip(*triplets))) == tuple(3 * x for x in combined)


def test_spectral_alphabet_and_all_transfer_products():
    h = KLEIN_HADAMARD
    characters = [(1, 1, 1, 1), (1, -1, 1, -1), (1, 1, -1, -1), (1, -1, -1, 1)]
    elementary = set()
    for fourier_signs in product((-1, 1), repeat=4):
        entries = tuple(sum(a * b for a, b in zip(character, fourier_signs)) // 2
                        for character in characters)
        if all(x % 2 == 0 for x in entries):
            elementary.add(entries)
    assert elementary == {tuple(2 * sign * (i == j) for i in range(4))
                          for j in range(4) for sign in (-1, 1)}
    alphabet = elementary | {h}
    for a, b, c in product(alphabet, repeat=3):
        assert native_transfer(h, a) == native_transfer(a, h) == a
        left = native_transfer(native_transfer(a, b), c)
        assert left == native_transfer(a, native_transfer(b, c))
        assert left in (elementary if (a, b, c) != (h, h, h) else {h})


def test_crt_residual_and_copy_allocation():
    factors = (5, 7, 9)
    length = prod(factors)
    for residue in range(length):
        quarter = 12 * length + residue
        copies = allocate_copies(quarter, factors)
        assert min(copies) >= 5
        assert all(p < a <= 2 * p for a, p in zip(copies[1:], factors[1:]))
        assert copies[0] > factors[0]
        assert sum(group_widths(factors, copies)) == 4 * quarter
    with pytest.raises(ValueError, match="coprime"):
        allocate_copies(1000, (3, 6))


def test_reserved_prime_tuning_and_default_schedule():
    with pytest.raises(ValueError, match="below"):
        factors_up_to(3 ** 4 * 5 ** 4 - 1)
    assert factors_up_to(3 ** 4 * 5 ** 4) == (3 ** 4, 5 ** 4)
    assert factors_up_to(3 ** 4 * 7 ** 4) == (3 ** 4, 7 ** 4)
    main = tuple(q ** 4 for q in (3, 7, 11, 13, 17, 19, 23))
    assert factors_up_to(prod(main) * 5 ** 8) == main + (5 ** 8,)
    # Exercise the integer scale without constructing a spatial matrix.
    quarter = prod(main) ** 2
    bits = quarter.bit_length()
    target = quarter * bits.bit_length() // bits ** 5
    chosen, copies = fourth_power_schedule(4 * quarter)
    assert chosen == factors_up_to(target)
    assert prod(chosen) <= target < 5 ** 4 * prod(chosen)
    assert all(p < a <= 2 * p for a, p in zip(copies[1:], chosen[1:]))
    assert sum(group_widths(chosen, copies)) == 4 * quarter


def test_projected_pairs_against_each_summation_group():
    # Abstract coordinate sets suffice for this identity. They are not
    # proposed fourth-power Hadamard sources.
    sizes, copies = (2, 3, 2), (5, 6, 5)
    labels = []
    for group, multiplicity in enumerate(copies):
        domains = [range(p) if i != group else (None,) for i, p in enumerate(sizes)]
        for coordinates in product(*domains):
            for klein in range(4):
                labels.append((group, klein, coordinates, multiplicity))
    count = 0
    for i, klein, x, a in labels:
        for j, other_klein, y, b in labels:
            if klein != other_klein:
                continue
            for column_group in range(len(sizes)):
                if all(x[t] == y[t] for t in range(len(sizes))
                       if t not in (i, j, column_group)):
                    count += a * b
                    break
    assert count - sum(group_widths(sizes, copies)) == directed_failed_pairs(sizes, copies)


def test_copy_sign_contractions_and_character_block():
    copies = (5, 6, 7)
    roots = (9, 25, 49)
    for i, j, group in product(range(len(copies)), repeat=3):
        for row, other in product(range(copies[i]), range(copies[j])):
            contraction = sum((1 - 2 * (i == group and row == v)) *
                              (1 - 2 * (j == group and other == v))
                              for v in range(copies[group]))
            assert contraction > 0
    for pattern in product((False, True), repeat=len(copies)):
        active = [i for i, present in enumerate(pattern) if present]
        if not active:
            continue
        # The quotient of the normalized Fourier block on vectors constant
        # within each active group, using its non-orthonormal indicator basis.
        quotient = [[Fraction(copies[j]) if i != j else Fraction(copies[i] - 2, roots[i])
                     for j in active] for i in active]
        determinant = 0
        for permutation in permutations(range(len(active))):
            inversions = sum(x > y for i, x in enumerate(permutation) for y in permutation[i + 1:])
            determinant += (-1) ** inversions * prod(quotient[i][j] for i, j in enumerate(permutation))
        diagonals = [Fraction((roots[i] - 1) * copies[i] + 2, roots[i]) for i in active]
        predicted = prod(-d for d in diagonals) * (
            1 - sum(Fraction(copies[i], d) for i, d in zip(active, diagonals)))
        assert determinant == predicted != 0


def test_nested_primary_and_auxiliary_residues():
    primary, auxiliary = (5, 7), (3, 11)
    P, F = prod(primary), prod(auxiliary)
    floor = max(2 * len(auxiliary) * F, sum((r + 24) * (F // r) for r in auxiliary))
    for residue in range(P * F):
        quarter = 256 * P * F + residue
        schedule = nested_multiplicities(quarter, primary, auxiliary)
        factors = primary + auxiliary
        assert sum(a * (P * F // prod(factors[i] for i in omitted))
                   for omitted, a in schedule.types()) == quarter
        assert min(a for _, a in schedule.types()) >= 25
        for p, paired in zip(primary, schedule.paired_copies):
            magnitude = sum(b * (F // r) for b, r in zip(paired, auxiliary))
            assert floor <= magnitude < floor + p
            assert ((P // p) * magnitude - quarter) % p == 0
            assert all(25 <= b <= r + 24 for b, r in zip(paired[1:], auxiliary[1:]))
        assert all(25 <= b <= r + 24 for b, r in zip(schedule.single_copies, auxiliary))


def test_nested_integer_scale_and_range_message():
    with pytest.raises(ValueError, match="auxiliary fourth-power product exceeds"):
        nested_schedule(4 * (1 << 48))
    quarter = 1 << 512
    schedule = nested_schedule(4 * quarter)
    X = quarter.bit_length()
    Y = X.bit_length()
    auxiliary = tuple(p ** 4 for p in range(3, 4 * Y + 1, 2)
                      if p != 5 and all(p % div for div in range(2, p)))
    assert schedule.auxiliary == auxiliary
    sizes = schedule.primary + auxiliary
    length = prod(sizes)
    target = quarter * Y // (X * sum(auxiliary))
    assert length <= target < 5 ** 4 * length
    assert max(schedule.primary) <= prod(auxiliary)
    assert sum(a * (length // prod(sizes[i] for i in omit))
               for omit, a in schedule.types()) == quarter


def test_coordinate_sum_for_arbitrary_omission_sets():
    # Use independent bent signs on abstract two-bit coordinates. Their
    # translated sums are constant, and their correlation is a delta.
    values = (1, 1, 1, -1)
    sets = [set(i for i, omitted in enumerate(bits) if omitted)
            for bits in product((False, True), repeat=3)]
    for row, other, column in product(sets, repeat=3):
        for delta in product((0, 1), repeat=3):
            correlation = 1
            for i in range(3):
                if i not in column:
                    correlation *= sum(
                        (1 if i in row else values[x]) *
                        (1 if i in other else values[x ^ delta[i]]) for x in range(4)
                    )
            assert (correlation != 0) == all(
                not delta[i] for i in range(3) if i not in row | other | column)


def test_nested_partners_by_projecting_all_labels():
    # This abstract label system checks both exact counts and diagonal subtraction.
    schedule = NestedSchedule((2, 2), (2, 2), ((25, 27), (26, 25)), (28, 25), 26)
    factors = schedule.primary + schedule.auxiliary
    types = list(schedule.types())
    length = prod(factors)
    total_upper = total_lower = maximum = 0
    minimum = minimum_forced = 4 * length * sum(a for _, a in types)
    for own, multiplicity in types:
        upper = lower = 0
        for other, copies in types:
            domains = [(0,) if i in other else range(p) for i, p in enumerate(factors)]
            for label in product(*domains):
                wrong = {i for i, x in enumerate(label) if i not in own and x != 0}
                if any(wrong.issubset(omitted) for omitted, _ in types):
                    upper += copies  # The Klein labels agree.
                if own == other and len(wrong) == 1:
                    lower += 1  # The copy label also agrees.
        width = 4 * multiplicity * (length // prod(factors[i] for i in own))
        upper -= 1
        total_upper += width * upper
        total_lower += width * lower
        maximum = max(maximum, upper)
        minimum = min(minimum, upper)
        minimum_forced = min(minimum_forced, lower)
    result = nested_pair_counts(schedule)
    order = result["order"]
    assert result["directed_failed_pairs_per_axis"] == total_upper
    assert result["mixed_pair_failure_probability"] == str(Fraction(total_upper, order * (order - 1)))
    assert result["directed_failed_pairs_forced_by_single_coordinate_changes"] == total_lower
    assert result["maximum_failed_partners"] == maximum
    assert result["minimum_failed_partners"] == minimum
    assert result["guaranteed_failed_partners_every_label_from_single_coordinate_changes"] == minimum_forced


def test_nested_copy_signs_and_full_rank_certificate():
    matrices = []
    solutions = []
    for size in range(25, 29):
        A = np.array([[nested_copy_sign(size, i, j) for j in range(size)] for i in range(size)])
        B = (1 - A) // 2
        assert np.array_equal(B, np.tril(B)) and np.all(B.diagonal() == 1)
        assert B.sum(axis=1).max() <= 3 and B.sum(axis=0).max() <= 6
        assert np.all(A @ A.T > 0) and np.all(A.T @ A > 0)
        assert np.all(A.sum(axis=0) > 0) and np.all(A.sum(axis=1) > 0)
        d = np.zeros(size, dtype=int)
        for start in range(0, 4 * (size // 4), 4):
            d[start:start + 4] = (1, 1, -1, -1)
        assert d.sum() == 0 and np.all(B @ d == 1) and np.all(A @ d == -2)
        matrices.append(A)
        solutions.append(d)

    # On a character block D+E, the diagonal is a multiple of each A.
    # Verify the explicit factor D(I+K) for unequal off-diagonal weights.
    # I-K is the inverse of I+K because K^2=0.
    D = np.block([[diagonal * A if i == j else np.zeros((len(A), len(B)), dtype=int)
                   for j, B in enumerate(matrices)]
                  for i, (diagonal, A) in enumerate(zip(range(1, 5), matrices))])
    E = np.block([[2 * (i + 1) * (j + 1) * (i != j) * np.ones((len(A), len(B)), dtype=int)
                   for j, B in enumerate(matrices)] for i, A in enumerate(matrices)])
    K = np.block([[-(j + 1) * (i != j) * d[:, None] * np.ones(len(B), dtype=int)
                   for j, B in enumerate(matrices)] for i, d in enumerate(solutions)])
    assert np.array_equal(D @ K, E)
    assert not np.any(K @ K)
