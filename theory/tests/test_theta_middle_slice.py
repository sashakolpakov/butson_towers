"""Compare the middle-slice character formulas with exhaustive integer averages."""

from fractions import Fraction
from functools import reduce
from itertools import combinations
from math import comb
from operator import xor

import pytest

from theory.code.scarpis_extension import paley_core


def words(n, weight):
    return [sum(1 << i for i in subset) for subset in combinations(range(n), weight)]


def middle_character(n, word):
    weight = word.bit_count()
    assert weight % 2 == 0
    half = weight // 2
    return Fraction((-1)**half * comb(n // 2, half), comb(n, weight))


def isometries(case):
    if case == "paley":
        core, _ = paley_core(11)

        def linear_map(block):
            # Row i is the image of e_i + e_11. The base row and column are zero bits.
            images = [sum(1 << j for j in range(11) if row[j] < 0) for row in block]
            return lambda x: reduce(xor, (w for i, w in enumerate(images) if x >> i & 1), 0)

        return linear_map(core), linear_map(core.T)

    first = sum(1 << i for i in range(6))
    second = (1 << 0) | (1 << 6)
    normals = {"identity": (), "reflection": (first,), "product": (first, second)}[case]

    def apply(x, sequence):
        for normal in sequence:
            if (x & normal).bit_count() % 2:
                x ^= normal
        return x

    return lambda x: apply(x, normals), lambda x: apply(x, normals[::-1])


@pytest.mark.parametrize(("n", "case"), [
    (12, "identity"), (12, "reflection"), (12, "product"), (12, "paley"), (20, "product"),
])
def test_middle_slice_moments_and_bounds(n, case):
    h, inverse = isometries(case)
    balanced = words(n, n // 2)
    transformed = [h(b) for b in balanced]
    values = [n - 2 * y.bit_count() for y in transformed]
    second = Fraction(sum(v**2 for v in values), len(values))
    fourth = Fraction(sum(v**4 for v in values), len(values))

    pair_sum, quartet_sum = Fraction(0), Fraction(0)
    balanced_preimages = 0
    character_weights = set()
    for weight in (2, 4):
        for mask in words(n, weight):
            preimage = inverse(mask)
            assert h(preimage) ^ mask in (0, (1 << n) - 1)
            expected = middle_character(n, preimage)
            # Testing each character separately also detects exchanging h and its inverse.
            # At order 20 use one literal average for each resulting character weight.
            key = (weight, preimage.bit_count())
            if n == 12 or key not in character_weights:
                character_total = sum(1 - 2 * ((mask & y).bit_count() % 2) for y in transformed)
                assert Fraction(character_total, len(values)) == expected
            character_weights.add(key)
            if weight == 2:
                pair_sum += expected
                balanced_preimages += preimage.bit_count() == n // 2
            else:
                quartet_sum += expected

    assert second == n + 2 * pair_sum
    assert fourth == n * (3 * n - 2) + (12 * n - 16) * pair_sum + 24 * quartet_sum
    beta = Fraction(balanced_preimages, comb(n, 2))
    central = middle_character(n, (1 << (n // 2)) - 1)
    assert second >= beta * n * (1 - (n - 1) * abs(central))
    assert fourth <= (6 * n - 8) * second <= 6 * n**2 - 8 * n
    if n == 20:
        assert (4, 4) in character_weights and (4, 8) in character_weights
    if case == "paley":
        assert beta == 1
    if case == "product":
        assert any(middle_character(n, h(mask)) != middle_character(n, inverse(mask))
                   for mask in words(n, 2))


def test_higher_moments_from_odd_multiplicity_sets():
    n = 20
    h, inverse = isometries("product")
    power = 6
    # Multiplying by the sum of the signs adds or removes the selected coordinate.
    coefficients = [1] + [0] * n
    for _ in range(power):
        coefficients = [
            (j * coefficients[j - 1] if j else 0)
            + ((n - j) * coefficients[j + 1] if j < n else 0)
            for j in range(n + 1)
        ]
    predicted = Fraction()
    for j in range(0, power + 1, 2):
        character_sum = sum(middle_character(n, inverse(mask)) for mask in words(n, j))
        predicted += coefficients[j] * character_sum
    middle = words(n, n // 2)
    actual = sum((n - 2 * h(mask).bit_count()) ** power for mask in middle)
    assert predicted == Fraction(actual, len(middle))
