"""Count the products defining random character sections on small modules."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod

import numpy as np
import pytest

from theory.code.quaternary_fiber_donors import paley_quaternary_donor


def core_probability(target, fourth_order, binary):
    """Average the exact column probabilities over every tuple of row labels."""
    rows, cols = len(target), len(target[0])
    group = np.array(list(product(*([range(4)] * fourth_order + [range(2)] * binary))),
                     dtype=int).reshape(-1, fourth_order + binary)
    scaled = group * np.array([1] * fourth_order + [2] * binary)
    table = (scaled @ group.T) % 4
    target_columns = list(zip(*target))
    hits = 0
    for labels in product(range(len(group)), repeat=rows):
        counts = Counter(map(tuple, table[list(labels)].T))
        hits += prod(counts[c] for c in target_columns)
    return Fraction(hits, len(group) ** (rows + cols))


def binary_span_probability(dimension, generators):
    return prod(1 - Fraction(2**j, 2**generators) for j in range(dimension))


@pytest.mark.parametrize(('fourth_order', 'binary'), [(1, 0), (1, 2), (2, 0), (2, 1)])
def test_product_mass_conditioned_on_a_primitive_prefix(fourth_order, binary):
    # The little cores have the module types used by the proof. The second
    # core of index two has a different embedding and a different first row.
    for core in [((1, 0), (0, 2)), ((1, 3), (3, 3))]:
        prefix = core[:1]
        prefix_mass = core_probability(prefix, fourth_order, binary)
        full = binary_span_probability(2, fourth_order)
        first = binary_span_probability(1, fourth_order)
        no_binary_generator = Fraction(1, 2**binary)
        generate_index_two = ((1 - no_binary_generator) * first + no_binary_generator * full)
        ratio = (full + Fraction(4, 2**fourth_order) * generate_index_two) / first
        assert prefix_mass == first / 16
        assert core_probability(core, fourth_order, binary) / prefix_mass == ratio / 16
    assert core_probability(((1, 0), (0, 1)), fourth_order, binary) == full / 256


def test_the_fixed_columns_list_exactly_the_rows_generated_by_a_full_core():
    matrix = paley_quaternary_donor(5)
    core = ((matrix - matrix[:, :1] - matrix[:1, :] + matrix[0, 0]) % 4)[1:, 1:]
    expected = {v for v in product(range(4), repeat=5) if sum(v) % 2 == 0}
    generated = set(map(tuple, np.array(list(product(range(4), repeat=5))) @ core % 4))
    assert generated == expected
    assert len(generated) == 512


def test_exact_peak_of_the_full_multiplier():
    k = 5
    for s in range(k):
        def multiplier(r):
            return ((1 + Fraction(2**k, 2**r)) * binary_span_probability(k, r)
                    / binary_span_probability(s, r))

        peak = 2 * k - s
        assert all(multiplier(r) < multiplier(r + 1) for r in range(k, peak))
        assert all(multiplier(r) > multiplier(r + 1) for r in range(peak, peak + 6))
