from collections import Counter
from itertools import product
from math import comb
from random import Random

import pytest

from theory.code.odd_pivot_completion import UnextendibleRows
from theory.code.prefix_row_profiles import PrefixRowSampler


def walsh(indices, width):
    return [tuple(1 - 2 * ((i & j).bit_count() % 2) for j in range(width))
            for i in indices]


def dot(left, right):
    return sum(a * b for a, b in zip(left, right))


@pytest.mark.parametrize("width,indices", [
    (4, (0,)), (8, (0, 1)), (8, (0, 1, 2)), (16, (0, 1, 2, 4)),
    (16, (0, 1, 2, 4, 8)),
])
def test_unranking_is_a_bijection_onto_the_exact_conditional_law(width, indices):
    rows = walsh(indices, width)
    # Dephase neither axis. In particular column zero's gauge is negative.
    rows = [tuple((-1 if (i % 2 == 0) == (j % 3 == 0) else 1) * x
                  for j, x in enumerate(row)) for i, row in enumerate(rows)]
    expected = {(1,) + tail for tail in product((-1, 1), repeat=width - 1)
                if all(dot((1,) + tail, row) == 0 for row in rows)}
    sampler = PrefixRowSampler(rows)
    assert sampler.count == len(expected)
    assert {sampler.word_at(k) for k in range(sampler.count)} == expected


def test_mark_is_separate_and_sampling_handles_counts_beyond_machine_integers():
    sampler = PrefixRowSampler([[1] * 256])
    assert sampler.count == comb(255, 127) > 2**64
    first, second = Random(41), Random(41)
    for _ in range(10):
        word = sampler.sample(first)
        assert word == sampler.sample(second)
        assert word[0] == 1 and sum(word) == 0
    for rank in (-1, sampler.count):
        with pytest.raises(IndexError, match="rank"):
            sampler.word_at(rank)


def test_random_rank_picks_each_profile_with_its_binomial_multiplicity():
    rows = walsh((0, 1, 2, 4), 16)
    groups = {}
    for i, pattern in enumerate(zip(*rows)):
        if i:
            groups.setdefault(pattern, []).append(i)

    def profile(word):
        return tuple(sum(word[i] == 1 for i in indices) for indices in groups.values())

    expected = Counter(profile((1,) + tail) for tail in product((-1, 1), repeat=15)
                       if all(dot((1,) + tail, row) == 0 for row in rows))
    sampler = PrefixRowSampler(rows)

    class FixedDraw:
        def __init__(self, rank):
            self.rank = rank

        def randrange(self, total):
            assert total == sum(expected.values())
            return self.rank

        def sample(self, population, size):
            return population[:size]

    seen = Counter(profile(sampler.sample(FixedDraw(k))) for k in range(sampler.count))
    assert len(set(expected.values())) > 1
    assert seen == expected


def test_nonfull_exhaustion_is_distinct_from_an_invalid_prefix():
    # Perpendicularity to the four Walsh rows would balance every triple.
    rows = [tuple(x for x in row for _ in range(3)) for row in walsh(range(4), 4)]
    for prefix in (rows, walsh(range(4), 4)):
        sampler = PrefixRowSampler(prefix)
        assert sampler.count == 0
        with pytest.raises(UnextendibleRows, match="no eligible"):
            sampler.sample()
        with pytest.raises(IndexError):
            sampler.word_at(0)


def test_last_row_in_the_input_gauge():
    full = [tuple((-1 if j % 3 == 0 else 1) * x for j, x in enumerate(row))
            for row in walsh(range(8), 8)]
    sampler = PrefixRowSampler(full[:-1])
    assert sampler.count == 1
    assert sampler.sample() == tuple(full[-1][0] * x for x in full[-1])


@pytest.mark.parametrize("rows", [
    [], [[1, 1]], [[1, 1, 1, 1], [1]], [[1, 1, 0, 1]], [[1.0] * 4],
    [[True] * 4], [[1] * 4, [1] * 4],
])
def test_invalid_prefix(rows):
    with pytest.raises(ValueError):
        PrefixRowSampler(rows)
