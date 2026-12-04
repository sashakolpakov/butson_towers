from itertools import combinations_with_replacement, product

import pytest

from theory.code.aperiodic_fourth_word import fourth_words


def acf(word):
    return tuple(sum(word[i] * word[i + s] for i in range(len(word) - s))
                 for s in range(1, len(word)))


@pytest.mark.parametrize("m", [1, 2, 3, 4, 5])
def test_matches_short_exhaustive_fourth_words(m):
    # Input permutations and independent whole-word negations preserve every lag.
    words = [prefix + (1,) for prefix in product((-1, 1), repeat=m - 1)]
    correlations = {w: acf(w) for w in words}
    for triple in combinations_with_replacement(words, 3):
        target = tuple(-sum(terms) for terms in zip(*(correlations[w] for w in triple)))
        expected = tuple(w for w in words if correlations[w] == target)
        assert fourth_words(triple) == expected


def test_preserves_two_distinct_normalized_reversals():
    triple = ((1, 1, -1), (1, -1, 1), (-1, -1, -1))
    assert fourth_words(triple) == ((-1, -1, 1), (-1, 1, 1))


def test_four_choices_from_two_independent_reversals():
    a, b = (1, 1, -1, 1), (-1, -1, -1, 1)

    def tensor(inner, outer):
        return tuple(x * y for y in outer for x in inner)

    triple = (tensor(a, b), tensor(b, a), tensor(b, b))
    expected = {tensor(inner, outer) for inner in (a, a[::-1]) for outer in (a, a[::-1])}
    assert len(expected) == 4
    assert set(fourth_words(triple)) == expected


def test_cyclic_only_complement_is_excluded():
    first = (-1, -1, -1, -1, 1)
    triple = (first, first, (1, -1, -1, -1, 1))
    cyclic = (*triple, (-1, -1, 1, -1, 1))
    for lag in range(1, 5):
        assert sum(word[j] * word[(j + lag) % 5] for word in cyclic for j in range(5)) == 0
    assert fourth_words(triple) == ()


@pytest.mark.parametrize("triple", [(), ((), (), ()), ((1,), (1,), (1, 1)),
                                    ((1,), (0,), (-1,))])
def test_rejects_invalid_inputs(triple):
    with pytest.raises(ValueError):
        fourth_words(triple)
