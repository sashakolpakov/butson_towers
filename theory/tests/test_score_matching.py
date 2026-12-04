from itertools import permutations, product

import pytest

from theory.code.score_matching import match_scores


def test_strict_tradeoff_on_a_long_path_with_unsorted_labels():
    source = [5, 1, 7, 3, 2, 6, 4]
    target = [1, 5, 6, 0, 4, 2, 3]
    for limit, cost, unequal in [(1, 7, 7), (3, 19, 3), (7, 49, 1), (10**30, 49, 1)]:
        result = match_scores(source, target, limit)
        assert sorted(result.targets) == list(range(7))
        assert sum((x - target[j]) ** 2 for x, j in zip(source, result.targets)) == cost
        assert result.squared_cost == cost and result.nonexact_count == unequal
        assert result.minimum_squared_cost == 7 and result.minimum_nonexact_count == 1


def test_repeated_exact_scores_cycles_and_isolated_gaps():
    large = 10**80
    source = [0, 0, large, large, 2 * large, 2 * large]
    target = [-large, -large, large, large, 3 * large, 3 * large]
    result = match_scores(source, target, 2)
    assert result.exact_targets == (None, None, 3, 2, None, None)
    assert result.targets == (0, 1, 3, 2, 4, 5)
    assert result.minimum_nonexact_count == result.nonexact_count == 4
    assert result.minimum_squared_cost == result.squared_cost == 4 * large**2


def test_maps_and_bounds_against_all_permutations_of_small_integer_lists():
    for n in range(4):
        words = list(product((-2, 0, 3), repeat=n))
        maps = list(permutations(range(n)))
        for source, target in product(words, repeat=2):
            minimum_cost = min(sum((source[i] - target[j]) ** 2 for i, j in enumerate(p))
                               for p in maps)
            minimum_unequal = min(sum(source[i] != target[j] for i, j in enumerate(p))
                                  for p in maps)
            for limit in range(1, n + 3):
                result = match_scores(source, target, limit)
                assert sorted(result.targets) == sorted(result.sorted_targets) == list(range(n))
                exact = [(i, j) for i, j in enumerate(result.exact_targets) if j is not None]
                assert len({j for _, j in exact}) == len(exact) == n - minimum_unequal
                assert all(source[i] == target[j] for i, j in exact)
                assert result.minimum_squared_cost == minimum_cost == sum(
                    (source[i] - target[j]) ** 2 for i, j in enumerate(result.sorted_targets))
                assert result.minimum_nonexact_count == minimum_unequal
                gaps = [source[i] - target[j] for i, j in enumerate(result.targets)]
                assert sum(d * d for d in gaps) == result.squared_cost <= limit * minimum_cost
                assert sum(d != 0 for d in gaps) == result.nonexact_count <= minimum_unequal + n // limit


@pytest.mark.parametrize(("source", "target", "limit", "error"), [
    ([1], [], 1, ValueError),
    ([], [], 0, ValueError),
    ([1], [1], -1, ValueError),
    ([1], [1], 1.5, TypeError),
    ([False], [1], 1, TypeError),
    ([1], [1.0], 1, TypeError),
    ([], [], True, TypeError),
])
def test_rejects_invalid_inputs(source, target, limit, error):
    with pytest.raises(error):
        match_scores(source, target, limit)
