from collections import Counter
from itertools import permutations

import numpy as np
import pytest

from theory.code.symmetric_panel_rounding import _decompose_tour, round_symmetric_degrees


def directed_cycle(matrix, vertices):
    for a, b in zip(vertices, vertices[1:] + vertices[:1]):
        matrix[a, b], matrix[b, a] = 1, 0


def check_rounding(source, result, classes):
    assert set(np.unique(result)).issubset({0, 1})
    assert np.array_equal(result, result.T)
    assert np.array_equal(np.diag(result), np.diag(source))
    for label in set(classes):
        selected = np.array(classes) == label
        assert np.array_equal(result[:, selected].sum(axis=1), source[:, selected].sum(axis=1))
        assert np.array_equal(result[selected].sum(axis=0), source[selected].sum(axis=0))


@pytest.mark.parametrize("bridge_bit", [0, 1])
def test_pairs_odd_components_over_an_integral_bridge(bridge_bit):
    original = np.zeros((6, 6), dtype=int)
    original[:3, 3:] = bridge_bit
    original[3:, :3] = bridge_bit
    np.fill_diagonal(original, [0, 1, 1, 0, 1, 0])
    directed_cycle(original, [0, 1, 2])
    directed_cycle(original, [3, 4, 5])
    before = original.copy()
    result = round_symmetric_degrees(original, seed=51)
    check_rounding(original, result, [0]*6)
    assert np.array_equal(original, before)
    assert np.count_nonzero(result[:3, 3:] != bridge_bit) == 1
    assert np.count_nonzero(result != original) == 8


def test_multiple_classes_and_independent_random_even_trails():
    labels = ["a"]*6 + ["b"]*4 + ["c"]*2
    original = np.zeros((12, 12), dtype=int)
    np.fill_diagonal(original, [0, 1]*6)
    for vertices in ([0, 1, 2], [3, 4, 5], [6, 8, 9, 7],
                     [1, 6, 3, 7], [2, 10, 4, 11]):
        directed_cycle(original, vertices)
    seen = set()
    for seed in range(40):
        result = round_symmetric_degrees(original, labels, seed=seed)
        check_rounding(original, result, labels)
        assert np.array_equal(result, round_symmetric_degrees(original, labels, seed=seed))
        seen.add(tuple(result[i, j] for i, j in [(6, 8), (1, 6), (2, 10)]))
    assert len(seen) == 8


def test_all_order_six_permutations_by_the_off_diagonal_parity():
    for perm in permutations(range(6)):
        source = np.eye(6, dtype=int)[list(perm)]
        if (6 - source.trace()) % 2:
            with pytest.raises(ValueError, match="odd off-diagonal"):
                round_symmetric_degrees(source)
        else:
            check_rounding(source, round_symmetric_degrees(source, seed=4), [0]*6)


@pytest.mark.parametrize("tour", [
    [0, 1, 2, 0, 3, 4, 0, 5, 6, 0, 7, 8, 0],
    [0, 1, 2, 0, 3, 4, 0, 5, 6, 0],
    [0, 1, 2, 3, 4, 1, 5, 0],
    [0, 1, 2, 3, 4, 1, 5, 6, 0],
])
def test_decomposition_keeps_exact_edges_and_bounded_visits(tour):
    even, odd = _decompose_tour(tour)
    for walk in even:
        assert walk[0] == walk[-1]
        assert (len(walk)-1) % 2 == 0
        assert max(Counter(walk[:-1]).values()) <= 2
    if (len(tour)-1) % 2:
        assert odd[0] == odd[-1]
        assert (len(odd)-1) % 2 == 1
        assert len(set(odd[:-1])) == len(odd)-1
    else:
        assert odd is None
    pieces = even if odd is None else [*even, odd]
    assert Counter((a, b) for walk in pieces for a, b in zip(walk, walk[1:])) == Counter(zip(tour, tour[1:]))


def test_empty_and_already_symmetric_inputs():
    for source in (np.zeros((0, 0), dtype=int), np.array([[1]]), np.array([[0, 1], [1, 1]])):
        assert np.array_equal(round_symmetric_degrees(source), source)


@pytest.mark.parametrize(("source", "labels", "reason"), [
    ([[1, 0]], None, "square"),
    ([[1, 0], [0, 0.5]], None, "zero and one"),
    ([[1]], [0, 1], "one class label"),
    ([[1]], [[]], "hashable"),
    ([[0, 1], [0, 0]], None, "degrees"),
    ([[0, 1, 0], [0, 0, 1], [1, 0, 0]], [0, 0, 1], "degrees"),
    ([[0, 1, 0], [0, 0, 1], [1, 0, 0]], None, "odd off-diagonal"),
])
def test_invalid_inputs(source, labels, reason):
    with pytest.raises(ValueError, match=reason):
        round_symmetric_degrees(source, labels, seed=0)
