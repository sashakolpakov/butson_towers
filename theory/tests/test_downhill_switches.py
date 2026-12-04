from itertools import combinations
import random

import pytest

from theory.code.downhill_switches import (
    MAX_CANDIDATE_VISITS, MAX_ORACLE_M, _incident_rectangles, nonpositive_switches,
)
from theory.code.signed_birkhoff_walk import CoreState


def sylvester_core(m):
    n = 4*m
    return CoreState([[int((i & j).bit_count() % 2 == 0) for j in range(1, n)]
                      for i in range(1, n)], m)


def exhaustive_minimum(state):
    """Recompute changed row-pair squared errors at every alternating rectangle."""
    masks = state.masks[:]
    pairs = list(combinations(range(state.v), 2))
    decreasing = neutral = 0
    best = None
    for a, b in pairs:
        p, q = masks[a], masks[b]
        others = [row for k, row in enumerate(masks) if k != a and k != b]
        def contribution(left, right):
            return sum(((row & left).bit_count()-state.lam)**2 +
                       ((row & right).bit_count()-state.lam)**2 for row in others)
        before = contribution(p, q)
        for x, y in pairs:
            cells = (1 << x) | (1 << y)
            if (p ^ q) & cells != cells or (p & cells).bit_count() != 1:
                continue
            delta = 2*(contribution(p ^ cells, q ^ cells)-before)
            if delta <= 0:
                decreasing += delta < 0
                neutral += delta == 0
                proposal = (delta, (a, b, x, y))
                if best is None or proposal < best:
                    best = proposal
    delta, switch = (None, None) if best is None else best
    return decreasing, neutral, delta, switch


def check_against_exhaustion(state):
    snapshot = (state.rows(), list(state.columns), [row[:] for row in state.defect], state.energy)
    actual = nonpositive_switches(state)
    assert (actual['decreasing_count'], actual['neutral_count'],
            actual['minimum_delta'], actual['minimum_switch']) == exhaustive_minimum(state)
    assert (state.rows(), state.columns, state.defect, state.energy) == snapshot
    assert actual['examined_rectangles'] <= actual['candidate_visit_bound']
    return actual


@pytest.mark.parametrize('m', [2, 3, 4, 5])
def test_dense_fallback_on_nonsymmetric_regular_states(m):
    state = CoreState.cyclic(m)
    rng = random.Random(159)
    for _ in range(25):
        while True:
            a, b = rng.sample(range(state.v), 2)
            x, y = rng.sample(range(state.v), 2)
            if state.switch_delta(a, b, x, y) is not None:
                break
        state.apply_switch(a, b, x, y)
    rows = state.rows()
    assert any(rows[a][b] != rows[b][a] for a, b in combinations(range(state.v), 2))
    actual = check_against_exhaustion(state)
    assert actual['mode'] == 'all'


def test_zero_core_needs_no_rectangles_and_has_no_minimizer():
    state = sylvester_core(4)
    actual = nonpositive_switches(state, max_candidate_visits=0)
    assert actual['examined_rectangles'] == actual['candidate_visit_bound'] == 0
    assert actual['decreasing_count'] == actual['neutral_count'] == 0
    assert actual['minimum_delta'] is actual['minimum_switch'] is None


def test_tied_best_descent_has_a_stable_lexicographic_choice():
    state = sylvester_core(2)
    state.apply_switch(0, 1, 0, 1)
    actual = check_against_exhaustion(state)
    assert (actual['decreasing_count'], actual['minimum_delta'], actual['minimum_switch']) == (
        4, -state.energy, (0, 1, 0, 1))


def test_neutral_minimizer_at_positive_energy():
    state = CoreState.cyclic(4)
    for _ in range(20):
        best = nonpositive_switches(state)
        assert best['minimum_delta'] < 0
        state.apply_switch(*best['minimum_switch'])
    actual = check_against_exhaustion(state)
    assert state.energy == 44
    assert actual['decreasing_count'] == 0 and actual['neutral_count'] == 2
    assert actual['minimum_delta'] == 0


def test_sparse_incident_traversal_resolves_all_three_overlapping_feature_types():
    state = sylvester_core(8)
    for switch in [(1, 4, 22, 24), (15, 26, 7, 17), (3, 11, 26, 27), (0, 4, 4, 27)]:
        state.apply_switch(*switch)
    actual = check_against_exhaustion(state)
    assert actual['mode'] == 'incident'
    assert min(actual['flagged_row_pairs'], actual['flagged_column_pairs'],
               actual['flagged_cells']) > 0
    assert actual['examined_rectangles'] < actual['candidate_visit_bound']


def test_one_switch_defect_screened_using_only_four_cell_flags():
    state = sylvester_core(16)
    state.apply_switch(0, 1, 0, 1)
    actual = nonpositive_switches(state)
    assert actual['mode'] == 'incident'
    assert actual['flagged_row_pairs'] == actual['flagged_column_pairs'] == 0
    assert actual['flagged_cells'] == 4
    assert actual['candidate_visit_bound'] == 4*(state.v-1)**2
    assert actual['minimum_delta'] == -state.energy
    assert actual['minimum_switch'] == (0, 1, 0, 1)


def test_incident_owner_covers_union_once_without_counting_invalid_pair_orderings():
    size = 6
    pairs = list(combinations(range(size), 2))
    rows, columns = {(0, 1), (1, 3)}, {(0, 3), (1, 4)}
    cells = {(0, 3), (1, 4), (2, 3), (2, 4), (5, 5)}
    emitted = list(_incident_rectangles(size, pairs, rows, columns, cells))
    expected = {(a, b, x, y) for a, b in pairs for x, y in pairs
                if ((a, b) in rows or (x, y) in columns or
                    any((i, j) in cells for i in (a, b) for j in (x, y)))}
    assert len(emitted) == len(expected)
    assert set(emitted) == expected


def test_budgets_and_state_integrity():
    state = CoreState.cyclic(2)
    for value in (True, -1, 2.0, MAX_CANDIDATE_VISITS+1):
        with pytest.raises(ValueError, match='visit budget'):
            nonpositive_switches(state, max_candidate_visits=value)
    with pytest.raises(ValueError, match='candidate traversal'):
        nonpositive_switches(state, max_candidate_visits=0)
    with pytest.raises(ValueError, match='cubic oracle budget'):
        nonpositive_switches(CoreState.cyclic(MAX_ORACLE_M+1))
    with pytest.raises(TypeError, match='CoreState'):
        nonpositive_switches(state.rows())
    state.energy += 1
    with pytest.raises(AssertionError, match='exact replay'):
        nonpositive_switches(state)
