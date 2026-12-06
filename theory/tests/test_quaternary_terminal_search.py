"""Check exact terminal line probabilities and replay the two search stages."""

from fractions import Fraction
from random import Random
from unittest.mock import patch

import numpy as np
import pytest

from theory.code.quaternary_terminal_search import prepare_quaternary_terminal_search


def phases(value):
    return tuple(map(int, value))


def rotate(row, phase):
    return tuple((entry + phase) % 4 for entry in row)


PREFIX = tuple(map(phases, ("0000000000", "0211113333", "0132202200", "0323012120")))
GOOD, BAD = map(phases, ("0103220123", "0123133012"))
TERMINAL = tuple(map(phases, ("0120322002", "0121333021")))
CLIQUE = tuple(map(phases, ("0301232021", "0122030321", "0120322002",
                            "0302021202", "0320200212", "0103220123")))


def assert_full(square, prefix):
    exponents = np.asarray(square.tolist(), dtype=np.int64)
    assert np.array_equal(exponents[:len(prefix)], prefix)
    real = np.array([1, 0, -1, 0])[exponents]
    imag = np.array([0, 1, 0, -1])[exponents]
    target = len(exponents) * np.eye(len(exponents), dtype=int)
    assert np.array_equal(real @ real.T + imag @ imag.T, target)
    assert np.array_equal(real @ imag.T, imag @ real.T)


def test_bad_width_ten_choice_restarts_before_completion():
    # These two terminal lines are themselves nonorthogonal. The terminal
    # theorem only requires them each to survive the active choice.
    two = np.array(TERMINAL)
    assert sum((1, 1j, -1, -1j)[e] for e in (two[0] - two[1]) % 4) != 0
    search = prepare_quaternary_terminal_search(
        PREFIX, [[GOOD, rotate(GOOD, 2), BAD]], TERMINAL)
    assert search.active_conflict_sums == (0,)
    assert search.terminal_conflict_probabilities == (Fraction(1, 3),)
    assert search.max_terminal_mass == Fraction(1, 2)
    assert search.success_lower_bound == Fraction(1, 3)
    with patch("theory.code.quaternary_terminal_search.complete_quaternary_prefix",
               side_effect=AssertionError("failed trial must skip completion")):
        failure = search.search(max_attempts=1, max_resamplings=0, rng=Random(5))
    assert (failure.status, failure.square, failure.attempts, failure.resamplings) == (
        "attempt_limit", None, 1, 0)
    result = search.search(max_attempts=2, max_resamplings=0, rng=Random(5))
    assert (result.status, result.attempts, result.resamplings) == ("completed", 2, 0)
    assert_full(result.square, (*PREFIX, GOOD))


def test_sample_multiplicities_and_projective_terminal_atoms():
    a, b = TERMINAL
    search = prepare_quaternary_terminal_search(PREFIX, [[GOOD, GOOD, BAD]],
                                                [a, rotate(a, 1), b])
    assert dict(search.terminal_masses) == {a: Fraction(2, 3), b: Fraction(1, 3)}
    assert search.max_terminal_mass == Fraction(2, 3)
    assert search.terminal_conflict_probabilities == (Fraction(1, 3),)
    assert search.success_lower_bound == 0
    neighbor = CLIQUE[0]  # The only terminal line which also survives BAD.
    weighted = prepare_quaternary_terminal_search(PREFIX, [[GOOD, GOOD, BAD]],
                                                  [neighbor, rotate(neighbor, 1), b])
    assert weighted.terminal_conflict_probabilities == (Fraction(1, 9),)
    assert weighted.success_lower_bound == Fraction(2, 3)
    one = prepare_quaternary_terminal_search(PREFIX, [[GOOD]], [b, rotate(b, 3)])
    assert one.max_terminal_mass == 1 and one.success_lower_bound is None
    result = one.search(max_attempts=10, max_resamplings=10, rng=Random(0))
    assert result.status == "insufficient_terminal_lines" and result.attempts == 0


def test_quarter_bound_and_resampling_budget_apply_only_to_active_pairs():
    x, y, z, t, u = CLIQUE[:5]
    search = prepare_quaternary_terminal_search(PREFIX[:3], [[x, y], [x, z]], [t, u])
    assert search.active_conflict_sums == (Fraction(1, 4), Fraction(1, 4))
    assert search.terminal_conflict_probabilities == (0, 0) and search.success_lower_bound == 1
    limited = search.search(max_attempts=20, max_resamplings=0, rng=Random(1))
    assert (limited.status, limited.attempts, limited.resamplings) == ("resampling_limit", 1, 0)
    result = search.search(max_attempts=1, max_resamplings=1, rng=Random(1))
    assert (result.status, result.resamplings) == ("completed", 1)
    assert_full(result.square, (*PREFIX[:3], y, x))
    impossible_pair = prepare_quaternary_terminal_search(PREFIX[:3], [[x], [x]], [t, u])
    assert impossible_pair.active_conflict_sums == (1, 1)
    assert impossible_pair.success_lower_bound is None
    exhausted = impossible_pair.search(max_attempts=1, max_resamplings=2, rng=Random(1))
    assert (exhausted.status, exhausted.resamplings) == ("resampling_limit", 2)


def test_zero_active_positions_need_only_distinct_eligible_lines():
    search = prepare_quaternary_terminal_search((*PREFIX, GOOD), [], TERMINAL)
    assert search.success_lower_bound == 1 and not search.active_conflict_sums
    empty_budget = search.search(max_attempts=0, max_resamplings=0, rng=Random(2))
    assert (empty_budget.status, empty_budget.attempts) == ("attempt_limit", 0)
    assert_full(search.search(max_attempts=1, max_resamplings=0).square, (*PREFIX, GOOD))
    with pytest.raises(ValueError, match="nonnegative"):
        search.search(max_attempts=-1, max_resamplings=1)


def test_validate_width_quarter_roots_and_all_initial_orthogonality():
    with pytest.raises(ValueError, match="active pools"):
        prepare_quaternary_terminal_search(PREFIX, [], TERMINAL)
    with pytest.raises(ValueError, match="nonempty"):
        prepare_quaternary_terminal_search(PREFIX, [[]], TERMINAL)
    with pytest.raises(ValueError, match="nonempty"):
        prepare_quaternary_terminal_search(PREFIX, [[GOOD]], [])
    with pytest.raises(ValueError, match="perpendicular"):
        prepare_quaternary_terminal_search(PREFIX, [[GOOD]], [PREFIX[0]])
    with pytest.raises(ValueError, match="perpendicular"):
        prepare_quaternary_terminal_search(PREFIX, [[PREFIX[0]]], TERMINAL)
    with pytest.raises(ValueError, match="mutually orthogonal"):
        prepare_quaternary_terminal_search([PREFIX[0], PREFIX[0]], [], [])
    with pytest.raises(ValueError, match="prefix width"):
        prepare_quaternary_terminal_search(PREFIX, [[GOOD]], [GOOD[:-1]])
    with pytest.raises(ValueError, match="0..3"):
        prepare_quaternary_terminal_search(PREFIX, [[(4, *GOOD[1:])]], TERMINAL)
