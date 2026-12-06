from fractions import Fraction
from itertools import permutations, product
from random import Random

import numpy as np
import pytest
from sympy import Matrix

from theory.code import quaternary_tail_lp as lp
from theory.code.quaternary_fiber_donors import paley_quaternary_donor
from theory.code.quaternary_tail_candidates import quaternary_tail_candidates


def walsh_exponents(labels, width):
    return [[2 * ((r & j).bit_count() % 2) for j in range(width)] for r in labels]


def test_every_head_of_a_small_complex_control_against_brute_force():
    left = np.array([[1, 1], [2, 0]])
    right = np.array([[0, 1], [2, 1]])
    decoder = lp.QuaternaryTailLP(left, right)
    assert decoder.unique_by_coherence and decoder.coherence_squared == 0
    for head in product(range(4), repeat=2):
        possible = []
        for tail in product(range(4), repeat=2):
            word = head + tail
            if all(not sum((1, 1j, -1, -1j)[(x-y) % 4] for x, y in zip(word, row))
                   for row in np.hstack((left, right))):
                possible.append(tail)
        result = decoder.solve(head)
        assert possible == ([result.tail] if result.status == "found" else [])
        assert result.status in {"found", "excluded"}


def test_strict_positive_gap_recovers_a_unique_exact_tail_and_rejects_other_heads():
    left = paley_quaternary_donor(13)
    labels = [0, 2, 3, 5, 7, 6, 4, 9, 10, 11, 15, 13, 14, 12]
    head = tuple(2 * ((8188 >> i) & 1) for i in range(14))
    right = (np.array(walsh_exponents(labels, 16)) + np.array(head)[:, None]) % 4
    decoder = lp.QuaternaryTailLP(left, right)
    assert decoder.unique_by_coherence and decoder.coherence_squared == 4
    result = decoder.solve(head)
    expected = (1, 2, 2, 0, 2) + (0,) * 11
    assert result.tail == expected
    assert not decoder.exact_by_rounding
    assert decoder.round_tail(head).tail == expected
    prefix = np.hstack((left, right))
    assert list(quaternary_tail_candidates(prefix, head)) == [head + expected]

    ordinary = np.array(walsh_exponents(range(14), 16))
    decoder = lp.QuaternaryTailLP(left, ordinary)
    for target, reason in [((0,) * 14, "infeasible_relaxation"),
                           (tuple(left[0]), "fractional_point_under_coherence")]:
        assert decoder.solve(target) == lp.TailLPResult("excluded", reason)
        assert not list(quaternary_tail_candidates(np.hstack((left, ordinary)), target))


def test_fractional_point_beyond_the_bound_can_hide_a_root_solution():
    decoder = lp.QuaternaryTailLP([[0]], [[0, 0, 0]])
    assert not decoder.unique_by_coherence
    assert decoder.solve((0,)).status == "unresolved"
    assert next(quaternary_tail_candidates([[0, 0, 0, 0]], [0]))


def test_recover_full_conference_control_and_exclude_a_different_frame():
    source = np.array([1, 0, -1, 0])[paley_quaternary_donor(13)]
    labels = [0, 1, 2, 3, 7, 10]
    labels += [i for i in range(14) if i not in labels]
    whole = source[np.ix_(labels, labels)]
    result = lp.complete_conference_tail_lp(whole[:6, :6], whole[:6, 6:])
    assert result.status == "complete" and np.array_equal(result.lower_panel, whole[6:, 6:])
    assert lp.complete_conference_tail_lp(whole[:6, :6], 1 - np.array(walsh_exponents(range(6), 8))).status == "excluded_conference"
    result = lp.complete_conference_tail_lp(source, 1 - np.array(walsh_exponents(range(14), 16)))
    assert result.status == "excluded"


def test_bad_external_answers_use_exact_bland_fallback(monkeypatch):
    def invalid(matrix, bounds, objective):
        return 0, [0] * matrix.cols, [0] * matrix.rows

    monkeypatch.setattr(lp, "_simplex", invalid)
    assert lp._box_fit(Matrix([3, 1]), Matrix([1, 1])) == Matrix([2])
    assert lp._box_fit(Matrix([4, 1]), Matrix([1, 1])) is None


def test_shapes_and_alphabets():
    with pytest.raises(ValueError):
        lp.QuaternaryTailLP([[0, 0]], [[0]])
    with pytest.raises(ValueError):
        lp.QuaternaryTailLP([[0, 0], [0, 2]], [[0, 0], [0, 0]])
    with pytest.raises(ValueError):
        lp.QuaternaryTailLP([[0]], [[4]])
    with pytest.raises(ValueError):
        lp.QuaternaryTailLP([[0]], [[0]]).solve([0, 0])


def direct_match(left, donor, proposed, labels_and_phases):
    roots = (1, 1j, -1, -1j)
    for row, (label, phase) in zip(left, labels_and_phases):
        full = tuple(row) + tuple((v+phase) % 4 for v in donor[label])
        if any(sum(roots[(p-q) % 4] for p, q in zip(full, word)) for word in proposed):
            return False
    return True


@pytest.mark.parametrize("phases", [(0,), (1,), (0, 2), (1, 3), (0, 1, 2, 3)])
@pytest.mark.parametrize("proposed", [[], [(0, 0, 2, 2)], [(0, 0, 2, 2), (0, 2, 2, 0)],
                                      [(0, 1, 0, 0)]])
def test_matching_counts_every_injection_and_phase(phases, proposed):
    panel = [(0, 0), (0, 2)]
    success = [tuple(zip(indices, ps)) for indices in permutations(range(2))
               for ps in product(phases, repeat=2)
               if direct_match(panel, panel, proposed, zip(indices, ps))]
    result = lp.match_quaternary_donor_rows(panel, panel, proposed, allowed_phases=phases,
                                             rng=Random(34))
    assert result.successful_assignments == len(success)
    assert result.probability == Fraction(len(success), 2*len(phases)**2)
    assert result.row_and_phase in success if success else result.row_and_phase is None
    only = lp.match_quaternary_donor_rows(panel, panel, proposed, allowed_phases=phases,
                                          counts_only=True)
    assert only.row_and_phase is None and only.probability == result.probability


def test_match_constructs_a_width_30_native_panel_given_one_target_row():
    left = paley_quaternary_donor(13)
    donor = np.array(walsh_exponents(range(16), 16))
    head = tuple(2*((8188 >> i) & 1) for i in range(14))
    target = head + (1, 2, 2, 0, 2) + (0,)*11
    result = lp.match_quaternary_donor_rows(left, donor, [target], rng=Random(9))
    assert 0 < result.probability < 1
    assert len({j for j, _ in result.row_and_phase}) == 14
    assert direct_match(left, donor, [target], result.row_and_phase)
    right = [(donor[j] + phase) % 4 for j, phase in result.row_and_phase]
    decoder = lp.QuaternaryTailLP(left, right)
    assert decoder.unique_by_coherence and decoder.solve(head).tail == target[14:]


def test_match_class_shortage_and_invalid_phase_set():
    # The target head is orthogonal to both left rows. Only one donor
    # row is orthogonal to the tail.
    left = walsh_exponents([0, 1], 4)
    head = walsh_exponents([2], 4)[0]
    donor = [[0, 0], [0, 2]]
    result = lp.match_quaternary_donor_rows(left, donor, [head + [0, 0]])
    assert result.successful_assignments == 0 and result.row_and_phase is None
    with pytest.raises(ValueError, match="coset"):
        lp.match_quaternary_donor_rows(left, donor, [], allowed_phases=(0, 1))


def test_certified_integer_path_at_width_126_without_a_kernel_or_lp(monkeypatch):
    def forbidden(*_args):
        raise AssertionError("the two-round path should use only integer matrix products")

    monkeypatch.setattr(lp, "_nullspace", forbidden)
    monkeypatch.setattr(lp, "_box_fit", forbidden)
    a, b = 62, 64
    left = paley_quaternary_donor(61)
    donor = np.array(walsh_exponents(range(b), b))
    head = tuple(2*((3186303576846512847 >> i) & 1) for i in range(a))
    tail = (1,) + tuple(2*((1033277627239647874 >> j) & 1) for j in range(1, b))
    match = lp.match_quaternary_donor_rows(left, donor, [head + tail])
    assert match.successful_assignments > 0
    right = np.array([(donor[j] + phase) % 4 for j, phase in match.row_and_phase])
    decoder = lp.QuaternaryTailLP(left, right)
    assert decoder.coherence_squared == 4 and decoder.exact_by_rounding
    assert decoder.solve(head) == decoder.round_tail(head) == lp.TailLPResult("found", "verified_two_round_tail", tail)
    absent = (0,) * a
    assert decoder.solve(absent) == lp.TailLPResult("excluded", "two_round_failure_under_coherence")
    assert not list(quaternary_tail_candidates(np.hstack((left, right)), absent))


def test_uncertified_rounding_failure_preserves_a_genuine_solution():
    left, right = [[0]], [[0, 0, 0]]
    decoder = lp.QuaternaryTailLP(left, right)
    assert not decoder.exact_by_rounding
    assert decoder.round_tail((0,)) == lp.TailLPResult("unresolved", "two_round_failure_outside_coherence")
    assert next(quaternary_tail_candidates([[0, 0, 0, 0]], [0]))


def test_full_conference_fast_rejection_uses_no_kernel(monkeypatch):
    def forbidden(*_args):
        raise AssertionError("the certified sign decoder needs no kernel")
    monkeypatch.setattr(lp, "_nullspace", forbidden)
    conference = np.array([1, 0, -1, 0])[paley_quaternary_donor(29)]
    donor = 1 - np.array(walsh_exponents(range(30), 32))
    result = lp.complete_conference_tail_lp(conference, donor)
    assert result.status == "excluded" and result.reason == "two_round_conference_failure"
