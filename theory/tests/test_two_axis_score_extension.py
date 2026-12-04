from dataclasses import replace
from random import Random

import numpy as np
import pytest

from search.code.dyadic_partial_lift import sylvester
from theory.code.dyadic_modular_orders import symmetric_paley
from theory.code.two_axis_score_extension import (
    CornerConflict, ScoreDeficit, TwoAxisWitness, build_two_axis_extension, finish_two_axis_margins,
    sample_planted_suffix, sample_two_axis_extension,
)
from theory.tests.test_local_join_criterion import unpack


class ScriptedBits:
    def __init__(self, draws):
        self.draws = iter(draws)

    def getrandbits(self, count):
        expected, bits = next(self.draws)
        assert count == expected
        return bits


def example():
    small = np.asarray(sylvester(4))[:, [0, 2, 3, 1]]
    large = np.asarray(sylvester(8))
    other = large[[0, 3, 2, 1, 5, 4, 7, 6]][:, [0, 2, 3, 4, 5, 6, 7, 1]]
    z, w = (1, -1, 1, 1), (1, 1, 1, -1)
    y, v = (1, -1, 1, 1, 1, 1, 1, 1), (1, 1, 1, 1, 1, -1, 1, 1)
    return small, large, other, z, w, y, v


def test_recovers_distinct_donor_labels_and_verifies_both_axes_on_one_square():
    a, h, k, z, w, y, v = example()
    witness = build_two_axis_extension(a, h, k, z, w, y, v)
    assert isinstance(witness, TwoAxisWitness)
    assert witness.added_index == 4 and tuple(witness.verified_indices) == tuple(range(5))
    assert len(set(witness.row_donors)) == len(set(witness.column_donors)) == 4
    expected_rows = np.array(w)[:, None] * h[list(witness.row_donors)]
    expected_columns = np.array(z)[:, None] * k[list(witness.column_donors)]
    matrix = witness.matrix.astype(np.int64)
    np.testing.assert_array_equal(matrix[:4, :4], a)
    np.testing.assert_array_equal(matrix[:4, 4:], expected_rows)
    np.testing.assert_array_equal(matrix[4:, :4], expected_columns.T)
    np.testing.assert_array_equal(matrix[4, :], np.r_[z, -np.array(y)])
    np.testing.assert_array_equal(matrix[:, 4], np.r_[w, -np.array(v)])
    np.testing.assert_array_equal(matrix[:5] @ matrix[:5].T, 12 * np.eye(5, dtype=int))
    np.testing.assert_array_equal(matrix[:, :5].T @ matrix[:, :5], 12 * np.eye(5, dtype=int))
    assert witness.globally_verified_added_lines and witness.margin_failure is None
    assert not witness.matrix.flags.writeable


@pytest.mark.parametrize("first_sign", [-1, 1])
def test_margin_fill_preserves_the_exterior_and_realizes_both_signed_margin_lists(first_sign):
    a, h, k, z, w, y, v = example()
    y, v = first_sign * np.array(y), first_sign * np.array(v)
    witness = build_two_axis_extension(a, h, k, z, w, y, v)
    raw_square = witness.matrix.copy()
    raw_square[5:, 5:] = -1
    before = raw_square.copy()
    raw = replace(witness, matrix=raw_square, globally_verified_added_lines=False)
    finished = finish_two_axis_margins(raw)
    assert finished.globally_verified_added_lines and finished.margin_failure is None
    result = finished.matrix.astype(np.int64)
    np.testing.assert_array_equal(raw.matrix, before)
    np.testing.assert_array_equal(result[:5, :], before[:5, :])
    np.testing.assert_array_equal(result[:, :5], before[:, :5])
    transformed = v[:, None] * result[4:, 4:] * y[None, :]
    assert np.all(transformed[0, :] == -first_sign) and np.all(transformed[:, 0] == -first_sign)
    row_margins = v[1:] * (result[5:, :4] @ z) + first_sign
    column_margins = y[1:] * (result[:4, 5:].T @ w) + first_sign
    np.testing.assert_array_equal(transformed[1:, 1:].sum(axis=1), row_margins)
    np.testing.assert_array_equal(transformed[1:, 1:].sum(axis=0), column_margins)
    target = np.zeros(12, dtype=int)
    target[4] = 12
    np.testing.assert_array_equal(result @ result[4], target)
    np.testing.assert_array_equal(result.T @ result[:, 4], target)
    assert finished.row_donors == raw.row_donors and finished.column_donors == raw.column_donors


def test_unsuccessful_degree_realization_retains_the_previous_witness(monkeypatch):
    a, h, k, z, w, y, v = example()

    def infeasible(row_margins, column_margins):
        raise ValueError("the requested finite block margins are not graphical")

    monkeypatch.setattr("theory.code.two_axis_score_extension._fill_block", infeasible)
    result = build_two_axis_extension(a, h, k, z, w, y, v)
    assert isinstance(result, TwoAxisWitness) and not result.globally_verified_added_lines
    assert result.margin_failure == "the requested finite block margins are not graphical"
    assert np.all(result.matrix[5:, 5:] == 1)
    square = result.matrix.astype(np.int64)
    np.testing.assert_array_equal(square[:5] @ square[:5].T, 12 * np.eye(5, dtype=int))
    np.testing.assert_array_equal(square[:, :5].T @ square[:, :5], 12 * np.eye(5, dtype=int))


def test_incompatible_shared_entry_reports_both_prescriptions():
    a, h, k, z, w, y, v = example()
    assert build_two_axis_extension(a, h, k, z, w, y, -np.array(v)) == CornerConflict(-1, 1)


def test_row_inventory_failure_depends_on_signed_scores():
    a, h, k, z, w, _, _ = example()
    suffix = (-1, 1, 1, 1, 1, 1, 1, 1)
    assert sum(abs(h @ suffix) == 2) == 7
    assert build_two_axis_extension(a, h, k, z, w, suffix, suffix) == ScoreDeficit("row", 2, 2, 0)


def test_existing_score_has_insufficient_multiplicity():
    a, h, k, z, _, y, v = example()
    w = -(a @ z) // 2
    assert build_two_axis_extension(a, h, k, z, w, y, v) == ScoreDeficit("row", -2, 4, 3)


def test_column_inventory_failure_after_the_row_match():
    a, h, k, z, w, y, _ = example()
    v = (1, -1, -1, -1, -1, -1, -1, -1)
    assert build_two_axis_extension(a, h, k, z, w, y, v) == ScoreDeficit("column", -2, 2, 0)


def test_builder_accepts_even_parity_and_equal_orders():
    witness = build_two_axis_extension([[1]], [[1]], [[1]], [1], [1], [1], [1])
    np.testing.assert_array_equal(witness.matrix, [[1, 1], [1, -1]])


def test_rejects_invalid_donors_and_words():
    a, h, k, z, w, y, v = example()
    for invalid in (a[:-1], -a, np.ones_like(a), a.astype(float)):
        with pytest.raises(ValueError):
            build_two_axis_extension(invalid, h, k, z, w, y, v)
    for invalid in (z[:-1], (True, -1, 1, 1), (2, -1, 1, 1)):
        with pytest.raises(ValueError):
            build_two_axis_extension(a, h, k, invalid, w, y, v)
    with pytest.raises(ValueError, match="same order"):
        build_two_axis_extension(a, h, a, z, w, y, v)


def test_planted_word_checks_the_mean_cap_and_shared_first_sign():
    donor = np.asarray(sylvester(16))
    for bit in (-1, 1):
        word = sample_planted_suffix(donor, 12, first_sign=bit, rng=Random(17))
        assert word == sample_planted_suffix(donor, 12, first_sign=bit, rng=Random(17))
        assert len(word) == 16 and word[0] == bit and word.count(-1) % 2 == 1
    assert sample_planted_suffix(donor, 8, marked_count=1, rng=Random(17)) is None
    with pytest.raises(ValueError, match="first_sign"):
        sample_planted_suffix(donor, 12, first_sign=0)
    with pytest.raises(ValueError, match="marked_count"):
        sample_planted_suffix(donor, 12, marked_count=17)


def test_planted_sampler_applies_the_exact_bias_before_parity_rejection():
    # The single chosen row is positive and all of its coordinate means are
    # 1/2. After an all-positive first draw, the second has exactly one minus.
    rng = ScriptedBits([(1, 1)] + [(1, 1)] * 15
                       + [(1, 0), (32, 2**31), (1, 0), (32, 0)] + [(1, 1)] * 13)
    donor = np.asarray(sylvester(16))
    word = sample_planted_suffix(donor, 12, first_sign=1, rng=rng)
    assert word == (1, -1) + (1,) * 14 and list(rng.draws) == []


@pytest.mark.parametrize("negative_suffix_indices", [{1, 2, 4}, set(range(1, 16))])
def test_single_trial_samples_heads_and_both_suffixes_before_matching(negative_suffix_indices):
    a = unpack(symmetric_paley(11))
    a = a * a[0] * a[:, :1] * a[0, 0]
    h = np.asarray(sylvester(16))
    # In a symmetric normalized donor, flipping a negative-diagonal head
    # coordinate gives demands 10 once and ±2 with multiplicities 5 and 6.
    mark = next(j for j in range(1, 11) if a[j, j] == -1)
    head_bits = [(1, int(i != mark)) for i in range(11)]
    suffix_bits = [(1, 1)]  # positive planting amplitude
    for i in range(1, 16):
        if i in negative_suffix_indices:
            suffix_bits.extend([(1, 0), (32, 2**31)])
        else:
            suffix_bits.append((1, 1))
    rng = ScriptedBits(head_bits * 2 + suffix_bits * 2)
    result = sample_two_axis_extension(a, h, h, rng=rng)
    assert list(rng.draws) == []
    if len(negative_suffix_indices) == 15:
        assert result == ScoreDeficit("row", 10, 1, 0)
    else:
        assert isinstance(result, TwoAxisWitness)
        matrix = result.matrix.astype(np.int64)
        expected_head = np.ones(12, dtype=int)
        expected_head[mark] = -1
        np.testing.assert_array_equal(matrix[12, :12], expected_head)
        np.testing.assert_array_equal(matrix[:12, 12], expected_head)
        assert matrix[12, 12] == -1
        np.testing.assert_array_equal(matrix[:13] @ matrix[:13].T, 28 * np.eye(13, dtype=int))
        np.testing.assert_array_equal(matrix[:, :13].T @ matrix[:, :13], 28 * np.eye(13, dtype=int))


def test_single_trial_distinguishes_planting_failure_and_invalid_input():
    small, large, _k, *_ = example()
    assert sample_two_axis_extension(small, large, large, rng=Random(4)) is None
    with pytest.raises(ValueError, match="smaller donor"):
        sample_two_axis_extension(large, large, large, rng=Random(4))


def test_smaller_planting_energy_changes_the_bias_cap_on_both_axes():
    small, large, other, *_ = example()
    # The one marked amplitude gives squared coordinate bias g/8 on each donor.
    assert sample_planted_suffix(large, 4, rng=Random(18)) is None
    word = sample_planted_suffix(large, 4, first_sign=1, planting_energy=2, rng=Random(18))
    assert word[0] == 1 and word.count(-1) % 2 == 1
    result = sample_two_axis_extension(small, large, other, planting_energy=2, rng=Random(18))
    assert isinstance(result, (TwoAxisWitness, ScoreDeficit))
    assert sample_two_axis_extension(small, large, other, planting_energy=4, rng=Random(18)) is None
    donor = np.asarray(sylvester(16))
    assert sample_planted_suffix(donor, 12, rng=Random(8)) == sample_planted_suffix(
        donor, 12, planting_energy=4, rng=Random(8))


def test_default_mark_count_tracks_the_chosen_energy():
    donor = np.asarray(sylvester(128))
    # The full gap would mark three rows. Energy eight marks just one.
    word = sample_planted_suffix(donor, 4, planting_energy=8, rng=Random(23))
    assert word is not None
    assert word == sample_planted_suffix(donor, 4, planting_energy=8,
                                         marked_count=1, rng=Random(23))


@pytest.mark.parametrize("invalid", [0, -1, 5, True, 2.5])
def test_energy_must_be_an_integer_between_one_and_the_gap(invalid):
    small, large, other, *_ = example()
    with pytest.raises(ValueError):
        sample_planted_suffix(large, 4, planting_energy=invalid, rng=Random(1))
    with pytest.raises(ValueError):
        sample_two_axis_extension(small, large, other, planting_energy=invalid, rng=Random(1))
