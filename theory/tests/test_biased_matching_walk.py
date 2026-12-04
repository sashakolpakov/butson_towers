from fractions import Fraction
from itertools import chain
import json
import subprocess
import sys

import pytest

from theory.code.biased_matching_walk import (
    MAX_SOURCE_ORDER, biased_matching_walk, matching_mixture, matching_weights,
    steps_per_mode,
)


def source(h):
    return [[(-1)**(i & j).bit_count() for j in range(h)] for i in range(h)]


def test_integer_mixture_reconstructs_every_transition_marginal():
    weights = [[0, 4, 1, 1], [3, 1, 2, 0], [2, 0, 3, 1], [1, 1, 0, 4]]
    mixture = list(matching_mixture(weights))
    restored = [[0] * 4 for _ in weights]
    for mass, perm in mixture:
        assert set(perm) == set(range(4))
        for i, j in enumerate(perm):
            assert weights[i][j] > 0
            restored[i][j] += mass
    assert sum(mass for mass, _ in mixture) == 6
    assert restored == weights
    assert len(mixture) > 1


def test_forced_favored_mass_and_exact_residual_flow():
    allowed = [[1, 1, 0], [0, 1, 1], [1, 0, 1]]
    favored = [[0, 1, 0], [0, 0, 1], [0, 0, 0]]
    weights, denominator, fallback = matching_weights(allowed, favored)
    assert denominator == 1 + 10*2 and not fallback
    for i in range(3):
        for j in range(3):
            assert weights[i][j] >= favored[i][j]
            if not allowed[i][j]:
                assert weights[i][j] == 0
    assert all(sum(vector) == denominator for vector in chain(weights, zip(*weights)))


def test_infeasible_favored_matching_falls_back_to_regular_support():
    allowed = [[0, 1, 1], [1, 0, 1], [1, 1, 0]]
    favored = [[0, 1, 0], [1, 0, 0], [0, 0, 0]]
    # These two prescribed edges leave row 2 only its forbidden diagonal.
    weights, denominator, fallback = matching_weights(allowed, favored, denominator=1)
    assert fallback and denominator == 2 and weights == allowed


def test_float_indicators_cannot_enter_the_integer_matching_law():
    with pytest.raises(ValueError, match='integer binary'):
        matching_weights([[1.0]], [[1]])


def test_schedule_exact_nearest_integer():
    for n in range(8, 513, 4):
        q = steps_per_mode(n)
        center2 = Fraction((n-1)**2, 16*n)
        assert Fraction((2*q - 1)**2, 4) <= center2 < Fraction((2*q + 1)**2, 4)


def energy(vectors):
    return sum(sum(x*y for x, y in zip(a, b))**2
               for i, a in enumerate(vectors) for j, b in enumerate(vectors) if i != j)


def test_record_replays_fixed_margins_every_draw_and_both_grams():
    import numpy as np

    h, n = 32, 28
    report = biased_matching_walk(source(h), n)
    assert report['source_certificate']['row_gram_checked']
    assert report['source_certificate']['column_gram_checked']
    assert report['initial_energy'] == 504
    assert [step['energy'] for step in report['steps']] == [808, 964, 936, 976]
    assert report['exact_counts_below_half_scale'] == [4, 5, 7, 6, 7]
    assert len(report['steps']) == (h-n)*steps_per_mode(n)
    assert report['seed'] == 20261201
    v = n-1
    masks = [int(mask, 16) for mask in report['initial_core_rows_hex']]
    def direct_peaks(matrix):
        def peak(vectors):
            return max(abs(sum(x*y for x, y in zip(a, b))) for i, a in enumerate(vectors)
                       for b in vectors[i+1:])

        return dict(rows=peak(matrix), columns=peak(list(zip(*matrix))))

    initial = [[1]*n] + [[1] + [2*((row >> j) & 1)-1 for j in range(v)] for row in masks]
    assert report['peak_absolute_correlations'][0] == direct_peaks(initial)
    for time, step in enumerate(report['steps']):
        assert step['source_index'] == n + time//steps_per_mode(n)
        remove, add = step['remove'], step['add']
        assert sorted(remove) == sorted(add) == list(range(v))
        for i, (old, new) in enumerate(zip(remove, add)):
            assert (masks[i] >> old) & 1 and not ((masks[i] >> new) & 1)
            masks[i] ^= (1 << old) | (1 << new)
        signed = [[1]*n] + [[1] + [2*((row >> j) & 1)-1 for j in range(v)] for row in masks]
        assert all(sum(vec) == 0 for vec in chain(signed[1:], list(zip(*signed))[1:]))
        assert energy(signed) == energy(list(zip(*signed))) == 16*step['energy']
        assert report['peak_absolute_correlations'][time + 1] == direct_peaks(signed)
        singular_values = np.linalg.svd(signed, compute_uv=False)
        assert min(abs(singular_values - n**0.5/2)) > 1e-8
        assert sum(singular_values < n**0.5/2) == report['exact_counts_below_half_scale'][time + 1]
        assert step['remove_denominator'] == step['add_denominator'] == step['proposed_denominator']
    assert [hex(row) for row in masks] == report['final_core_rows_hex']
    assert report['fallback_count'] == 0
    assert report['final_row_gram_energy'] == report['final_column_gram_energy'] == 16*976
    assert report['hadamard_certificate'] is None
    final = report['final_numerical_singular_values']
    assert final['condition_number'] == pytest.approx(final['maximum']/final['minimum'])


def test_seed_replay_and_zero_gap_certificate():
    first = biased_matching_walk(source(16), 12, seed=17)
    assert first['steps'] == biased_matching_walk(source(16), 12, seed=17)['steps']
    assert first['steps'] != biased_matching_walk(source(16), 12, seed=18)['steps']
    exact = biased_matching_walk(source(8), 8)
    assert exact['steps'] == [] and exact['final_energy'] == 0
    assert exact['exact_counts_below_half_scale'] == [0]
    assert exact['hadamard_certificate']['row_gram_checked']
    assert exact['hadamard_certificate']['column_gram_checked']


@pytest.mark.parametrize('weights', [[[1, 0], [1, 0]], [[0]], [[-1]], [[0.5]], [[]]])
def test_rejects_invalid_matching_weights(weights):
    with pytest.raises(ValueError):
        list(matching_mixture(weights))


def test_source_bound_and_cli(tmp_path):
    with pytest.raises(ValueError, match='bounded'):
        biased_matching_walk([[]] * (MAX_SOURCE_ORDER+1), 8)
    output = tmp_path / 'matching.json'
    subprocess.run([sys.executable, '-m', 'theory.code.biased_matching_walk', '--source-order', '8',
                    '--target-order', '8', '--output', str(output)], check=True)
    assert json.loads(output.read_text())['final_row_gram_energy'] == 0


def test_deterministic_path_against_rational_full_dilation():
    from sympy import Matrix, Rational, zeros

    h, n = 16, 12
    literal = source(h)
    report = biased_matching_walk(literal, n, policy='deterministic')
    v = n-1
    assert report['schatten_power'] == 10 and 'seed' not in report
    rows = [[(int(bits, 16) >> j) & 1 for j in range(v)] for bits in report['initial_core_rows_hex']]
    accumulated = zeros(2*v)
    strict = 0
    for step in report['steps']:
        k = step['source_index']
        # Construct the requested one/zero supports directly from the recorded state.
        laws = []
        for value, key in [(1, 'remove'), (0, 'add')]:
            allowed = [[x == value for x in row] for row in rows]
            favored = [[allowed[i][j] and literal[i+1][k]*literal[k][j+1] == (1-2*value)
                        for j in range(v)] for i in range(v)]
            weights, den, fallback = matching_weights(allowed, favored, denominator=step['proposed_denominator'])
            assert den == step[key+'_denominator'] and fallback == step[key+'_fallback']
            laws.append(Matrix(weights)/den)
        gradient = accumulated**(report['schatten_power'] - 1)
        for weights, key in zip(laws, ['remove', 'add']):
            den = step[key+'_denominator']
            candidates = list(matching_mixture([[int(x*den) for x in row] for row in weights.tolist()]))
            scores = [sum(gradient[i, v+j] for i, j in enumerate(perm)) for mass, perm in candidates]
            extreme = max(scores) if key == 'remove' else min(scores)
            assert step[key] == candidates[scores.index(extreme)][1]
        actual = zeros(v)
        for i, (old, new) in enumerate(zip(step['remove'], step['add'])):
            assert rows[i][old] == 1 and rows[i][new] == 0
            rows[i][old], rows[i][new] = 0, 1
            actual[i, old], actual[i, new] = -2, 2
        centered = actual - 2*(laws[1] - laws[0])
        increment = zeros(2*v)
        increment[:v, v:] = centered
        increment[v:, :v] = centered.T
        trace = (gradient*increment).trace()
        assert trace == Rational(*step['directional_trace']) and trace <= 0
        strict += int(bool(trace < 0))
        accumulated += increment
    assert strict == 3
    assert report['final_energy'] == 84
    assert report['exact_counts_below_half_scale'] == [2, 2, 3, 2, 3]


def test_deterministic_centering_handles_two_different_actual_denominators():
    from theory.code.biased_matching_walk import _DeterministicRounding

    allowed = [[0, 1, 1], [1, 0, 1], [1, 1, 0]]
    constrained = [[0, 1, 0], [1, 0, 0], [0, 0, 0]]
    donor_weights, donor_den, donor_fallback = matching_weights(allowed, constrained, denominator=1)
    add_weights = [[3, 0, 0], [0, 3, 0], [0, 0, 3]]
    rounding = _DeterministicRounding(3)
    old, new, trace = rounding.choose(donor_weights, donor_den, add_weights, 3)
    assert donor_fallback and donor_den == 2 and trace == 0
    for i in range(3):
        for j in range(3):
            observed = Fraction(rounding.numerator[i, j], rounding.denominator)
            mean_sign = 2*(Fraction(add_weights[i][j], 3) - Fraction(donor_weights[i][j], donor_den))
            assert observed == 2*(int(new[i] == j)-int(old[i] == j)) - mean_sign


def test_deterministic_power_boundaries_and_seed_independence():
    from theory.code.biased_matching_walk import _DeterministicRounding

    assert [_DeterministicRounding(v).power for v in (3, 4, 5, 7, 8, 9)] == [6, 6, 8, 8, 8, 10]
    first = biased_matching_walk(source(16), 12, policy='deterministic', seed=31)
    assert first['steps'] == biased_matching_walk(source(16), 12, policy='deterministic', seed=47)['steps']
    with pytest.raises(ValueError, match='policy'):
        biased_matching_walk(source(16), 12, policy='unrecognized')
