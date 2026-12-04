from fractions import Fraction
from itertools import combinations
import json
import subprocess
import sys

import pytest

from theory.code.signed_birkhoff_walk import (
    MAX_DRIFT_M, MAX_ENUM_M, MAX_M, MAX_STEPS, CoreState,
    drift_bound, exact_switch_statistics, global_drift, hitting_bound,
    parameters, repair_one_switch, run_walk, solution_certificate, verify_hadamard_bits,
)


def dense_energy(rows, m):
    """Independent dense definition: no tracked defects or switch formula."""
    return sum((sum(x*y for x, y in zip(a, b))-(m-1))**2
               for i, a in enumerate(rows) for j, b in enumerate(rows) if i != j)


def switched(rows, a, b, x, y):
    result = [row[:] for row in rows]
    for i, j in ((a, x), (a, y), (b, x), (b, y)):
        result[i][j] ^= 1
    return result


def zero_core(m):
    n = 4*m
    return [[int((i & j).bit_count() % 2 == 0) for j in range(1, n)]
            for i in range(1, n)]


def independent_statistics(rows, m, check_updates=False):
    state = CoreState(rows, m)
    before = dense_energy(rows, m)
    assert state.energy == before
    increments = []
    for a, b in combinations(range(len(rows)), 2):
        for x, y in combinations(range(len(rows)), 2):
            legal = rows[a][x] == rows[b][y] != rows[a][y] == rows[b][x]
            predicted = state.switch_delta(a, b, x, y)
            if not legal:
                assert predicted is None
                continue
            after_rows = switched(rows, a, b, x, y)
            actual = dense_energy(after_rows, m)-before
            assert predicted == actual
            s = sum(p != q for p, q in zip(rows[a], rows[b]))//2
            t = sum(row[x] != row[y] for row in rows)//2
            assert abs(actual) <= 8*(s-1)*(t-1)
            # Reversing either orientation denotes the same actual switch.
            assert state.switch_delta(b, a, x, y) == actual
            assert state.switch_delta(a, b, y, x) == actual
            if check_updates:
                moved = CoreState(rows, m)
                assert moved.apply_switch(a, b, x, y) == actual
                assert moved.rows() == after_rows
                assert moved.energy == before+actual
                assert moved.audit()
            increments.append(actual)
    h = len(rows)*(len(rows)-1)//2
    mean = Fraction(sum(increments), h*h)
    second = Fraction(sum(x*x for x in increments), h*h)
    return dict(mean=mean, second=second, variance=second-mean*mean,
                legal=len(increments), increments=increments)


@pytest.mark.parametrize('kind', ['band', 'scrambled', 'zero'])
def test_every_order_seven_proposal_against_independent_dense_energy(kind):
    rows = CoreState.cyclic(2).rows()
    if kind == 'scrambled':
        report = run_walk(2, 37, 71, 'unbiased')
        rows = [[(int(mask, 16) >> j) & 1 for j in range(7)]
                for mask in report['final_core_rows_hex']]
    elif kind == 'zero':
        rows = zero_core(2)
    independent_statistics(rows, 2, check_updates=True)


@pytest.mark.parametrize('m', [2, 3, 4])
@pytest.mark.parametrize('control', ['band', 'switched'])
def test_full_drift_and_variance_match_independent_move_enumeration(m, control):
    state = CoreState.cyclic(m)
    if control == 'switched':
        # A deterministic legal move; the control does not require a Hadamard seed.
        a, b = 0, m
        A = [j for j in range(state.v) if state.rows()[a][j] > state.rows()[b][j]]
        B = [j for j in range(state.v) if state.rows()[a][j] < state.rows()[b][j]]
        state.apply_switch(a, b, A[0], B[-1])
    actual = independent_statistics(state.rows(), m)
    formula = global_drift(state)
    replay = exact_switch_statistics(state)
    assert actual['mean'] == formula['mean_delta'] == replay['mean_delta']
    assert actual['second'] == replay['second_moment']
    assert actual['variance'] == replay['variance'] <= formula['variance_upper']
    assert actual['legal'] == formula['legal_rectangles'] == replay['legal_rectangles']
    assert formula['mean_delta'] <= formula['drift_upper']


def test_solution_certificate_checks_both_full_dense_grams():
    state = CoreState(zero_core(2), 2)
    certificate = solution_certificate(state)
    assert certificate['row_gram_checked'] and certificate['column_gram_checked']
    n = certificate['order']
    rows = [[1 if (int(mask, 16) >> j) & 1 else -1 for j in range(n)]
            for mask in certificate['rows_hex']]
    for vectors in (rows, list(zip(*rows))):
        for i, a in enumerate(vectors):
            for j, b in enumerate(vectors):
                assert sum(x*y for x, y in zip(a, b)) == (n if i == j else 0)
    report = run_walk(2, 100, 17, initial_rows=state.rows())
    assert report['proposals'] == 0
    assert report['solution_found']
    assert report['hadamard_certificate'] == certificate
    with pytest.raises(ValueError, match='zero energy'):
        solution_certificate(CoreState.cyclic(2))


def test_exact_near_solution_positive_drift_and_rare_descent_control():
    m = 4
    state = CoreState(zero_core(m), m)
    before = exact_switch_statistics(state)
    assert before['mean_delta'] == Fraction(8*(m-1)*m*m, 105)
    state.apply_switch(0, 1, 0, 1)
    assert state.energy == 8*(m-1)
    actual = independent_statistics(state.rows(), m)
    assert actual['mean'] == global_drift(state)['mean_delta'] > 0
    assert sum(delta < 0 for delta in actual['increments']) == 1
    assert sum(delta == 0 for delta in actual['increments']) == 12
    assert len(actual['increments']) == 1692


@pytest.mark.parametrize('m', [2, 4, 8])
def test_one_switch_terminal_repair_and_both_gram_certificates(m):
    state = CoreState(zero_core(m), m)
    state.apply_switch(0, 1, 0, 1)
    assert state.energy == 8*(m-1)
    certificate = repair_one_switch(state)
    assert certificate is not None and state.energy == 0
    assert state.audit()
    assert certificate['row_gram_checked'] and certificate['column_gram_checked']
    masks = [int(mask, 16) for mask in certificate['rows_hex']]
    assert verify_hadamard_bits(masks) == certificate
    n = 4*m
    rows = [[1 if (mask >> j) & 1 else -1 for j in range(n)] for mask in masks]
    for vectors in (rows, list(zip(*rows))):
        for i, a in enumerate(vectors):
            for j, b in enumerate(vectors):
                assert sum(x*y for x, y in zip(a, b)) == (n if i == j else 0)


def test_terminal_repair_failure_does_not_mutate_a_regular_state():
    state = CoreState.cyclic(4)
    snapshot = (state.rows(), state.columns[:], [row[:] for row in state.defect], state.energy)
    assert repair_one_switch(state) is None
    assert (state.rows(), state.columns, state.defect, state.energy) == snapshot


@pytest.mark.parametrize('policy', ['unbiased', 'downhill'])
def test_seeded_bounded_walk_replays_margins_energy_and_counts(policy):
    first = run_walk(3, 300, 73, policy, checkpoint_interval=17)
    assert first == run_walk(3, 300, 73, policy, checkpoint_interval=17)
    rows = [[(int(mask, 16) >> j) & 1 for j in range(11)]
            for mask in first['final_core_rows_hex']]
    assert CoreState(rows, 3).energy == dense_energy(rows, 3) == first['final_energy']
    assert sum(first['counts'].values()) == first['proposals'] <= 300
    assert first['invariants_replayed']
    assert not first['general_hadamard_existence_proved']
    if policy == 'downhill':
        assert first['counts']['accepted_increasing'] == 0
        assert all(a['energy'] >= b['energy'] for a, b in
                   zip(first['history'], first['history'][1:]))


def test_metropolis_seeded_uphill_walk_and_absorbed_certificate():
    report = run_walk(3, 300, 73, 'metropolis', temperature=100)
    assert report == run_walk(3, 300, 73, 'metropolis', temperature=100)
    assert report['temperature'] == 100.0
    assert report['counts']['accepted_increasing'] > 0
    rows = [[(int(mask, 16) >> j) & 1 for j in range(11)]
            for mask in report['final_core_rows_hex']]
    assert CoreState(rows, 3).energy == dense_energy(rows, 3) == report['final_energy']
    assert sum(report['counts'].values()) == report['proposals']
    exact = run_walk(2, 100, 17, 'metropolis', initial_rows=zero_core(2), temperature=4)
    assert exact['proposals'] == 0 and exact['solution_found']
    assert exact['hadamard_certificate']['row_gram_checked']
    assert exact['hadamard_certificate']['column_gram_checked']


@pytest.mark.parametrize('m', [2, 4, 101, 1000000])
def test_exact_hitting_budget_is_for_cubic_energy_only(m):
    bound = drift_bound(m, 0)
    hit = hitting_bound(m, Fraction(1, 1000))
    ratio = Fraction(bound['maximum_energy'], 1)/bound['energy_star']
    # The proof uses (1-b)^T <= exp(-bT) <= 2^(-bT).
    exponent = bound['b']*hit['block_length']
    assert 2**(exponent.numerator//exponent.denominator) >= ratio
    assert hit['proposal_budget'] == hit['block_length']*hit['blocks']
    assert hit['target_energy'] == 4*bound['energy_star']
    assert hit['failure_probability_upper'] <= Fraction(1, 1000)
    assert not hit['proves_zero_energy']


@pytest.mark.parametrize('m', [True, 1, 0, -1, 2.0, '2', None])
def test_invalid_parameters(m):
    with pytest.raises(ValueError):
        parameters(m)


def test_invalid_binary_margins_switches_and_resource_limits():
    rows = CoreState.cyclic(2).rows()
    for bad in (rows[:-1], [[True]*7]*7, [[2]*7]*7):
        with pytest.raises(ValueError):
            CoreState(bad, 2)
    broken = [row[:] for row in rows]
    broken[0][0] ^= 1
    with pytest.raises(ValueError, match='row margin'):
        CoreState(broken, 2)
    with pytest.raises(ValueError, match='column margin'):
        CoreState([rows[0][:] for _ in range(7)], 2)
    state = CoreState(rows, 2)
    for indices in ((0, 0, 1, 2), (0, 1, 2, 2), (-1, 1, 2, 3),
                    (0, 1, 2, 7), (True, 1, 2, 3), (0, 1, 2, 3.0)):
        with pytest.raises(ValueError):
            state.switch_delta(*indices)
    with pytest.raises(ValueError, match='not alternating'):
        state.apply_switch(0, 1, 0, 1)
    with pytest.raises(ValueError, match='dense state budget'):
        CoreState.cyclic(MAX_M+1)
    with pytest.raises(ValueError, match='drift audit budget'):
        global_drift(CoreState.cyclic(MAX_DRIFT_M+1))
    with pytest.raises(ValueError, match='switch budget'):
        exact_switch_statistics(CoreState.cyclic(MAX_ENUM_M+1))
    with pytest.raises(ValueError, match='sign-matrix'):
        verify_hadamard_bits([16]*4)
    with pytest.raises(ValueError, match='Gram'):
        verify_hadamard_bits([15]*4)
    with pytest.raises(ValueError, match='order budget'):
        verify_hadamard_bits([0]*(4*MAX_M+1))


@pytest.mark.parametrize('kwargs', [
    {'steps': -1}, {'steps': True}, {'steps': MAX_STEPS+1},
    {'m': MAX_M, 'steps': MAX_STEPS}, {'seed': True}, {'policy': 'greedy'},
    {'m': MAX_M, 'steps': 1000, 'checkpoint_interval': 1},
    {'checkpoint_interval': 0}, {'checkpoint_interval': 1.5},
])
def test_invalid_walk_requests(kwargs):
    with pytest.raises(ValueError):
        run_walk(**kwargs)


@pytest.mark.parametrize('temperature', [None, True, 0, -1, float('inf'),
                                        float('-inf'), float('nan'), '4', 10**1000])
def test_invalid_metropolis_temperatures(temperature):
    with pytest.raises(ValueError, match='temperature'):
        run_walk(steps=0, policy='metropolis', temperature=temperature)


@pytest.mark.parametrize('policy', ['unbiased', 'downhill'])
def test_temperature_must_not_be_silently_unused(policy):
    with pytest.raises(ValueError, match='only'):
        run_walk(steps=0, policy=policy, temperature=4)


@pytest.mark.parametrize('epsilon', [0, 1, -1, Fraction(3, 2), 0.01, True])
def test_invalid_hitting_probabilities(epsilon):
    with pytest.raises(ValueError):
        hitting_bound(4, epsilon)


def test_invalid_energy_bounds():
    for value in (-1, True, Fraction(1, 2), 10**9):
        with pytest.raises(ValueError):
            drift_bound(4, value)


def test_cli_emits_a_finite_run_and_refuses_overwrite(tmp_path):
    output = tmp_path/'walk.json'
    command = [sys.executable, '-m', 'theory.code.signed_birkhoff_walk',
               '--steps', '0', '--output', str(output)]
    completed = subprocess.run(command, check=True, capture_output=True, text=True)
    report = json.loads(completed.stdout)
    assert report == json.loads(output.read_text())
    assert report['m'] == 4 and report['proposals'] == 0
    assert not report['solution_found']
    again = subprocess.run(command, capture_output=True, text=True)
    assert again.returncode != 0
