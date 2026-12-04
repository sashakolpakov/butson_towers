"""Independent finite controls for the interval-count arithmetic packet."""

from collections import defaultdict
import json
import subprocess
import sys

import pytest

from theory.code.density_checks import grammar_checks, ledger_check, report, source_orders, v2
from theory.code.existence_product_closure import exponent_catalogue


def is_prime_power_by_trial_division(n):
    """Reference predicate that does not use the sieve under test."""
    divisor = 2
    while divisor * divisor <= n and n % divisor:
        divisor += 1
    if divisor * divisor > n:
        return n >= 2
    while n % divisor == 0:
        n //= divisor
    return n == 1


def naive_source_orders(limit, t):
    parameters = defaultdict(list)
    for q in range(5, limit // (2 * t)):
        if q % 4 != 1 or not is_prime_power_by_trial_division(q):
            continue
        n, r = 2 * t * (q + 1), 0
        while n <= limit:
            parameters[n].append((q, r))
            n *= q
            r += 1
    return dict(parameters)


def test_source_sieve_agrees_with_independent_trial_division():
    parameters, main = source_orders(10_000, 1)
    assert parameters == naive_source_orders(10_000, 1)
    # Include higher prime powers, while rejecting non-prime-power composites.
    assert (9, 0) in parameters[20]
    assert (25, 0) in parameters[52]
    assert (49, 0) in parameters[100]
    assert (81, 0) in parameters[164]
    assert 44 not in parameters  # q=21, r=0 is not admissible.
    assert 20 not in main


def test_parameter_collision_is_counted_as_one_order():
    parameters, main = source_orders(60, 1)
    assert parameters[60] == [(5, 1), (29, 0)]
    assert 60 in main
    assert sum(map(len, parameters.values())) > len(parameters)
    data = report(60, 1, None)
    assert data["collision_count"] == 1
    assert data["parameter_pairs_through_maximum"] == len(parameters) + 1


@pytest.mark.parametrize("t", [3, 6, 631])
def test_general_design_parameter_scales_orders_and_exact_power_of_two(t):
    baseline, prime_baseline = source_orders(1000, 1)
    parameters, main = source_orders(1000 * t, t)
    assert parameters == {t * n: pairs for n, pairs in baseline.items()}
    assert main == {t * n for n in prime_baseline}
    assert {v2(n) for n in parameters} == {2 + v2(t)}


def test_closed_cost_matches_independent_mixed_tree_optimizer():
    # The existing optimizer enumerates child partitions, rather than using
    # the new recurrence or its proposed ceiling formula.
    exponents, _ = exponent_catalogue(24)
    for leaves, exponent in exponents.items():
        assert exponent == 2 + (7 * (leaves - 1) + 10) // 11
    data = grammar_checks(128)
    assert data["all_dynamic_programming_checks_passed"]
    assert data["cost_for_k_source_leaves"] == {
        "1": 0, "2": 1, "4": 2, "12": 7, "64": 41,
    }


@pytest.mark.parametrize("limit,t", [(-1, 1), (100, 0), (100, -1), (100, True)])
def test_invalid_source_arithmetic_parameters_are_rejected(limit, t):
    with pytest.raises(ValueError):
        source_orders(limit, t)


def test_report_requires_the_declared_collision_control():
    with pytest.raises(ValueError, match="collision control"):
        report(59, 1, None)


def test_ledger_audit_rejects_repeated_known_order(tmp_path):
    ledger = tmp_path / "ledger.json"
    ledger.write_text(json.dumps({
        "completed_new_real_orders": [12],
        "completed_known_real_orders": [4, 4],
    }))
    with pytest.raises(ValueError, match="Duplicate known-order"):
        ledger_check(ledger)


def test_ledger_integrity_gate_remains_active_with_python_optimization(tmp_path):
    ledger = tmp_path / "ledger.json"
    ledger.write_text(json.dumps({
        "completed_new_real_orders": [12],
        "completed_known_real_orders": [4, 4],
    }))
    completed = subprocess.run([
        sys.executable, "-O", "-m", "theory.code.density_checks",
        "--t", "1", "--limit", "60", "--ledger", str(ledger),
    ], capture_output=True, text=True, check=False)
    assert completed.returncode == 1
    assert "Duplicate known-order ledger entry" in completed.stderr
