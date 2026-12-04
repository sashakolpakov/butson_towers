from fractions import Fraction

import numpy as np
import pytest

from theory.code.complementary_matrix_lengths import exact_length_plan, order_above, plan_length
from theory.code.complementary_matrix_packets import check_grams, cyclic_evaluation, spread_packet


def test_reserve_and_bounds_on_rational_inputs():
    for numerator in range(7, 2049):
        bound = Fraction(numerator, 7)
        for depth in range(4):
            plan = plan_length(bound, depth)
            spent = sum(step.exterior_exponent + 2 for step in plan.multipliers)
            assert plan.seed_exponent + spent == (numerator // 7).bit_length() - 1
            assert bound / 2 < plan.length <= bound
            assert plan.width_exponent <= 2 * depth + 1


def test_plan_expands_through_the_same_packet_identities():
    plan = plan_length(Fraction(255, 2), 2)
    assert plan.multipliers
    packet = plan.packet()
    assert (packet.length, packet.width) == (plan.length, 1 << plan.width_exponent)
    check_grams(packet.taps, 2 * packet.length)


def test_odd_part_decomposition_and_both_integer_grams():
    plan = exact_length_plan(7)
    polynomial = spread_packet(plan.packet())
    n = 7 << plan.width_exponent
    check_grams(polynomial, n)
    square = cyclic_evaluation(polynomial)
    assert np.all(np.abs(square) == 1)
    assert np.array_equal(square @ square.T, n * np.eye(n, dtype=np.int64))
    assert np.array_equal(square.T @ square, n * np.eye(n, dtype=np.int64))
    for q in (1, 2, 15, 16, 19, 2017, (1 << 385) + 69):
        plan = exact_length_plan(q)
        assert plan.centre + 2 * sum(p.length for p in plan.pieces) == q
        assert plan.width_exponent == 1 + sum(1 + p.width_exponent for p in plan.pieces)
    assert any(p.multipliers for p in exact_length_plan(15).pieces)


def test_bounded_expansion_and_depth():
    plan = plan_length(17, 10**20)
    assert plan.length <= 17
    with pytest.raises(ValueError, match="entry budget"):
        plan.packet(10**20)
    with pytest.raises(ValueError, match="positive integer length"):
        exact_length_plan(0)
    with pytest.raises(ValueError, match="depth"):
        plan_length(2, -1)


def test_order_above_uses_a_certified_progression_and_the_actual_odd_part():
    for lower in [*range(1, 257), (1 << 319) + 37]:
        order, plan, padding = order_above(lower)
        assert lower < order <= 1 << lower.bit_length()
        assert plan.length % 2 and padding >= 0
        assert order == plan.length << (plan.width_exponent + padding)
    with pytest.raises(ValueError, match="positive integer"):
        order_above(0)
