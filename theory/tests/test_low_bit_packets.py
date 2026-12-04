import pytest

from theory.code.complementary_matrix_packets import check_grams
from theory.code.low_bit_packets import (
    LowBitPacket, ShiftedFactor, low_bit_packet, weighted_low_bit_packet,
)


@pytest.mark.parametrize("arity", [2, 3, 5, 12])
def test_all_residues_and_integer_bounds(arity):
    for bits in range(1, 11):
        depth, capacity = 0, 1
        while capacity < bits:
            depth += 1
            capacity *= arity
        modulus = 1 << bits
        for residue in range(1, modulus, 2):
            plan = low_bit_packet(residue, bits, arity)
            assert plan.odd_part % modulus == residue
            assert plan.odd_part % 2 == 1
            assert plan.length == plan.odd_part << plan.dyadic_exponent
            assert plan.dyadic_exponent <= min(bits - 1, (arity - 1) * depth)
            assert plan.width_exponent <= 1 + 2 * depth
            # Integer bound before replacing the tree depth by its logarithm.
            extra_cost = (1 + 2 * arity + arity**2 * (arity - 1)) * bits
            assert 2 * (plan.odd_part.bit_length() - 1) <= (
                (arity - 1) * bits * depth + 2 * extra_cost
            )


@pytest.mark.parametrize("residue,bits", [(1, 1), (5, 3), (13, 4), (15, 4)])
def test_dense_replay_matches_packet_dimensions_and_both_grams(residue, bits):
    plan = low_bit_packet(residue, bits, arity=2)
    packet = plan.packet()
    assert (packet.length, packet.width) == (plan.length, 1 << plan.width_exponent)
    check_grams(packet.taps, 2 * plan.length)


def test_nested_normalized_coefficient_and_an_unavailable_shift():
    plan = low_bit_packet(13, 4, arity=2)
    nested, = plan.factors
    assert (nested.shift, nested.coefficient.odd_part) == (2, 3)
    assert nested.exterior_doublings == 0
    assert nested.coefficient.dyadic_exponent == 1
    with pytest.raises(ValueError, match="insufficient dyadic shift"):
        LowBitPacket((ShiftedFactor(1, nested.coefficient),))


def test_large_normalized_residue_needs_no_coefficient_arrays():
    bits = 2049
    target = -(1 << 512) - (1 << 100) + 7
    plan = low_bit_packet(target, bits)
    assert (plan.odd_part - target) % (1 << bits) == 0
    assert plan == low_bit_packet(target + 3 * (1 << bits), bits)
    with pytest.raises(ValueError, match="entry budget"):
        plan.packet()


def test_unequal_split_uses_the_rounded_boundary_and_keeps_the_residue():
    bits = 32_768
    first_boundary = 16 * bits // 2906
    target = (1 + (1 << (first_boundary - 1))) * (1 + (17 << (first_boundary + 2)))
    low_factor, high_factor = weighted_low_bit_packet(target, bits).factors
    assert low_factor.shift == first_boundary - 1
    assert high_factor.shift == first_boundary + 2
    assert high_factor.coefficient.odd_part == 17
    plan = weighted_low_bit_packet(target - (1 << bits), bits)
    assert plan.factors == (low_factor, high_factor)
    assert plan.odd_part % (1 << bits) == target
    assert plan.dyadic_exponent <= 7 * (bits - 1).bit_length()


def test_weighted_rule_shares_the_dense_replay_at_small_bit_lengths():
    for residue in range(1, 16, 2):
        plan = weighted_low_bit_packet(residue, 4)
        assert plan == low_bit_packet(residue, 4, arity=8)
        packet = plan.packet()
        check_grams(packet.taps, 2 * plan.length)


@pytest.mark.parametrize("args", [(0, 3), (1, 0), (1, 3, 1), (1, 2.5), (3.5, 4)])
def test_invalid_representative_arguments(args):
    with pytest.raises(ValueError):
        low_bit_packet(*args)
