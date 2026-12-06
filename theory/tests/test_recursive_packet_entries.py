import numpy as np
import pytest

from theory.code.complementary_matrix_entries import IndexedHadamard
from theory.code.complementary_matrix_lengths import ExactLengthPlan, PacketPlan
from theory.code.complementary_matrix_packets import cyclic_evaluation, spread_packet
from theory.code.doubling_block_packets import exact_plan, weak_packet
from theory.code.friable_packet_lengths import (
    FactoredExterior, FriableLengthPlan, certificate_plan,
)
from theory.code.low_bit_packets import low_bit_packet


@pytest.mark.parametrize("plan", [
    certificate_plan(4), exact_plan(9), exact_plan(18),
    FriableLengthPlan(low_bit_packet(5, 3), ()),
])
def test_every_ordinary_entry_of_small_recursive_certificates(plan):
    literal = cyclic_evaluation(spread_packet(plan.packet()))
    indexed = IndexedHadamard(plan)
    assert (indexed.length, indexed.width) == (plan.length, 1 << plan.width_exponent)
    for row in range(indexed.order):
        np.testing.assert_array_equal(
            [indexed.entry(row, col) for col in range(indexed.order)], literal[row])


@pytest.mark.parametrize("reverse", [False, True])
def test_native_padding_of_wrapped_factors_in_both_product_positions(reverse):
    seed = PacketPlan(0, 0, ())
    narrow = ExactLengthPlan(3, 1, (seed,))
    wide = ExactLengthPlan(5, 1, (seed, seed))
    chunks = (wide, narrow) if reverse else (narrow, wide)
    # Both factors have a nontrivial colour mask. Padding must repeat the
    # completed narrow packet, including its colour permutation in each copy.
    plan = FactoredExterior(3, chunks)
    literal = plan.packet()
    indexed = IndexedHadamard(plan)
    assert (indexed.length, indexed.width) == (60, 32)
    for time, tap in enumerate(literal.taps):
        for transpose, matrix in ((False, tap), (True, tap.T)):
            for row, vector in enumerate(matrix):
                for other in np.flatnonzero(vector):
                    assert indexed.neighbour(time, row, literal.colours[other],
                                             transpose=transpose) == (other, vector[other])


def test_large_weak_and_exact_plans_use_only_the_certificate(monkeypatch):
    quotient = 3 << 64
    factors = {quotient: [[2] * 64] * 3}
    weak, exponent = weak_packet(quotient, max_quotient=2, witnesses=factors)
    target = 1 + ((1 + (quotient << 16)) << 8)
    exact = exact_plan(target, max_quotient=2, witnesses=factors)

    def no_materialization(*args):
        pytest.fail("direct indexing expanded a dense packet")

    for cls in (FactoredExterior, FriableLengthPlan, PacketPlan, ExactLengthPlan):
        monkeypatch.setattr(cls, "packet", no_materialization)

    for plan, length in ((weak, quotient << exponent), (exact, target)):
        indexed = IndexedHadamard(plan)
        assert indexed.length == length and indexed.order == length << plan.width_exponent
        assert indexed.order > 2**64
        for time in (0, 1, length // 2, length - 1):
            row = (time + 7) % indexed.width
            for colour in (0, 1):
                other, sign = indexed.neighbour(time, row, colour)
                assert sign in (-1, 1)
                assert (row, sign) in [
                    indexed.neighbour(time, other, c, transpose=True) for c in (0, 1)]
        columns = (0, indexed.order // 3, indexed.order - 2, indexed.order - 1)
        assert {indexed.entry(indexed.order - 1, col) for col in columns} == {-1, 1}
