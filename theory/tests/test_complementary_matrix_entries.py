import numpy as np
import pytest

from theory.code.complementary_matrix_entries import IndexedHadamard, _golay_sign
from theory.code.complementary_matrix_lengths import (
    ExactLengthPlan, Multiplier, PacketPlan, exact_length_plan,
)
from theory.code.complementary_matrix_packets import cyclic_evaluation, spread_packet
from theory.code.symmetric_hadamard_orders import golay_pair


def test_dyadic_golay_sign_at_each_word_position():
    for length in (1, 2, 4, 8, 16, 32, 64):
        for second, word in enumerate(golay_pair(length)):
            assert tuple(_golay_sign(length, j, second) for j in range(length)) == word


@pytest.mark.parametrize("length", (1, 2, 5, 7, 13))
def test_every_sign_matches_dense_ordinary_hadamard(length):
    plan = exact_length_plan(length)
    witness = IndexedHadamard(plan)
    dense = cyclic_evaluation(spread_packet(plan.packet()))
    assert dense.shape == (witness.order, witness.order)
    for row in range(witness.order):
        actual = [witness.entry(row, column) for column in range(witness.order)]
        np.testing.assert_array_equal(actual, dense[row])


def test_all_signed_neighbours_in_both_directions_of_nested_multiplier():
    # A nonleaf middle forces a five-bit exterior seed and pad/relabel operations.
    seed = PacketPlan(0, 0, ())
    inner = PacketPlan(1, 0, (Multiplier(0, seed),))
    outer = PacketPlan(2, 0, (Multiplier(0, inner),))
    plan = ExactLengthPlan(2*outer.length+1, 1, (outer,))
    dense = plan.packet()
    witness = IndexedHadamard(plan)
    assert witness.width == 128
    for time, tap in enumerate(dense.taps):
        for transpose, matrix in ((False, tap), (True, tap.T)):
            for row, vector in enumerate(matrix):
                labels = np.flatnonzero(vector)
                for label in labels:
                    answer = witness.neighbour(time, row, int(dense.colours[label]), transpose=transpose)
                    assert answer == (label, vector[label])


def test_long_certificates_and_arbitrary_integer_indices():
    seed = PacketPlan(0, 0, ())
    count = 1050
    deep = ExactLengthPlan(2*count+1, 1, (seed,)*count)
    witness = IndexedHadamard(deep)
    assert witness.width == 2**(2*count+1)
    # The central tap visits the whole wrap chain and the zero Walsh column.
    assert witness.entry(count*witness.width, 0) == 1
    for row, col in ((1, witness.order-1), (witness.order-11, 19)):
        assert witness.entry(row, col) in (-1, 1)

    outer = PacketPlan(1, 0, (Multiplier(0, seed),)*count)
    length = 2*6**count+1
    wide_time = IndexedHadamard(ExactLengthPlan(length, 1, (outer,)))
    assert wide_time.length == length
    assert wide_time.entry(0, 0) == 1
    assert wide_time.entry(wide_time.order-1, wide_time.order//3) in (-1, 1)


def test_index_bounds_and_inconsistent_length():
    bad = ExactLengthPlan(2, 1, ())
    with pytest.raises(ValueError, match="length disagrees"):
        IndexedHadamard(bad)
    witness = IndexedHadamard(exact_length_plan(3))
    for row, col in ((-1, 0), (witness.order, 0), (0, witness.order)):
        with pytest.raises(ValueError, match="out of range"):
            witness.entry(row, col)
    with pytest.raises(ValueError, match="out of range"):
        witness.neighbour(0, 0, 2)
    with pytest.raises(TypeError):
        witness.entry(0.5, 1)


def test_optional_doublings_use_walsh_as_outer_kronecker_factor():
    plan = exact_length_plan(3)
    base = cyclic_evaluation(spread_packet(plan.packet()))
    walsh = np.array([[1, 1, 1, 1], [1, -1, 1, -1],
                      [1, 1, -1, -1], [1, -1, -1, 1]])
    expected = np.kron(walsh, base)
    witness = IndexedHadamard(plan, extra_doublings=2)
    assert (witness.length, witness.width, witness.order) == (3, 8, 96)
    for row in range(witness.order):
        np.testing.assert_array_equal([witness.entry(row, col) for col in range(witness.order)],
                                      expected[row])
    with pytest.raises(ValueError, match="nonnegative"):
        IndexedHadamard(plan, extra_doublings=-1)
    with pytest.raises(TypeError):
        IndexedHadamard(plan, extra_doublings=1.5)
