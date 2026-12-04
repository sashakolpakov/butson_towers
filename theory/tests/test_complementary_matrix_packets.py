import numpy as np
import pytest

from theory.code.complementary_matrix_packets import (
    Packet, check_grams, cyclic_evaluation, dense_polynomial, dyadic_packet,
    packet_kernel, packet_product, packet_sum, packet_with_terminal_word,
    packet_wrap, spread_packet,
)


def assert_packet(packet):
    assert np.isin(packet.taps, (-1, 0, 1)).all()
    for tap in packet.taps:
        for row_axis in (tap, tap.T):
            for row in row_axis:
                neighbours = np.flatnonzero(row)
                assert sorted(packet.colours[neighbours].tolist()) == [0, 1]
    check_grams(packet.taps, 2*packet.length)


def test_literal_dyadic_taps_and_outer_reversal():
    one = dyadic_packet(1)
    two = dyadic_packet(2)
    np.testing.assert_array_equal(one.taps, [[[1, 1], [-1, 1]]])
    np.testing.assert_array_equal(two.taps, [[[1, -1], [-1, 1]], [[1, 1], [1, 1]]])
    for packet in (one, two, dyadic_packet(4, width=6)):
        assert_packet(packet)

    added = packet_sum(1, two)
    assert (added.length, added.width) == (4, 8)
    np.testing.assert_array_equal(added.colours, [0, 1, 1, 0, 0, 1, 1, 0])
    zero = np.zeros((4, 4), dtype=int)
    eye = np.eye(2, dtype=int)
    first = np.kron([[1, 1], [1, 1]], eye)
    last = np.kron([[1, -1], [-1, 1]], eye)
    np.testing.assert_array_equal(added.taps[0], np.block([[first, zero], [zero, last.T]]))
    np.testing.assert_array_equal(added.taps[-1], np.block([[last, zero], [zero, first.T]]))
    for i, centre in enumerate(two.taps):
        top = np.kron(eye, centre)
        bottom = -np.kron(eye, two.taps[-1-i].T)
        np.testing.assert_array_equal(added.taps[i+1], np.block([[zero, top], [bottom, zero]]))
    assert_packet(added)


def test_product_from_independent_polynomial_coefficients_and_colour_cascade():
    left = packet_sum(2, dyadic_packet(1))
    right = dyadic_packet(2, width=8)
    result = packet_product(left, right)
    assert (result.length, result.width) == (20, 8)
    assert_packet(result)
    # Align the two balanced colourings explicitly before applying the two delays.
    order = [0, 1, 3, 2, 4, 5, 7, 6]
    np.testing.assert_array_equal(right.colours[order], left.colours)
    aligned = right.taps[:, order, :][:, :, order]
    expected = np.zeros_like(result.taps)
    for i, a in enumerate(left.taps):
        for j, b in enumerate(aligned):
            for e in (0, 1):
                time = 2*right.length*i + e*right.length + j
                expected[time] += a @ np.diag((left.colours == e).astype(int)) @ b
    np.testing.assert_array_equal(result.taps, expected)
    raised = packet_sum(1, result)
    assert (raised.length, raised.width) == (22, 32)
    assert_packet(raised)


def test_mixed_factor_kernel_all_entries_both_grams_and_full_cyclic_square():
    first = dyadic_packet(2)
    second = packet_sum(1, dyadic_packet(1))
    sources = (first, second)
    gram_length = first.length + second.length
    taps, colours = packet_kernel(sources)
    assert taps.shape == (2*gram_length, 64, 64)
    expected_colours = [int(first.colours[a]) ^ int(second.colours[b])
                        for _ in range(4) for a in range(2) for b in range(8)]
    np.testing.assert_array_equal(colours, expected_colours)

    # Enumerate the two Walsh-paired bit rows independently of tensor assembly.
    bit_pairs = ((0, 3), (1, 2), (1, 2), (0, 3))
    schedule = [(axis, tap) for axis, source in enumerate(sources) for tap in source.taps]
    for time, coefficient in enumerate(taps):
        negative = time < gram_length
        index = gram_length-1-time if negative else time-gram_length
        axis, local = schedule[index]
        if negative:
            local = local.T
        flip = 2 >> axis
        for row in range(64):
            bit_row, inside = divmod(row, 16)
            a, b = divmod(inside, 8)
            u, v = bit_pairs[bit_row]
            source = u if bool(u & flip) == negative else v
            sign = -1 if bit_row >= 2 and source == v else 1
            if axis == 1 and source & 2:
                sign *= -1
            expected = np.zeros(64, dtype=int)
            start = (source ^ flip)*16
            if axis == 0:
                expected[start+b:start+16:8] = sign*local[a]
            else:
                expected[start+8*a:start+8*a+8] = sign*local[b]
            np.testing.assert_array_equal(coefficient[row], expected)
            assert sorted(colours[np.flatnonzero(expected)].tolist()) == [0, 1]
    check_grams(taps, 4*gram_length)

    dense = dense_polynomial(sources)
    assert np.isin(dense, (-1, 1)).all()
    order = 2*gram_length*64
    check_grams(dense, order)
    final = cyclic_evaluation(dense)
    assert final.shape == (order, order)
    shift = np.roll(np.eye(len(dense), dtype=int), shift=1, axis=0)
    literal = sum(np.kron(np.linalg.matrix_power(shift, j), tap) for j, tap in enumerate(dense))
    np.testing.assert_array_equal(final, literal)
    identity = order*np.eye(order, dtype=np.int64)
    np.testing.assert_array_equal(final @ final.T, identity)
    np.testing.assert_array_equal(final.T @ final, identity)


@pytest.mark.parametrize("count", (1, 3))
def test_singleton_and_multiple_preceding_bit_signs(count):
    packets = (dyadic_packet(1),)*count
    taps, _ = packet_kernel(packets)
    check_grams(taps, 4*count)
    dense = dense_polynomial(packets)
    assert np.all(abs(dense) == 1)
    check_grams(dense, 2*count*(4**count))


def test_direct_wrap_unequal_widths_and_odd_period_sign_square():
    outer = packet_sum(1, dyadic_packet(1))
    middle = dyadic_packet(1)
    result = packet_wrap(outer, middle)
    assert (outer.width, middle.width) == (8, 2)
    assert np.any(outer.taps != outer.taps.swapaxes(1, 2))
    assert np.any(middle.taps != middle.taps.swapaxes(1, 2))
    assert (result.length, result.width) == (7, 32)
    assert_packet(result)

    # Assemble C in the outer packet's nonalternating labelling independently.
    constant = np.zeros((8, 8), dtype=int)
    for i, j in zip(np.flatnonzero(outer.colours == 0), np.flatnonzero(outer.colours == 1)):
        constant[np.ix_([i, j], [i, j])] = [[1, 1], [-1, 1]]
    exterior = np.zeros((7, 8, 8), dtype=int)
    for time, tap in enumerate(outer.taps):
        for colour in (0, 1):
            delay = 4*colour
            exterior[time+delay] = constant @ np.diag((outer.colours == colour).astype(int)) @ tap
    check_grams(exterior, 4*outer.length)
    edges = np.kron(exterior, np.eye(2, dtype=int))
    centre = np.zeros_like(edges)
    centre[3] = np.kron(np.eye(8, dtype=int), middle.taps[0])
    for time, tap in enumerate(result.taps):
        reverse = result.length-1-time
        expected = np.block([[edges[time], centre[time]], [-centre[reverse].T, edges[reverse].T]])
        np.testing.assert_array_equal(tap, expected)

    # Check every occupied Walsh row by its binary inner-product character.
    dense = spread_packet(result)
    assert np.isin(dense, (-1, 1)).all()
    for colour in (0, 1):
        labels = np.flatnonzero(result.colours == colour)
        sparse_rows = result.taps[:, :, labels]
        offsets = np.argmax(abs(sparse_rows), axis=2)
        chosen = np.take_along_axis(sparse_rows, offsets[:, :, None], axis=2)[:, :, 0]
        for j, label in enumerate(labels):
            signs = np.array([(-1)**((i & j).bit_count()) for i in range(len(labels))])
            np.testing.assert_array_equal(dense[:, :, label], chosen*signs[offsets])

    order = result.width*result.length
    check_grams(dense, order)
    final = cyclic_evaluation(dense)
    assert final.shape == (224, 224)
    np.testing.assert_array_equal(final @ final.T, order*np.eye(order, dtype=int))
    np.testing.assert_array_equal(final.T @ final, order*np.eye(order, dtype=int))


def test_wrap_any_even_width_and_walsh_spread_width_condition():
    result = packet_wrap(dyadic_packet(2, width=6), dyadic_packet(2, width=4))
    assert (result.length, result.width) == (6, 48)
    assert_packet(result)
    with pytest.raises(ValueError, match="power of two"):
        spread_packet(result)


@pytest.mark.parametrize("exterior_lengths", [(), (1, 2)])
def test_terminal_defect_at_every_laurent_lag_and_in_both_cyclic_grams(exterior_lengths):
    word = (1, 1, -1, 1)
    exteriors = [dyadic_packet(length) for length in exterior_lengths]
    packet = packet_with_terminal_word(word, exteriors)
    q, width = packet.length, packet.width
    assert q == len(word) + 2*sum(exterior_lengths)
    assert width == 2*4**len(exterior_lengths)
    scalar = {0: 2*q}
    for lag in range(1, len(word)):
        scalar[lag] = scalar[-lag] = 2*sum(x*y for x, y in zip(word, word[lag:]))

    dense = spread_packet(packet)
    assert np.all(abs(dense) == 1)
    identity = np.eye(width, dtype=np.int64)
    for taps, scale in [(packet.taps, 1), (dense, width//2)]:
        for lag in range(1-q, q):
            start = max(0, -lag)
            stop = min(q, q-lag)
            before, after = taps[start:stop], taps[start+lag:stop+lag]
            expected = scale*scalar.get(lag, 0)*identity
            np.testing.assert_array_equal((before.transpose(0, 2, 1) @ after).sum(0), expected)
            np.testing.assert_array_equal((after @ before.transpose(0, 2, 1)).sum(0), expected)

    # The cyclic evaluator puts time first. Distinct Laurent lags can coincide modulo q.
    shift_identity = np.eye(q, dtype=np.int64)
    time_gram = sum(value*np.roll(shift_identity, lag, axis=0) for lag, value in scalar.items())
    expected_gram = (width//2)*np.kron(time_gram, identity)
    final = cyclic_evaluation(dense)
    np.testing.assert_array_equal(final @ final.T, expected_gram)
    np.testing.assert_array_equal(final.T @ final, expected_gram)


def test_bad_laurent_coefficients_colouring_and_size():
    base = dyadic_packet(1)
    with pytest.raises(ValueError, match="lag 1"):
        check_grams(np.repeat(base.taps, 2, axis=0), 4)
    with pytest.raises(ValueError, match="colouring"):
        Packet(base.taps, [0, 0])
    with pytest.raises(ValueError, match="once per row and column"):
        Packet(np.ones((1, 4, 4), dtype=int), [0, 1, 0, 1])
    with pytest.raises(ValueError, match="entry budget"):
        packet_kernel([base]*6)
    with pytest.raises(ValueError, match="entry budget"):
        cyclic_evaluation(np.ones((200, 8, 8), dtype=int))
    with pytest.raises(ValueError, match="equally wide"):
        packet_product(base, dyadic_packet(1, 4))
    with pytest.raises(ValueError, match="integer signs"):
        packet_with_terminal_word([1, 0])
    with pytest.raises(ValueError, match="lag 1"):
        packet_with_terminal_word([1], [packet_with_terminal_word([1, -1])])
