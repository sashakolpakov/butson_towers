import numpy as np
from sympy import Matrix, Poly, symbols

from theory.code.complementary_matrix_packets import (
    check_grams, dyadic_packet, packet_product, packet_wrap,
)


def double_wrap(exponent):
    unit = dyadic_packet(1)
    return packet_wrap(packet_wrap(dyadic_packet(2**exponent), unit), unit)


def lift_positions(positions, old_length, new_length):
    """Positions of two exterior copies and the intervening singleton."""
    assert len(positions) == old_length
    return [*positions, new_length, *(new_length + 1 + i for i in positions)]


def test_irreducible_relative_tap_polynomial():
    packet = double_wrap(1)
    assert (packet.length, packet.width) == (11, 32)
    check_grams(packet.taps, 2 * packet.length)
    centre = packet.taps[5]
    identity = np.eye(32, dtype=np.int64)
    np.testing.assert_array_equal(centre.T @ centre, 2 * identity)
    relative = centre.T @ packet.taps
    witness = sum((i + 1) * tap for i, tap in enumerate(relative))
    witness += relative[0] @ relative[7]

    coefficients = [1, 3, 10, 12, 12, 3, 5, 9, 0, 7, 5, 12, 9, 2, 11, 8, 4]
    variable = symbols("x")
    polynomial = Poly.from_list(coefficients, variable, modulus=13)
    assert polynomial.is_irreducible
    characteristic = Matrix(witness.tolist()).charpoly(variable).as_expr()
    assert Poly(characteristic, variable, modulus=13) == polynomial**2

    value = np.zeros_like(identity)
    for coefficient in coefficients:
        value = (value @ witness + coefficient * identity) % 13
    np.testing.assert_array_equal(value, np.zeros_like(identity))


def test_repeated_adjacent_blocks_span_every_output_channel():
    base = double_wrap(2)
    starts = [0, 2, 5, 7, 10, 12, 15, 17]
    signs = [1, -1, -1, 1, 1, -1, -1, 1]
    range_gram = sum(base.taps[i] @ base.taps[i].T for i in starts)
    np.testing.assert_array_equal(range_gram, 16 * np.eye(32, dtype=int))
    for exponent in range(2, 7):
        native_length = 2**exponent
        packet = double_wrap(exponent)
        ends = [0, 1, native_length - 2, native_length - 1]
        inner = lift_positions(ends, 4, native_length)
        positions = lift_positions(inner, 9, 2 * native_length + 1)
        np.testing.assert_array_equal(packet.taps[positions], base.taps)
        for start, sign in zip(starts, signs):
            i = positions[start]
            assert positions[start + 1] == i + 1
            np.testing.assert_array_equal(packet.taps[i + 1], sign * packet.taps[i])


def test_double_wrap_preserves_base_taps_at_matching_mirror_positions():
    base = double_wrap(1)
    for exponent in range(1, 6):
        native_length = 2**exponent
        packet = double_wrap(exponent)
        assert (packet.length, packet.width) == (4 * native_length + 3, 32)
        inner = lift_positions([0, native_length - 1], 2, native_length)
        positions = lift_positions(inner, 5, 2 * native_length + 1)
        assert positions[5] == packet.length // 2
        assert positions == [packet.length - 1 - i for i in reversed(positions)]
        np.testing.assert_array_equal(packet.taps[positions], base.taps)


def test_middle_packet_keeps_the_spanning_pairs_at_both_parities():
    odd = double_wrap(2)
    starts = [0, 2, 5, 7, 10, 12, 15, 17]
    signs = [1, -1, -1, 1, 1, -1, -1, 1]
    singleton = dyadic_packet(1, width=32)
    even = packet_product(odd, singleton)
    # The product aligns the singleton's colours with the first packet.
    # Summing both split taps cancels that colour projection.
    centre = odd.taps[9]
    centre_sum = even.taps[18] + even.taps[19]
    aligned = centre.T @ centre_sum // 2
    np.testing.assert_array_equal(aligned @ aligned.T, 2 * np.eye(32, dtype=int))
    np.testing.assert_array_equal(even.taps[::2] + even.taps[1::2], odd.taps @ aligned)
    for middle, step, expected in ((odd, 1, 16), (even, 2, 32)):
        outer = dyadic_packet(1)
        wrapped = packet_wrap(outer, middle)
        taps = wrapped.taps[outer.length:outer.length + middle.length]
        selected = []
        for start, sign in zip(starts, signs):
            for delta in range(step):
                i = step * start + delta
                np.testing.assert_array_equal(taps[i + step], sign * taps[i])
                selected.append(taps[i])
        identity = np.eye(wrapped.width, dtype=int)
        np.testing.assert_array_equal(sum(t @ t.T for t in selected), expected * identity)
        np.testing.assert_array_equal(sum(t.T @ t for t in selected), expected * identity)


def test_period_eleven_closed_tap_products():
    packet = double_wrap(1)
    centre = packet.length // 2
    relative = packet.taps[centre].T @ packet.taps
    triples = [(4, 8, 3), (8, 1, 6), (6, 2, 7),
               (2, 9, 4), (0, 9, 6), (9, 6, 0)]
    assert all(sum(indices) == 3 * centre for indices in triples)
    witness = sum(relative[i] @ relative[j] @ relative[k] for i, j, k in triples)

    variable = symbols("x")
    first = Poly.from_list([1, 0, 2, 1, 2, 1, 0, 2, 1], variable, modulus=3)
    second = Poly.from_list([1, 0, 2, 2, 2, 2, 0, 1, 1], variable, modulus=3)
    assert first != second
    assert first.is_irreducible and second.is_irreducible
    characteristic = Matrix(witness.tolist()).charpoly(variable).as_expr()
    assert Poly(characteristic, variable, modulus=3) == (first * second)**2


def test_one_row_readout_gives_four_aperiodic_words_and_order_twenty():
    from theory.code.paired_yang_product import audit_product

    packet = packet_wrap(dyadic_packet(2), dyadic_packet(1))
    for row in range(packet.width // 2):
        native = packet.taps[:, row, :]
        folding = np.zeros((packet.width, 4), dtype=np.int64)
        for colour in (0, 1):
            live = np.flatnonzero((packet.colours == colour) & np.any(native, axis=0))
            assert len(live) == 2
            folding[live[0], 2*colour:2*colour + 2] = (1, 1)
            folding[live[1], 2*colour:2*colour + 2] = (1, -1)
        words = native @ folding
        assert np.all(np.abs(words) == 1)
        for lag in range(1, packet.length):
            assert np.sum(words[:-lag] * words[lag:]) == 0
        audit = audit_product((packet.length,), words.T.tolist())
        assert (audit["order"], audit["row_pairs_checked"]) == (20, 190)


def test_bipartite_row_test_is_not_closed_under_packet_products():
    from itertools import product

    from theory.code.complementary_matrix_packets import Packet, packet_product

    donor = packet_wrap(dyadic_packet(2), dyadic_packet(1))
    native_labels = [np.flatnonzero(donor.colours == colour) for colour in (0, 1)]
    labels = list(product(range(2), range(4), range(4), range(2)))
    colours = np.array([c for c, u, v, e in labels])
    width = len(labels)
    left = np.zeros((donor.length, width, width), dtype=np.int64)
    right = np.zeros_like(left)
    for i, (c, u, v, e) in enumerate(labels):
        for j, (c2, u2, v2, e2) in enumerate(labels):
            if v2 == v and e2 == (e ^ c2):
                left[:, i, j] = donor.taps[:, native_labels[c][u], native_labels[c2][u2]]
            if u2 == u and e2 == e:
                right[:, i, j] = donor.taps[:, native_labels[c][v], native_labels[c2][v2]]
    factors = [Packet(taps, colours) for taps in (left, right)]
    for factor in factors:
        check_grams(factor.taps, 2*factor.length)
        for colour in (0, 1):
            active = np.any(factor.taps[:, :, colours == colour], axis=0)
            assert np.all(active.sum(axis=1) == 2)
    combined = packet_product(*factors)
    margins = combined.taps.sum(axis=0)
    for colour in (0, 1):
        assert np.all(np.count_nonzero(margins[:, colours == colour], axis=1) == 8)


def test_singleton_wrap_reflection_and_signed_margin_obstruction():
    unit = dyadic_packet(1)
    packet = unit
    for depth in range(1, 4):
        packet = packet_wrap(unit, packet)
        centre = packet.length // 2
        colour_sign = 1 - 2*packet.colours
        reflection = -np.outer(colour_sign, colour_sign)
        for i in range(centre):
            np.testing.assert_array_equal(packet.taps[-1-i], reflection * packet.taps[i])
        margins = packet.taps.sum(axis=0)
        assert np.all(np.count_nonzero(margins, axis=0) == depth+2)
        assert np.all(np.count_nonzero(margins, axis=1) == depth+2)
