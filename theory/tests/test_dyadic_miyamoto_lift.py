"""Literal integral checks of the two-donor bordered matrix on both axes."""

import numpy as np
import pytest

from search.code.dyadic_partial_lift import sylvester
from theory.code.complementary_matrix_packets import (
    Packet, check_grams, cyclic_evaluation, dyadic_packet, packet_product,
    packet_wrap, spread_packet,
)


def eye(n):
    return np.eye(n, dtype=np.int64)


def check_hadamard(matrix):
    assert np.isin(matrix, (-1, 1)).all()
    gram = len(matrix) * eye(len(matrix))
    assert np.array_equal(matrix @ matrix.T, gram)
    assert np.array_equal(matrix.T @ matrix, gram)


def canonical(packet):
    index = np.argsort(packet.colours, kind="stable")
    return Packet(packet.taps[:, index][:, :, index], packet.colours[index])


def check_prefixes(packet):
    for tap in packet.taps:
        for a in (0, 1):
            for b in (0, 1):
                tile = tap[packet.colours == a][:, packet.colours == b]
                permutations = np.argmax(abs(tile), axis=1)
                assert len(np.unique(permutations)) == len(tile)
                size = 1
                while size <= len(tile):
                    prefixes = (permutations // size).reshape(-1, size)
                    assert np.all(prefixes == prefixes[:, :1])
                    size *= 2


def field_blocks(q):
    if q == 9:
        # F_3[i], i^2=-1, encoded by a+3b for a+bi.
        def mul(x, y):
            a, b, c, d = x % 3, x // 3, y % 3, y // 3
            return (a*c-b*d) % 3 + 3*((a*d+b*c) % 3)

        def sub(x, y):
            return (x % 3-y % 3) % 3 + 3*((x // 3-y // 3) % 3)
    else:
        def mul(x, y):
            return x*y % q

        def sub(x, y):
            return (x-y) % q

    squares = sorted({mul(x, x) for x in range(1, q)})
    gamma = sub(0, 1) if q % 4 == 3 else next(i for i in range(1, q) if i not in squares)
    character = [0] + [1 if i in squares else -1 for i in range(1, q)]
    a = np.array([[character[sub(x, y)] for y in squares] for x in squares])
    t = np.array([[character[sub(x, mul(gamma, y))] for y in squares] for x in squares])
    inversion = np.array([[int(mul(x, y) == 1) for y in squares] for x in squares])
    if q % 4 == 1:
        return -a, t @ inversion, 0, eye(len(squares))
    return -t, a @ inversion, 1, inversion


def borders(q, b, k):
    d = len(b)
    h = (q-1) // 2
    assert k.shape == (2*h*d, 2*h*d)
    check_hadamard(b)
    check_hadamard(k)
    p = np.kron(eye(2*h), b)
    numerator = p @ k.T @ p
    assert not np.any(numerator % d)
    dual = numerator // d
    check_hadamard(dual)
    z = np.block([[p, k], [-dual, p]])
    u1, u2, hole, f = field_blocks(q)
    e2 = np.array([[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]])
    e3 = np.array([[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]])
    sheets = (eye(4), e2, e3, e2 @ e3)
    l = sum(sheets)
    c = l-2*eye(4)
    u = np.kron(np.kron(sheets[0], u1) + np.kron(sheets[1], u2), b)
    v = np.kron(sheets[hole], eye(h*d)) @ z @ np.kron(eye(4), np.kron(f, eye(d)))
    assert np.all(abs(u)+abs(v) == 1)
    e = np.ones((h, 1), dtype=np.int64)
    g = np.kron(c, np.kron(e.T, b))
    g_prime = np.kron(c, np.kron(e, b))
    return np.block([[np.kron(l, b), g, g],
                     [g_prime, u+v, u-v],
                     [g_prime, u-v, u+v]])


@pytest.mark.parametrize("q,t,width", [(7, 3, 8), (13, 3, 8), (41, 5, 32), (9, 1, 2)])
def test_flagged_packet_both_field_classes_and_walsh_subtiles(q, t, width):
    one = canonical(dyadic_packet(1))
    packet = one
    while packet.length < t:
        packet = canonical(packet_wrap(one, packet))
    assert (packet.length, packet.width) == (t, width)
    valuation = ((q-1) & -(q-1)).bit_length()-1
    copies = max(1, (1 << valuation) // width)
    if copies > 1:
        packet = canonical(Packet(np.kron(eye(copies), packet.taps),
                                  np.tile(packet.colours, copies)))
    check_prefixes(packet)
    check_grams(packet.taps, 2*t)
    k = cyclic_evaluation(spread_packet(packet))
    d = packet.width >> valuation
    b = sylvester(d)
    assert len(k) == d*(q-1)
    for row in range(0, len(k), d):
        for col in range(0, len(k), d):
            product = k[row:row+d, col:col+d] @ b.T
            assert np.all(abs(product).sum(axis=0) == d)
            assert np.all(abs(product).sum(axis=1) == d)
            assert np.all(np.isin(product, (-d, 0, d)))
    out = borders(q, b, k)
    assert len(out) == 4*d*q
    check_hadamard(out)


def test_prefix_partitions_survive_heterogeneous_wrap_and_product():
    one = canonical(dyadic_packet(1))
    three = canonical(packet_wrap(one, one))
    five = canonical(packet_wrap(canonical(dyadic_packet(2)), one))
    wide = canonical(packet_wrap(three, one))
    check_prefixes(wide)
    check_prefixes(canonical(packet_product(three, five)))


@pytest.mark.parametrize("q", [3, 7])
def test_arbitrary_nonsymmetric_donor_and_its_transposed_gauge(q):
    d = 2
    if q == 3:
        donor = sylvester(4)
    else:
        # Normalized skew Paley H(12) over F_11, with a leading positive row.
        r = 11
        squares = {i*i % r for i in range(1, r)}
        core = np.array([[1 if (i-j) % r in squares else -1 for j in range(r)]
                         for i in range(r)])
        donor = np.ones((r+1, r+1), dtype=np.int64)
        donor[1:, 1:] = core
    donor = np.roll(donor, 1, axis=1)
    assert not np.array_equal(donor, donor.T)
    check_hadamard(donor)

    def gauge(a):
        # This formula has only signs, avoiding any floating-point square roots.
        q1 = q-1
        k = np.empty((q1*d*d, q1*d*d), dtype=np.int64)
        for r, c in np.ndindex(k.shape):
            i, u, v = r // (d*d), (r // d) % d, r % d
            j, y, z = c // (d*d), (c // d) % d, c % d
            k[r, c] = (-1)**((v & (z ^ u)).bit_count()) * a[i*d+(z ^ u), j*d+y]
        return k

    b = np.array([[(-1)**(((v & y).bit_count()+((y ^ u) & z).bit_count()))
                   for y in range(d) for z in range(d)]
                  for u in range(d) for v in range(d)])
    p = np.kron(eye(q-1), b)
    k = gauge(donor)
    assert np.array_equal(p @ k.T @ p, d*d*gauge(donor.T))
    check_hadamard(borders(q, b, k))


def as_tiles(matrix, width):
    base = len(matrix) // width
    return matrix.reshape(base, width, base, width).transpose(0, 2, 1, 3)


def as_matrix(tiles):
    base, _, width, _ = tiles.shape
    return tiles.transpose(0, 2, 1, 3).reshape(base*width, base*width)


def strip_walsh(matrix, width):
    numerator = as_tiles(matrix, width) @ sylvester(width).T
    assert not np.any(numerator % width)
    return numerator // width


def check_flag_array(tiles):
    base, _, width, _ = tiles.shape
    support = abs(tiles)
    assert np.isin(tiles, (-1, 0, 1)).all()
    assert np.all(support.sum(axis=-1) == 1)
    assert np.all(support.sum(axis=-2) == 1)
    permutation = np.argmax(support, axis=-1)
    size = 1
    while size <= width:
        prefixes = (permutation // size).reshape(base, base, width // size, size)
        assert np.all(prefixes == prefixes[..., :1])
        size *= 2
    array = as_matrix(tiles)
    assert np.array_equal(array @ array.T, base * eye(len(array)))
    assert np.array_equal(array.T @ array, base * eye(len(array)))


def border_pairs(q):
    half_core = 2*(q-1)
    return [(0, 1), (2, 3)] + [(4+i, 4+half_core+i) for i in range(half_core)]


def check_pairing(tiles, pairs):
    assert sorted(i for pair in pairs for i in pair) == list(range(len(tiles)))
    for j, k in pairs:
        same = np.all(tiles[:, j] == tiles[:, k], axis=(-1, -2))
        opposite = np.all(tiles[:, j] == -tiles[:, k], axis=(-1, -2))
        assert np.all(same | opposite)


def first_miyamoto_output(q):
    # A flagged donor with noncommuting permutations and row-dependent signs.
    # Both q=3 and q=5 give a Sylvester order q-1.
    generators = [eye(4)[[1, 0, 2, 3]], eye(4)[[2, 3, 0, 1]],
                  np.diag([-1, 1, -1, 1]), eye(4)]
    signs = sylvester(q-1)
    tiles = np.array([[signs[i, j] * generators[i] @ generators[(j+1) % 4]
                       for j in range(q-1)] for i in range(q-1)])
    check_flag_array(tiles)
    b = sylvester(4)
    result = borders(q, b, as_matrix(tiles @ b))
    check_hadamard(result)
    output = strip_walsh(result, 4)
    check_flag_array(output)
    check_pairing(output, border_pairs(q))
    check_pairing(output.transpose(1, 0, 2, 3), border_pairs(q))
    return output


def test_paired_product_preserves_flag_and_pairing_with_noncommuting_tiles():
    a = first_miyamoto_output(3)
    b = first_miyamoto_output(5)
    # Reorder rows without disturbing b's column pairing.
    b = np.roll(b, 3, axis=0)
    width = a.shape[-1]
    half = len(b) // 2
    pairs = border_pairs(3)
    product = np.empty((len(a)*half, len(pairs)*len(b), width, width), dtype=np.int64)
    witnessed_noncommutation = False
    for group, (j, k) in enumerate(pairs):
        columns = slice(group*len(b), (group+1)*len(b))
        for i in range(len(a)):
            first, second = a[i, j], a[i, k]
            assert np.array_equal(first, second) or np.array_equal(first, -second)
            selected = b[:half] if np.array_equal(first, second) else b[half:]
            left_product = first @ selected
            witnessed_noncommutation |= np.any(left_product != selected @ first)
            product[i*half:(i+1)*half, columns] = left_product
    assert witnessed_noncommutation
    assert len(product) == 4*3 * (4*5) // 2
    check_flag_array(product)
    inherited = [(group*len(b)+j, group*len(b)+k)
                 for group in range(len(pairs)) for j, k in border_pairs(5)]
    check_pairing(product, inherited)
    check_hadamard(as_matrix(product @ sylvester(width)))


def test_tree_promotion_supplies_the_next_miyamoto_input():
    source = first_miyamoto_output(5)
    # Split the first of the two fibre bits and spread only this bit.
    half_walsh = np.kron(sylvester(2), eye(2))
    promoted = as_tiles(as_matrix(source @ half_walsh), 2)
    assert promoted.shape == (40, 40, 2, 2)
    check_flag_array(promoted)
    b = sylvester(2)
    donor = as_matrix(promoted @ b)
    assert len(donor) == (41-1)*len(b)
    output = borders(41, b, donor)
    assert len(output) == 4*2*41
    check_hadamard(output)
    tiles = strip_walsh(output, 2)
    check_flag_array(tiles)
    check_pairing(tiles, border_pairs(41))
