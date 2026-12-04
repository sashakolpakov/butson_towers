"""Exact small-array replay of the two-colour matrix polynomial construction.

The first array axis indexes coefficients in increasing exponent order. The
dense replay deliberately limits allocation. All entries in a Gram input are
0 or signs, so products and sums at this size fit in signed 64-bit integers.
"""

from dataclasses import dataclass
from math import prod

import numpy as np

from search.code.dyadic_partial_lift import sylvester
from theory.code.symmetric_hadamard_orders import golay_pair


MAX_ENTRIES = 1 << 20


def _check_size(*dimensions):
    if prod(dimensions) > MAX_ENTRIES:
        raise ValueError("dense replay exceeds the entry budget")


def _signed_taps(taps):
    taps = np.asarray(taps)
    if taps.ndim != 3 or min(taps.shape) < 1 or taps.shape[1] != taps.shape[2]:
        raise ValueError("expected a nonempty sequence of square coefficient matrices")
    _check_size(*taps.shape)
    if taps.dtype.kind not in "iu" or np.any(taps < -1) or np.any(taps > 1):
        raise ValueError("expected integer coefficients in {-1, 0, 1}")
    return taps.astype(np.int64, copy=False)


def check_grams(taps, scale):
    """Check V*V and VV* at all Laurent lags, using transpose for negative lags."""
    taps = _signed_taps(taps)
    length, width, _ = taps.shape
    identity = np.eye(width, dtype=np.int64)
    for lag in range(length):
        left, right = taps[:length-lag], taps[lag:]
        expected = scale * identity if lag == 0 else np.zeros_like(identity)
        for side, terms in (("columns", left.swapaxes(1, 2) @ right),
                            ("rows", right @ left.swapaxes(1, 2))):
            if not np.array_equal(terms.sum(axis=0), expected):
                raise ValueError(f"{side} Gram fails at lag {lag}")


@dataclass(frozen=True)
class Packet:
    taps: np.ndarray
    colours: np.ndarray

    def __post_init__(self):
        taps = _signed_taps(self.taps)
        colours = np.asarray(self.colours)
        width = taps.shape[1]
        if (colours.shape != (width,) or colours.dtype.kind not in "biu"
                or np.any((colours != 0) & (colours != 1)) or 2*colours.sum() != width):
            raise ValueError("expected a balanced binary index colouring")
        for colour in (0, 1):
            selected = colours == colour
            if (np.any(np.count_nonzero(taps[:, selected, :], axis=1) != 1)
                    or np.any(np.count_nonzero(taps[:, :, selected], axis=2) != 1)):
                raise ValueError("each coefficient must meet each colour once per row and column")
        object.__setattr__(self, "taps", taps)
        object.__setattr__(self, "colours", colours.astype(np.int64, copy=False))

    @property
    def length(self):
        return len(self.taps)

    @property
    def width(self):
        return len(self.colours)


def _golay_taps(first, second):
    first, second = np.asarray(first), np.asarray(second)
    return np.stack((np.column_stack((first, second)),
                     np.column_stack((-second[::-1], first[::-1]))), axis=1)


def _dyadic_pair(length):
    if type(length) is not int or length <= 0 or length & (length - 1):
        raise ValueError("expected a positive dyadic length")
    return golay_pair(length)


def dyadic_packet(length, width=2):
    if type(width) is not int or width < 2 or width % 2:
        raise ValueError("expected positive even width")
    _check_size(length, width, width)
    base = _golay_taps(*_dyadic_pair(length))
    taps = np.kron(np.eye(width//2, dtype=np.int64), base)
    return Packet(taps, np.arange(width) % 2)


def packet_sum(exterior_length, middle):
    """Place two dyadic Golay intervals around the old packet and use the common reversal."""
    width = middle.width
    length = 2*exterior_length + middle.length
    _check_size(length, 4*width, 4*width)
    p, q = _dyadic_pair(exterior_length)
    gap = (0,) * middle.length
    first = p + gap + q
    second = p + gap + tuple(-sign for sign in q)
    exterior = np.kron(_golay_taps(first, second), np.eye(width, dtype=np.int64))
    centre = np.zeros_like(exterior)
    centre[exterior_length:exterior_length+middle.length] = np.kron(
        np.eye(2, dtype=np.int64), middle.taps)
    inner_colours = np.concatenate((middle.colours, 1-middle.colours))
    return _reversed_block_packet(exterior, centre, inner_colours)


def _reversed_block_packet(exterior, centre, inner_colours):
    """Complete the commuting blocks with their full-length transposed reversals."""
    top = np.concatenate((exterior, centre), axis=2)
    bottom = np.concatenate((-centre[::-1].swapaxes(1, 2),
                             exterior[::-1].swapaxes(1, 2)), axis=2)
    return Packet(np.concatenate((top, bottom), axis=1), np.tile(inner_colours, 2))


def _aligned_taps(packet, colours):
    """Relabel both axes by matching the labels of each colour in order."""
    permutation = np.empty(packet.width, dtype=np.intp)
    for colour in (0, 1):
        permutation[colours == colour] = np.flatnonzero(packet.colours == colour)
    return packet.taps[:, permutation, :][:, :, permutation]


def packet_wrap(outer, middle):
    """Wrap any middle packet between two coloured copies of the outer taps."""
    length = 2*outer.length + middle.length
    width = 2*outer.width*middle.width
    _check_size(length, width, width)
    constant = _aligned_taps(dyadic_packet(1, outer.width), outer.colours)[0]
    inner_width = outer.width*middle.width
    exterior = np.zeros((length, inner_width, inner_width), dtype=np.int64)
    for colour in (0, 1):
        selected = outer.colours == colour
        taps = constant[:, selected] @ outer.taps[:, selected, :]
        start = colour*(outer.length+middle.length)
        exterior[start:start+outer.length] = np.kron(taps, np.eye(middle.width, dtype=np.int64))
    centre = np.zeros_like(exterior)
    centre[outer.length:outer.length+middle.length] = np.kron(
        np.eye(outer.width, dtype=np.int64), middle.taps)
    inner_colours = np.bitwise_xor.outer(outer.colours, middle.colours).ravel()
    return _reversed_block_packet(exterior, centre, inner_colours)


def packet_with_terminal_word(word, exteriors=()):
    """Wrap exact exterior packets, innermost first, around the pair (word, word)."""
    word = np.asarray(word)
    if (word.ndim != 1 or word.size == 0 or word.dtype.kind not in "iu"
            or not np.all((word == 1) | (word == -1))):
        raise ValueError("expected a nonempty word of integer signs")
    _check_size(word.size, 2, 2)
    word = word.astype(np.int64, copy=False)
    packet = Packet(_golay_taps(word, word), [0, 1])
    for outer in exteriors:
        check_grams(outer.taps, 2*outer.length)
        packet = packet_wrap(outer, packet)
    return packet


def packet_product(left, right):
    """Multiply A(z^{2b}) diag(z^{b chi}) B(z) after aligning the balanced colours."""
    if left.width != right.width:
        raise ValueError("the product needs equally wide packets")
    length = 2*left.length*right.length
    _check_size(length, left.width, left.width)
    aligned = _aligned_taps(right, left.colours)
    taps = np.empty((length, left.width, left.width), dtype=np.int64)
    for i, first in enumerate(left.taps):
        for colour in (0, 1):
            selected = left.colours == colour
            start = (2*i+colour)*right.length
            taps[start:start+right.length] = first[:, selected] @ aligned[:, selected, :]
    return Packet(taps, left.colours)


def packet_kernel(packets):
    """Construct K and its internal column colours, allowing distinct factor widths."""
    packets = tuple(packets)
    if not packets:
        raise ValueError("expected at least one packet")
    bits = 1 << len(packets)
    inner = prod(packet.width for packet in packets)
    width = bits*inner
    total = sum(packet.length for packet in packets)
    _check_size(2*total, width, width)
    taps = np.zeros((2*total, width, width), dtype=np.int64)
    bit_labels = np.arange(bits)
    start = 0
    before = 1
    inner_colours = np.array([0], dtype=np.int64)
    for i, packet in enumerate(packets):
        after = inner // (before*packet.width)
        inner_colours = np.bitwise_xor.outer(inner_colours, packet.colours).ravel()
        # Bit zero is the leftmost bit. Earlier Z factors give the signed prefix.
        shift = len(packets)-1-i
        mask = 1 << shift
        rows = bit_labels[(bit_labels & mask) == 0]
        bit_coefficient = np.zeros((bits, bits), dtype=np.int64)
        bit_coefficient[rows, rows ^ mask] = [
            (-1)**(int(row) >> (shift+1)).bit_count() for row in rows
        ]
        prefix = np.eye(before, dtype=np.int64)
        suffix = np.eye(after, dtype=np.int64)
        for j, source in enumerate(packet.taps):
            positive = np.kron(bit_coefficient, np.kron(prefix, np.kron(source, suffix)))
            taps[total+start+j] = positive
            taps[total-1-start-j] = positive.T
        start += packet.length
        before *= packet.width

    # Multiply on the left by the Walsh sums and differences of complementary bit rows.
    blocks = taps.reshape(2*total, bits, inner, width)
    for label in range(bits//2):
        complement = bits-1-label
        first = blocks[:, label].copy()
        second = blocks[:, complement].copy()
        blocks[:, label] = first + second
        blocks[:, complement] = first - second
    return taps, np.tile(inner_colours, bits)


def dense_polynomial(packets):
    """Spread each pair of occupied column labels over the two Walsh blocks."""
    return _walsh_spread(*packet_kernel(packets))


def spread_packet(packet):
    """Spread a two-colour packet to dense signs without changing its period."""
    return _walsh_spread(packet.taps, packet.colours)


def _walsh_spread(taps, colours):
    walsh = sylvester(len(colours)//2)
    change = np.zeros_like(taps[0])
    for colour in (0, 1):
        labels = np.flatnonzero(colours == colour)
        change[np.ix_(labels, labels)] = walsh
    return taps @ change


def cyclic_evaluation(taps):
    """Evaluate at the cyclic shift with block (i,j) equal to coefficient i-j."""
    taps = _signed_taps(taps)
    length, width, _ = taps.shape
    order = length*width
    _check_size(order, order)
    labels = np.arange(length)
    blocks = taps[(labels[:, None]-labels) % length]
    return blocks.transpose(0, 2, 1, 3).reshape(order, order)
