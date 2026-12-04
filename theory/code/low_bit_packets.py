"""Exact packet certificates for odd residues modulo a power of two."""

from dataclasses import dataclass, field
from itertools import accumulate


@dataclass(frozen=True)
class ShiftedFactor:
    """The odd factor 1 + (coefficient.odd_part << shift)."""

    shift: int
    coefficient: "LowBitPacket"

    @property
    def exterior_doublings(self):
        return self.shift - 1 - self.coefficient.dyadic_exponent


@dataclass(frozen=True)
class LowBitPacket:
    """Start with length one and multiply by each shifted, wrapped factor."""

    factors: tuple[ShiftedFactor, ...] = ()
    length: int = field(init=False)
    width_exponent: int = field(init=False)

    def __post_init__(self):
        length = 1
        width_exponent = 1
        for factor in self.factors:
            doublings = factor.exterior_doublings
            if doublings < 0:
                raise ValueError("insufficient dyadic shift for the exterior packet")
            exterior_length = factor.coefficient.length << doublings
            wrapped_length = 2 * exterior_length + 1
            length *= 2 * wrapped_length
            width_exponent = max(width_exponent, factor.coefficient.width_exponent + 2)
        object.__setattr__(self, "length", length)
        object.__setattr__(self, "width_exponent", width_exponent)

    @property
    def dyadic_exponent(self):
        # Each odd wrapped length is multiplied in by the same-width 2ab rule.
        return len(self.factors)

    @property
    def odd_part(self):
        return self.length >> self.dyadic_exponent

    def packet(self, width_exponent=None):
        """Replay small certificates as literal taps, within the existing dense budget."""
        from theory.code.complementary_matrix_packets import (
            MAX_ENTRIES, dyadic_packet, packet_product, packet_wrap,
        )

        bits = self.width_exponent if width_exponent is None else width_exponent
        if type(bits) is not int or bits < self.width_exponent:
            raise ValueError("insufficient integral width exponent")
        if 2 * bits >= (MAX_ENTRIES // self.length).bit_length():
            raise ValueError("dense replay exceeds the entry budget")
        result = dyadic_packet(1, 1 << bits)
        for factor in self.factors:
            exterior = factor.coefficient.packet(bits - 2)
            doublings = factor.exterior_doublings
            if doublings:
                dyadic = dyadic_packet(1 << (doublings - 1), exterior.width)
                exterior = packet_product(exterior, dyadic)
            wrapped = packet_wrap(exterior, dyadic_packet(1))
            result = packet_product(result, wrapped)
        return result


def low_bit_packet(residue, bits, arity=5):
    """Construct a packet whose odd part represents residue modulo 2**bits.

    Any odd integer represents a valid residue, including negative integers.
    The return value stores a tree of packet operations and its exact dimensions.
    Construction allocates no coefficient matrices.
    """
    if type(arity) is not int or arity < 2:
        raise ValueError("expected an integer arity of at least two")
    return _construct(residue, bits, lambda size: _equal_block_ends(size, arity))


def _equal_block_ends(bits, arity):
    blocks = min(arity, bits)
    short, extra = divmod(bits, blocks)
    return tuple(accumulate(short + (i < extra) for i in range(blocks)))


_WEIGHTED_BOUNDARIES = tuple(accumulate((16, 40, 100, 250, 625, 625, 625, 625)))


def _weighted_block_ends(bits):
    ends = tuple(bits * boundary // _WEIGHTED_BOUNDARIES[-1]
                 for boundary in _WEIGHTED_BOUNDARIES)
    if ends[0] < 1 + 7 * (bits - 1).bit_length():
        return _equal_block_ends(bits, 8)
    return ends


def weighted_low_bit_packet(residue, bits):
    """Use eight unequal bit blocks for the uniform cubic coefficient 0.481529... ."""
    return _construct(residue, bits, _weighted_block_ends)


def _construct(residue, bits, block_ends):
    if type(bits) is not int or bits < 1:
        raise ValueError("expected a positive integer bit length")
    if type(residue) is not int or residue % 2 == 0:
        raise ValueError("expected an odd integer residue")

    def build(target, block_bits):
        if target == 1:
            return LowBitPacket()
        start, *later_ends = block_ends(block_bits)
        first = build(target % (1 << start), start)
        factors = list(first.factors)
        product = first.odd_part
        for stop in later_ends:
            if product == target:
                break
            modulus = 1 << stop
            correction = (target * pow(product, -1, modulus)) % modulus - 1
            if correction:
                shift = (correction & -correction).bit_length() - 1
                coefficient = build(correction >> shift, stop - shift)
                factors.append(ShiftedFactor(shift, coefficient))
                product *= 1 + (coefficient.odd_part << shift)
            start = stop
        return LowBitPacket(tuple(factors))

    return build(residue % (1 << bits), bits)
