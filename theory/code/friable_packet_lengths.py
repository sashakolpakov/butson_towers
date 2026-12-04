"""Generate or replay recursive packet certificates at an exact length.

Each node certifies N = 2**shift * sum(prod(chunks)) + centre. Its centre and
chunks are integer leaves or further nodes with keys length, shift, centre
and summands. The generator splits the quotient into three positive smooth
summands by finite search. It need not enumerate them to replay a supplied tree.

Use --generate LENGTH to write a certificate to stdout. Pass a certificate
filename and --verify to check both dense Laurent Grams within the entry budget.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from heapq import heapreplace
from math import prod
from typing import TYPE_CHECKING

from theory.code.complementary_matrix_lengths import ExactLengthPlan, PacketPlan, exact_length_plan

if TYPE_CHECKING:
    from theory.code.low_bit_packets import LowBitPacket


def _exact_packet(length):
    if length & (length - 1) == 0:
        return PacketPlan(0, length.bit_length() - 1, ())
    return exact_length_plan(length)


def _check_dense_budget(length, bits):
    from theory.code.complementary_matrix_packets import MAX_ENTRIES

    if 2 * bits >= (MAX_ENTRIES // length).bit_length():
        raise ValueError("dense replay exceeds the entry budget")


def _at_width(plan, bits):
    """Take a direct sum of identical packets to reach the common width."""
    import numpy as np
    from theory.code.complementary_matrix_packets import Packet

    _check_dense_budget(plan.length, bits)
    packet = plan.packet()
    copies = 1 << (bits - plan.width_exponent)
    if copies == 1:
        return packet
    taps = np.kron(np.eye(copies, dtype=np.int64), packet.taps)
    return Packet(taps, np.tile(packet.colours, copies))


@dataclass(frozen=True)
class FactoredExterior:
    shift: int
    chunks: tuple[PacketPlan | ExactLengthPlan | FriableLengthPlan, ...]

    @property
    def length(self):
        return prod(chunk.length for chunk in self.chunks) << (self.shift - 1)

    @property
    def width_exponent(self):
        return max(chunk.width_exponent for chunk in self.chunks)

    def packet(self):
        from theory.code.complementary_matrix_packets import dyadic_packet, packet_product

        bits = self.width_exponent
        _check_dense_budget(self.length, bits)
        first, *others = self.chunks
        result = _at_width(first, bits)
        for chunk in others:
            result = packet_product(result, _at_width(chunk, bits))
        # j chunks give 2**(j-1) times their product. A further product
        # contributes one doubling itself, so its dyadic seed is one bit shorter.
        missing = self.shift - len(self.chunks)
        if missing:
            result = packet_product(result, dyadic_packet(1 << (missing - 1), result.width))
        return result


@dataclass(frozen=True)
class FriableLengthPlan:
    centre: PacketPlan | ExactLengthPlan | FactoredExterior | FriableLengthPlan | LowBitPacket
    exteriors: tuple[FactoredExterior, ...]

    @property
    def length(self):
        return self.centre.length + 2 * sum(piece.length for piece in self.exteriors)

    @property
    def width_exponent(self):
        return self.centre.width_exponent + sum(1 + p.width_exponent for p in self.exteriors)

    def packet(self):
        from theory.code.complementary_matrix_packets import packet_wrap

        _check_dense_budget(self.length, self.width_exponent)
        result = self.centre.packet()
        for piece in self.exteriors:
            result = packet_wrap(piece.packet(), result)
        return result


_FIELDS = {"length", "shift", "centre", "summands"}


def _declared_length(certificate):
    if isinstance(certificate, dict):
        if set(certificate) != _FIELDS:
            raise ValueError("expected length, shift, centre and summands in each certificate")
        value = certificate["length"]
    else:
        value = certificate
    if type(value) is not int or value < 1:
        raise ValueError("expected a positive integer length or a packet certificate")
    return value


def certificate_plan(certificate):
    """Replay a supplied tree or a positive integer leaf without allocating taps."""
    length = _declared_length(certificate)
    if isinstance(certificate, dict):
        return friable_length_plan(**certificate)
    return _exact_packet(length)


def friable_length_plan(length, shift, centre, summands):
    """Check factorizations and construct an exact plan without allocating taps.

    Each summand contains one to shift positive integer factors or subcertificates.
    The factorization [1] encodes one. An empty list of summands returns the
    centre alone. For a zero remainder the first summand supplies the centre.
    """
    if any(type(x) is not int or x < 1 for x in (length, shift)):
        raise ValueError("length and shift must be positive integers")
    zero_centre = type(centre) is int and centre == 0
    centre_length = 0 if zero_centre else _declared_length(centre)
    if isinstance(centre, dict) and centre_length >= length:
        raise ValueError("a recursive centre must be strictly shorter than its parent")
    if not isinstance(summands, (list, tuple)):
        raise ValueError("expected a sequence of factorizations")
    total = 0
    for factors in summands:
        if not isinstance(factors, (list, tuple)) or not 1 <= len(factors) <= shift:
            raise ValueError("each factorization must contain one to shift chunks")
        total += prod(_declared_length(chunk) for chunk in factors)
    # Reject an impossible nonzero shift before allocating an oversized integer.
    if (total and shift >= length.bit_length()) or centre_length + (total << shift) != length:
        raise ValueError("length disagrees with the supplied decomposition")
    # The verified identity makes each positive chunk strictly shorter than length.
    exteriors = tuple(FactoredExterior(shift, tuple(certificate_plan(x) for x in factors))
                      for factors in summands)
    if zero_centre:
        first, *rest = exteriors
        return FriableLengthPlan(FactoredExterior(shift + 1, first.chunks), tuple(rest))
    return FriableLengthPlan(certificate_plan(centre), exteriors)


def _largest_prime_factors(limit):
    largest = [1] * (limit + 1)
    for prime in range(2, limit + 1):
        if largest[prime] == 1:
            for multiple in range(prime, limit + 1, prime):
                largest[multiple] = prime
    return largest


def _smooth_triple(total, largest):
    """Find a positive triple minimizing the largest prime factor of any term."""
    def find(bound):
        eligible = [x for x in range(1, total - 1) if largest[x] <= bound]
        for i, first in enumerate(eligible):
            if 3 * first > total:
                break
            for j in range(i, len(eligible)):
                second = eligible[j]
                third = total - first - second
                if third < second:
                    break
                if largest[third] <= bound:
                    return first, second, third
        return None

    # (1, 1, total-2) supplies a finite upper bound even at small totals.
    triple = (1, 1, total - 2)
    low, high = 1, largest[total - 2]
    while low < high:
        middle = (low + high) // 2
        found = find(middle)
        if found is None:
            low = middle + 1
        else:
            triple = found
            high = middle
    return triple


def _factor_chunks(value, shift, largest):
    """Return at most shift chunks, each at most P+(value) * value**(1/shift).

    With shift bins the smallest product before a placement is at most the
    final geometric mean. If there are fewer primes, each bin is just a prime.
    """
    primes = []
    while value > 1:
        prime = largest[value]
        primes.append(prime)
        value //= prime
    bins = [1] * min(shift, len(primes))
    if not bins:
        return [1]
    for prime in primes:
        heapreplace(bins, bins[0] * prime)
    return sorted(bins)


def generate_friable_certificate(length, leaf_cutoff=32):
    """Build a deterministic ternary certificate by sieve and exact pair search.

    For t = bit_length(N), the shift is floor(t / ceil(log2(t))) up to
    the small-size cap ensuring quotient >= 3. The sieve uses O(quotient)
    entries. This is a terminating finder, including below analytic cutoffs.
    """
    if type(length) is not int or length < 1:
        raise ValueError("length must be a positive integer")
    if type(leaf_cutoff) is not int or leaf_cutoff < 5:
        raise ValueError("leaf cutoff must be an integer at least five")
    if length <= leaf_cutoff or length & (length - 1) == 0:
        return length
    bits = length.bit_length()
    shift = min(bits // (bits - 1).bit_length(), (length // 3).bit_length() - 1)
    total, centre = divmod(length, 1 << shift)
    largest = _largest_prime_factors(total - 2)
    triple = _smooth_triple(total, largest)
    chunks = [_factor_chunks(value, shift, largest) for value in triple]
    del largest
    return {
        "length": length,
        "shift": shift,
        "centre": generate_friable_certificate(centre, leaf_cutoff) if centre else 0,
        "summands": [[generate_friable_certificate(x, leaf_cutoff) for x in factors]
                     for factors in chunks],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("certificate", nargs="?", type=argparse.FileType("r"))
    source.add_argument("--generate", type=int, metavar="LENGTH", help="write a ternary certificate")
    parser.add_argument("--leaf-cutoff", type=int, default=32, help="terminate generation at this length")
    parser.add_argument("--verify", action="store_true", help="check both dense Laurent Grams")
    args = parser.parse_args()
    try:
        if args.generate is None:
            with args.certificate as file:
                data = json.load(file)
        else:
            data = generate_friable_certificate(args.generate, args.leaf_cutoff)
        plan = certificate_plan(data)
        if args.verify:
            from theory.code.complementary_matrix_packets import check_grams, spread_packet

            check_grams(spread_packet(plan.packet()), plan.length << plan.width_exponent)
    except ValueError as error:
        parser.error(str(error))
    if args.generate is not None:
        print(json.dumps(data))
    else:
        print(json.dumps({"length": plan.length, "width_exponent": plan.width_exponent,
                          "order": plan.length << plan.width_exponent, "verified": args.verify}))


if __name__ == "__main__":
    main()
