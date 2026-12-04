"""Construct exact packet lengths with a dyadically normalized low-bit centre.

Use --generate N to write a recursive JSON certificate. Replay it by passing
its filename, optionally with --verify to test both dense Laurent Grams.
Ternary decompositions are searched only during generation. Integer leaves
use the existing exact packet planner.
"""

import argparse
import json
from math import isqrt, prod

from theory.code.friable_packet_lengths import (
    FactoredExterior, FriableLengthPlan, _factor_chunks,
    _largest_prime_factors, _smooth_triple, certificate_plan,
)
from theory.code.low_bit_packets import low_bit_packet


def _length(node):
    value = node.get("length") if isinstance(node, dict) else node
    if type(value) is not int or value < 1:
        raise ValueError("expected a positive packet length")
    return value


def normalized_odd_plan(odd, bits, arity, summands):
    """Replay a packet of physical length 2**e * odd and return (packet plan, e).

    The supplied positive summands factor (odd-P)/2**bits, where P is the
    deterministic low-bit representative. The generator uses three summands.
    Each chunk is an exact packet certificate or an integer length.
    """
    if type(odd) is not int or odd < 1 or odd % 2 == 0:
        raise ValueError("expected a positive odd part")
    if type(bits) is not int or not 1 <= bits <= odd.bit_length():
        raise ValueError("invalid low-bit precision")
    centre = low_bit_packet(odd, bits, arity)
    if not isinstance(summands, (list, tuple)):
        raise ValueError("expected a list of factorizations")
    total = 0
    for factors in summands:
        if not isinstance(factors, (list, tuple)) or not 1 <= len(factors) <= bits:
            raise ValueError("each summand must have one to bits chunks")
        total += prod(_length(chunk) for chunk in factors)
    if centre.odd_part + (total << bits) != odd:
        raise ValueError("smooth summands disagree with the low-bit representative")
    e = centre.dyadic_exponent
    exteriors = tuple(FactoredExterior(bits + e, tuple(replay(chunk) for chunk in factors))
                      for factors in summands)
    return FriableLengthPlan(centre, exteriors), e


def replay(node):
    """Check an exact-length certificate and compile its packet operations."""
    n = _length(node)
    if not isinstance(node, dict):
        return certificate_plan(n)
    if set(node) != {"length", "shift", "centre", "outer"}:
        raise ValueError("expected length, shift, centre and outer in an exact node")
    k = node["shift"]
    if type(k) is not int or not 1 <= k < n.bit_length():
        raise ValueError("invalid exterior shift")
    b = 1 + (n - 1) % (1 << k)
    difference = n - b
    if not difference or _length(node["centre"]) != b:
        raise ValueError("centre must have the positive residue length")
    a = (difference & -difference).bit_length() - 1
    odd = difference >> a
    outer = node["outer"]
    if isinstance(outer, dict) and set(outer) == {"bits", "arity", "summands"}:
        plan, e = normalized_odd_plan(odd, **outer)
    else:
        if _length(outer) != odd:
            raise ValueError("exact outer packet disagrees with the required odd part")
        plan, e = replay(outer), 0
    if e >= a:
        raise ValueError("insufficient dyadic shift to wrap the normalized packet")
    exterior = FactoredExterior(a - e, (plan,))
    return FriableLengthPlan(replay(node["centre"]), (exterior,))


def _parameters(t):
    # D grows as exp(Theta(sqrt(log log t))). The power-of-two arity
    # satisfies t**(1/D) <= s <= 2*t**(1/D).
    ceil_log = (t - 1).bit_length()
    depth = 1 << isqrt(ceil_log.bit_length() - 1)
    arity = 1 << ((ceil_log + depth - 1) // depth)
    return depth, arity


def generate(length, leaf_cutoff=32):
    """Find a recursive certificate, with O(M) sieve entries for quotient M."""
    if type(length) is not int or length < 1:
        raise ValueError("length must be a positive integer")
    if type(leaf_cutoff) is not int or leaf_cutoff < 5:
        raise ValueError("leaf cutoff must be an integer at least five")
    if length <= leaf_cutoff or length & (length - 1) == 0:
        return length
    t = length.bit_length()
    depth, arity = _parameters(t)
    # For all large t the first bound is active. At small sizes the shorter
    # shift gives a usable split, and the actual normalization is checked.
    k = min((arity - 1) * depth + 1, max(1, (t - 1) // 3))
    b = 1 + (length - 1) % (1 << k)
    difference = length - b
    a = (difference & -difference).bit_length() - 1
    odd = difference >> a
    outer = None
    if odd > leaf_cutoff:
        # At each of at most depth levels the node costs sum to <= arity*R
        # bits in log2(P). This denominator leaves room for a large quotient.
        bits = odd.bit_length() // (4 * arity * (depth + 1))
        if bits == 0:
            bits = max(1, odd.bit_length() // 3)
        while True:
            centre = low_bit_packet(odd, bits, arity)
            total = (odd - centre.odd_part) >> bits
            if total >= 3 and centre.dyadic_exponent < a:
                largest = _largest_prime_factors(total - 2)
                chunks = [_factor_chunks(x, bits, largest) for x in _smooth_triple(total, largest)]
                del largest
                outer = {"bits": bits, "arity": arity,
                         "summands": [[generate(chunk, leaf_cutoff) for chunk in factors]
                                      for factors in chunks]}
                break
            if bits == 1:
                break
            bits //= 2
    if outer is None:
        outer = generate(odd, leaf_cutoff)
    return {"length": length, "shift": k, "centre": generate(b, leaf_cutoff), "outer": outer}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("certificate", nargs="?", type=argparse.FileType("r"))
    source.add_argument("--generate", type=int, metavar="LENGTH")
    parser.add_argument("--leaf-cutoff", type=int, default=32)
    parser.add_argument("--verify", action="store_true", help="check both dense Laurent Grams")
    args = parser.parse_args()
    try:
        if args.generate is None:
            with args.certificate as file:
                data = json.load(file)
        else:
            data = generate(args.generate, args.leaf_cutoff)
        plan = replay(data)
        if args.verify:
            from theory.code.complementary_matrix_packets import check_grams, spread_packet

            check_grams(spread_packet(plan.packet()), plan.length << plan.width_exponent)
    except ValueError as error:
        parser.error(str(error))
    if args.generate is None:
        data = {"length": plan.length, "width_exponent": plan.width_exponent,
                "order": plan.length << plan.width_exponent, "verified": args.verify}
    print(json.dumps(data))


if __name__ == "__main__":
    main()
