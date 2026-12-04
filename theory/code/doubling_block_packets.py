"""Replay the doubling of low-bit precision with exact polynomial packets.

From the repository root, run
    PYTHONPATH=src:. python -m theory.code.doubling_block_packets LENGTH
Use --weak to construct a packet of length 2**e times LENGTH. Supply large
ternary steps with --witnesses FILE, a JSON object mapping decimal targets
to three lists of factors (use [] for one). The finite finder uses a sieve.
Inputs with zero length allowance use the existing exact packet planner.
Only --verify materializes taps, subject to the existing dense replay limit.
"""

import argparse
import json
from functools import cache
from math import prod

from theory.code.friable_packet_lengths import (
    FactoredExterior, FriableLengthPlan, _factor_chunks, _largest_prime_factors,
    _smooth_triple, certificate_plan,
)


def _add_multiple(centre, total, shift, chunk_limit, exact, max_quotient):
    """Add 2**shift times total, reserving at most chunk_limit factors per term."""
    if total == 0:
        return centre
    if total < 3:
        factorizations = [[total]]
    else:
        if total > max_quotient:
            raise ValueError(f"smooth quotient {total} exceeds the sieve limit {max_quotient}")
        largest = _largest_prime_factors(total - 2)
        factorizations = [_factor_chunks(u, chunk_limit, largest)
                          for u in _smooth_triple(total, largest)]
    pieces = tuple(FactoredExterior(shift, tuple(exact(n) for n in factors))
                   for factors in factorizations)
    return FriableLengthPlan(centre, pieces)


def weak_allowance(n):
    """Maximum extra exponent at a positive weak-packet input."""
    if type(n) is not int or n < 1:
        raise ValueError("expected a positive weak-packet target")
    return max(0, (n.bit_length() - 1) // 16 - 2)


def _groups(factors):
    """Close groups at 2**64 and merge any final short group with its predecessor."""
    if not isinstance(factors, (tuple, list)):
        raise ValueError("each summand needs a list of positive factors")
    groups = []
    current = 1
    for factor in factors:
        if type(factor) is not int or factor < 1:
            raise ValueError("summand factors must be positive integers")
        current *= factor
        if current >= 1 << 64:
            groups.append(current)
            current = 1
    if not groups:
        return (current,)
    groups[-1] *= current
    return tuple(groups)


def weak_sum_plan(n, factorizations, child):
    """Replay three factorizations using child(g) -> (packet, extra exponent).

    Finite witnesses need only satisfy the lengths and allowances. The
    asymptotic friability bound is used to prove that short children exist.
    """
    exponent = weak_allowance(n)
    if exponent < 1:
        raise ValueError("a three-summand wrap requires a positive length allowance")
    if not isinstance(factorizations, (tuple, list)) or len(factorizations) != 3:
        raise ValueError("expected factorizations of three positive summands")
    groups = [_groups(factors) for factors in factorizations]
    if sum(prod(term) for term in groups) != n:
        raise ValueError("the three summands do not add up to the target")
    terms = []
    for i, term in enumerate(groups):
        native = []
        total_extra = 0
        for g in term:
            packet, extra = child(g)
            if type(extra) is not int or not 0 <= extra <= weak_allowance(g):
                raise ValueError("child exponent exceeds its native allowance")
            if packet.length != g << extra:
                raise ValueError("child packet length disagrees with its declared exponent")
            native.append(packet)
            total_extra += extra
        # k native packets already use k-1 multiplications. The outside
        # two terms receive one further doubling in the two wrap operations.
        scale = exponent if i == 0 else exponent - 1
        shift = scale + 1 - total_extra
        if shift < len(native):
            raise ValueError("insufficient dyadic allowance for this summand")
        terms.append(FactoredExterior(shift, tuple(native)))
    return FriableLengthPlan(terms[0], tuple(terms[1:])), exponent


def _weak_planner(max_quotient, witnesses):
    if type(max_quotient) is not int or max_quotient < 2:
        raise ValueError("the sieve limit must be an integer at least two")

    @cache
    def build(n):
        allowance = weak_allowance(n)
        supplied = witnesses is not None and n in witnesses
        if not supplied and (allowance == 0 or n & (n - 1) == 0):
            return certificate_plan(n), 0
        if supplied:
            factors = witnesses[n]
        else:
            if n > max_quotient:
                raise ValueError(f"smooth quotient {n} exceeds the sieve limit {max_quotient}; "
                                 "supply its three factorizations")
            largest = _largest_prime_factors(n - 2)
            factors = [_factor_chunks(u, u.bit_length(), largest)
                       for u in _smooth_triple(n, largest)]
        return weak_sum_plan(n, factors, build)

    return build


def weak_packet(n, *, witnesses=None, max_quotient=65536):
    """Construct a flexible packet. A supplied factor witness bypasses the sieve."""
    return _weak_planner(max_quotient, witnesses)(n)


def _inserter(direct_ternary, exact, max_quotient, witnesses):
    if type(max_quotient) is not int or max_quotient < 2:
        raise ValueError("the sieve limit must be an integer at least two")
    if direct_ternary:
        return lambda centre, n, shift, budget: _add_multiple(centre, n, shift, budget,
                                                              exact, max_quotient)
    weak = _weak_planner(max_quotient, witnesses)

    def insert(centre, n, shift, budget):
        if n == 0:
            return centre
        packet, extra = weak(n)
        if extra >= budget:
            raise ValueError("insufficient dyadic shift to insert the weak packet")
        return FriableLengthPlan(centre, (FactoredExterior(shift - extra, (packet,)),))

    return insert


def _centre(odd, bits, exact, insert):
    if type(odd) is not int or odd < 1 or odd % 2 == 0:
        raise ValueError("expected a positive odd integer")
    if type(bits) is not int or not 1 <= bits <= odd.bit_length():
        raise ValueError("precision must be between one and the input bit length")

    representative = 1
    factors = []
    start = 1
    while start < bits:
        stop = min(2 * start, bits)
        modulus = 1 << stop
        delta = (odd * pow(representative, -1, modulus)) % modulus - 1
        if delta:
            shift = (delta & -delta).bit_length() - 1
            coefficient = delta >> shift
            # The old residue is correct through start, so shift >= start
            # and coefficient has at most stop-shift <= shift bits.
            factor = insert(exact(1), coefficient, shift, shift)
            factors.append(factor)
            representative *= factor.length
        start = stop

    if not factors:
        return 1, 0, exact(1)
    # A k-factor product has physical length 2**(k-1) P. All multiplications
    # share the largest input width, including terms from different blocks.
    product = FactoredExterior(len(factors), tuple(factors))
    return representative, len(factors) - 1, product


def doubling_block_centre(odd, bits, *, exact=certificate_plan, max_quotient=65536,
                          witnesses=None, direct_ternary=False):
    """Return the odd representative, extra exponent and product packet."""
    insert = _inserter(direct_ternary, exact, max_quotient, witnesses)
    return _centre(odd, bits, exact, insert)


def _normalized_odd(odd, bits, exact, insert):
    if type(odd) is not int or odd < 1 or odd % 2 == 0:
        raise ValueError("expected a positive odd integer")
    if bits is None:
        quarter_length = max(1, odd.bit_length() // 4)
        bits = 1 << (quarter_length.bit_length() - 1)
    representative, exponent, centre = _centre(odd, bits, exact, insert)
    if representative > odd:
        raise ValueError("the representative exceeds the target at this precision")
    quotient = (odd - representative) >> bits
    plan = insert(centre, quotient, bits + exponent, bits)
    return plan, exponent


def normalized_odd_plan(odd, bits=None, *, exact=certificate_plan, max_quotient=65536,
                        witnesses=None, direct_ternary=False):
    """Return (packet of length 2**e * odd, e) with one insertion per correction."""
    insert = _inserter(direct_ternary, exact, max_quotient, witnesses)
    return _normalized_odd(odd, bits, exact, insert)


def exact_plan(length, *, max_quotient=65536, witnesses=None, direct_ternary=False):
    """Build an exact-length plan, recursively including the ordinary residue."""
    if type(length) is not int or length < 1:
        raise ValueError("length must be a positive integer")
    if type(max_quotient) is not int or max_quotient < 2:
        raise ValueError("the sieve limit must be an integer at least two")

    @cache
    def build(n):
        if n <= 7 or n & (n - 1) == 0:
            return certificate_plan(n)
        if n % 2 == 0:
            shift = (n & -n).bit_length() - 1
            return FactoredExterior(shift + 1, (build(n >> shift),))
        # The valuation on the outer branch has to absorb its normalization.
        precision = (n.bit_length() - 1).bit_length() + 1
        residue = n % (1 << precision)
        difference = n - residue
        valuation = (difference & -difference).bit_length() - 1
        outer, exponent = _normalized_odd(difference >> valuation, None, build, insert)
        exterior = FactoredExterior(valuation - exponent, (outer,))
        return FriableLengthPlan(build(residue), (exterior,))

    insert = _inserter(direct_ternary, build, max_quotient, witnesses)
    return build(length)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("length", type=int)
    parser.add_argument("--max-quotient", type=int, default=65536)
    parser.add_argument("--weak", action="store_true", help="return a flexible-length packet")
    parser.add_argument("--witnesses", type=argparse.FileType("r"), metavar="JSON")
    parser.add_argument("--verify", action="store_true", help="check both dense Laurent Grams")
    args = parser.parse_args()
    try:
        witnesses = None
        if args.witnesses is not None:
            with args.witnesses as stream:
                data = json.load(stream)
            if not isinstance(data, dict):
                raise ValueError("expected a JSON object of factorizations")
            witnesses = {int(key): factors for key, factors in data.items()}
        if args.weak:
            plan, exponent = weak_packet(args.length, witnesses=witnesses,
                                         max_quotient=args.max_quotient)
        else:
            plan = exact_plan(args.length, witnesses=witnesses, max_quotient=args.max_quotient)
            exponent = 0
        if args.verify:
            from theory.code.complementary_matrix_packets import check_grams, spread_packet

            check_grams(spread_packet(plan.packet()), plan.length << plan.width_exponent)
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps({"length": plan.length, "extra_exponent": exponent,
                      "width_exponent": plan.width_exponent,
                      "order": plan.length << plan.width_exponent, "verified": args.verify}))


if __name__ == "__main__":
    main()
