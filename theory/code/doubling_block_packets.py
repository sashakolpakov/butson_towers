"""Replay the doubling of low-bit precision with exact polynomial packets.

From the repository root, run
    PYTHONPATH=src:. python -m theory.code.doubling_block_packets LENGTH
Use --weak to construct a packet of length 2**e times LENGTH. Supply large
ternary steps with --witnesses FILE, a JSON object mapping decimal targets
to three lists of factors (use [] for one). The finite finder uses a sieve.
Inputs with zero length allowance use the existing exact packet planner.
Only --verify materializes taps, subject to the existing dense replay limit.
Use --sample-witnesses FILE to find missing large factorizations and
save them in the same replay format. --entry ROW COL reads a sign from
the cyclic matrix without expanding it.

Use --theorem LENGTH for the unrestricted exact-length algorithm, or
--interval X for a certified order strictly above X. Both accept --entry.
The theorem search runs to completion without a fixed sieve or trial cap.
Use --save-plan FILE to keep its full recipe and --replay-plan FILE to
recover the same matrix without repeating the search.
"""

import argparse
import json
from functools import cache
from math import prod
from pathlib import Path
from random import Random, SystemRandom
from tempfile import NamedTemporaryFile

from theory.code.complementary_matrix_lengths import ExactLengthPlan, PacketPlan, dyadic_order_above
from theory.code.friable_packet_lengths import (
    FactoredExterior, FriableLengthPlan, _factor_chunks, _largest_prime_factors,
    _smooth_triple, certificate_plan,
)
from theory.code.smooth_packet_witnesses import (
    find_weak_witness, group_factors as _groups, weak_allowance,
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


def _weak_planner(max_quotient, witnesses, find_witness=None):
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
        elif n > max_quotient and find_witness is not None:
            factors = find_witness(n)
        else:
            if n > max_quotient:
                raise ValueError(f"smooth quotient {n} exceeds the sieve limit {max_quotient}; "
                                 "supply its three factorizations")
            largest = _largest_prime_factors(n - 2)
            factors = [_factor_chunks(u, u.bit_length(), largest)
                       for u in _smooth_triple(n, largest)]
        return weak_sum_plan(n, factors, build)

    return build


def weak_packet(n, *, witnesses=None, max_quotient=65536, find_witness=None):
    """Construct a flexible packet. A supplied factor witness bypasses the sieve."""
    return _weak_planner(max_quotient, witnesses, find_witness)(n)


def _inserter(direct_ternary, exact, max_quotient, witnesses, find_witness=None):
    if type(max_quotient) is not int or max_quotient < 2:
        raise ValueError("the sieve limit must be an integer at least two")
    if direct_ternary:
        return lambda centre, n, shift, budget: _add_multiple(centre, n, shift, budget,
                                                              exact, max_quotient)
    return _weak_inserter(_weak_planner(max_quotient, witnesses, find_witness))


def _weak_inserter(weak):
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


def exact_plan(length, *, max_quotient=65536, witnesses=None, direct_ternary=False, find_witness=None):
    """Build an exact-length plan, recursively including the ordinary residue."""
    def make_inserter(build):
        return _inserter(direct_ternary, build, max_quotient, witnesses, find_witness)

    return _exact_planner(certificate_plan, make_inserter)(length)


def _exact_planner(base, make_inserter):
    @cache
    def build(n):
        if n <= 7 or n & (n - 1) == 0:
            return base(n)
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

    def exact(n):
        if type(n) is not int or n < 1:
            raise ValueError("length must be a positive integer")
        return build(n)

    insert = make_inserter(build)
    return exact


def _binary_packet(n):
    """An exact finite-base certificate with at most one exterior per binary digit."""
    valuation = (n & -n).bit_length() - 1
    odd = n >> valuation
    if odd == 1:
        return PacketPlan(0, valuation, ())
    # odd = 1 + 2 * sum(2**j). Each indicated dyadic exterior is a width-two seed.
    summands = odd >> 1
    pieces = tuple(PacketPlan(0, j, ()) for j in range(summands.bit_length())
                   if (summands >> j) & 1)
    exact = ExactLengthPlan(odd, 1, pieces)
    return FactoredExterior(valuation + 1, (exact,)) if valuation else exact


def _theorem_weak_planner(rng):
    if rng is None:
        rng = SystemRandom()

    @cache
    def build(n, outer=True):
        allowance = weak_allowance(n)
        if allowance and n & (n - 1):
            factors = find_weak_witness(n, outer=outer, rng=rng)
            if factors is not None:
                # Only the first ternary split may use the larger smoothness bound.
                return weak_sum_plan(n, factors, lambda g: build(g, False))
        return _binary_packet(n), 0

    return build


def theorem_weak_packet(n, *, rng=None):
    """Construct a weak packet for every positive input, using the two-level smooth search."""
    return _theorem_weak_planner(rng)(n)


def _theorem_exact_planner(rng):
    insert = _weak_inserter(_theorem_weak_planner(rng))
    return _exact_planner(_binary_packet, lambda build: insert)


def theorem_exact_plan(length, *, rng=None):
    """Build an exact packet from its length alone, with the short-interval width bound."""
    return _theorem_exact_planner(rng)(length)


def theorem_order_above(bound, *, rng=None):
    """Return the first successful dyadic rounding, its base recipe and Walsh padding."""
    return dyadic_order_above(bound, _theorem_exact_planner(rng))


class SmoothTripleSearch:
    """Bound the primes and number of trials separately for each missing node."""

    def __init__(self, bound, trials, rng):
        if bound < 2 or trials < 1:
            raise ValueError("the factor bound must be at least two and trials must be positive")
        largest = _largest_prime_factors(bound)
        self.primes = [p for p in range(2, bound + 1) if largest[p] == p]
        self.bound = bound
        self.trials = trials
        self.rng = rng
        self.witnesses = {}

    def _factor(self, value):
        factors = []
        for p in self.primes:
            if p*p > value:
                break
            while value % p == 0:
                factors.append(p)
                value //= p
        if value > self.bound:
            return None
        if value > 1:
            factors.append(value)
        return factors

    def find(self, n):
        if n in self.witnesses:
            return self.witnesses[n]
        allowance = weak_allowance(n)
        if not allowance:
            raise ValueError("a sampled ternary node needs a positive allowance")
        for _ in range(self.trials):
            # Two distinct uniform cuts give a uniform ordered composition,
            # also for targets exceeding the platform's range-length limit.
            first = self.rng.randrange(1, n)
            second = self.rng.randrange(1, n-1)
            if second >= first:
                second += 1
            a, b = sorted((first, second))
            terms = []
            for value in (a, b-a, n-b):
                factors = self._factor(value)
                if factors is None:
                    break
                groups = _groups(factors)
                cost = len(groups) - 1 + sum(weak_allowance(g) for g in groups)
                terms.append((cost, factors))
            if len(terms) == 3:
                # The middle packet has one more free doubling than either exterior.
                terms.sort(key=lambda pair: pair[0], reverse=True)
                if terms[0][0] <= allowance and terms[1][0] < allowance:
                    self.witnesses[n] = [factors for _, factors in terms]
                    return self.witnesses[n]
        raise ValueError(f"no fitting smooth triple for {n} in {self.trials} trials "
                         f"with prime factors at most {self.bound}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("length", type=int, nargs="?")
    target.add_argument("--interval", type=int, metavar="X",
                        help="apply the theorem planner to find a matrix order strictly above X")
    target.add_argument("--replay-plan", type=Path, metavar="FILE",
                        help="read a saved packet recipe without running the search")
    parser.add_argument("--save-plan", type=Path, metavar="FILE",
                        help="save the exact operations and final Walsh factor of the theorem construction")
    parser.add_argument("--theorem", action="store_true", help="use the unrestricted packet construction")
    parser.add_argument("--max-quotient", type=int, help="finite planner sieve limit (default 65536)")
    parser.add_argument("--weak", action="store_true", help="return a flexible-length packet")
    parser.add_argument("--witnesses", type=argparse.FileType("r"), metavar="JSON")
    parser.add_argument("--sample-witnesses", type=Path, metavar="JSON",
                        help="sample missing factorizations and save replay data on success")
    parser.add_argument("--factor-bound", type=int, help="largest sampled prime factor (default 4096)")
    parser.add_argument("--trials", type=int, help="sampling limit per missing node (default 10000)")
    parser.add_argument("--seed", type=int, help="use repeatable pseudorandom sampling draws")
    parser.add_argument("--entry", type=int, nargs=2, action="append", metavar=("ROW", "COL"),
                        help="read a zero-based sign from the implicit real matrix")
    parser.add_argument("--verify", action="store_true", help="check both dense Laurent Grams")
    args = parser.parse_args()
    try:
        theorem = args.theorem or args.interval is not None or args.save_plan is not None
        replay = args.replay_plan is not None
        if (theorem or replay) and any(option is not None for option in (
                args.max_quotient, args.witnesses, args.sample_witnesses, args.factor_bound, args.trials)):
            raise ValueError("the theorem planner chooses its own factor bounds and witnesses")
        if args.interval is not None and args.weak:
            raise ValueError("interval search requires an exact packet")
        if replay and (args.weak or args.seed is not None):
            raise ValueError("a replay uses the saved packet and requires no search options")
        witnesses = None
        if args.witnesses is not None:
            with args.witnesses as stream:
                data = json.load(stream)
            if not isinstance(data, dict):
                raise ValueError("expected a JSON object of factorizations")
            witnesses = {int(key): factors for key, factors in data.items()}
        search = None
        padding = 0
        exponent = 0
        interval = args.interval
        if replay:
            from theory.code.theorem_packet_recipe import decode_plan

            recipe = json.loads(args.replay_plan.read_text())
            plan, exponent, padding = decode_plan(recipe)
            if recipe["kind"] == "interval":
                interval = recipe["target"]
        elif theorem:
            rng = Random(args.seed) if args.seed is not None else None
            if args.interval is not None:
                _, plan, padding = theorem_order_above(args.interval, rng=rng)
            elif args.weak:
                plan, exponent = theorem_weak_packet(args.length, rng=rng)
            else:
                plan = theorem_exact_plan(args.length, rng=rng)
            if args.save_plan is not None:
                from theory.code.theorem_packet_recipe import encode_plan

                kind = "interval" if interval is not None else ("weak" if args.weak else "exact")
                target_value = interval if interval is not None else args.length
                recipe = encode_plan(plan, kind, target_value, exponent, padding)
        else:
            if args.sample_witnesses:
                bound = 4096 if args.factor_bound is None else args.factor_bound
                trials = 10000 if args.trials is None else args.trials
                search = SmoothTripleSearch(bound, trials, Random(args.seed))
            options = {"witnesses": witnesses,
                       "max_quotient": 65536 if args.max_quotient is None else args.max_quotient,
                       "find_witness": search.find if search else None}
            if args.weak:
                plan, exponent = weak_packet(args.length, **options)
            else:
                plan = exact_plan(args.length, **options)
        if args.verify:
            from theory.code.complementary_matrix_packets import check_grams, spread_packet

            check_grams(spread_packet(plan.packet()), plan.length << plan.width_exponent)
        order = plan.length << (plan.width_exponent + padding)
        result = {"length": plan.length, "extra_exponent": exponent,
                  "width_exponent": plan.width_exponent, "order": order, "verified": args.verify}
        if interval is not None:
            result.update(gap=order - interval, extra_walsh_doublings=padding)
        if args.entry:
            from theory.code.complementary_matrix_entries import IndexedHadamard

            matrix = IndexedHadamard(plan, extra_doublings=padding)
            result["entries"] = [{"row": i, "column": j, "value": matrix.entry(i, j)}
                                 for i, j in args.entry]
        if search:
            data = {**(witnesses or {}), **search.witnesses}
            _write_json(args.sample_witnesses, data, indent=2)
        if args.save_plan is not None:
            _write_json(args.save_plan, recipe)
    except (ValueError, IndexError, OSError, RecursionError) as error:
        parser.error(str(error))
    print(json.dumps(result))


def _write_json(path, data, indent=None):
    temporary_path = None
    try:
        with NamedTemporaryFile(mode="w", dir=path.parent, delete=False) as temp:
            temporary_path = Path(temp.name)
            json.dump(data, temp, sort_keys=True, indent=indent,
                      separators=(",", ":") if indent is None else None)
            temp.write("\n")
        temporary_path.replace(path)
    finally:
        if temporary_path is not None:
            temporary_path.unlink(missing_ok=True)


if __name__ == "__main__":
    # The local CLI accepts and prints arbitrary-size decimal orders and indices.
    import sys
    if hasattr(sys, "set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    main()
