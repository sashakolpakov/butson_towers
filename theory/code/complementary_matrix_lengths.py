"""Construct length certificates for the two-colour polynomial matrix theorem."""

import argparse
import json
from dataclasses import asdict, dataclass
from fractions import Fraction
from math import prod


@dataclass(frozen=True)
class Multiplier:
    exterior_exponent: int
    middle: "PacketPlan"

    @property
    def factor(self):
        return 2 * ((2 << self.exterior_exponent) + self.middle.length)


@dataclass(frozen=True)
class PacketPlan:
    depth: int
    seed_exponent: int
    multipliers: tuple[Multiplier, ...]

    @property
    def length(self):
        return (1 << self.seed_exponent) * prod(step.factor for step in self.multipliers)

    @property
    def width_exponent(self):
        # A dyadic seed can always be evaluated at width two. When a
        # multiplier is used it needs the same width as the whole product.
        return max((2 + step.middle.width_exponent for step in self.multipliers), default=1)

    def packet(self, width_exponent=None):
        """Expand a feasible certificate into literal integer coefficients."""
        from theory.code.complementary_matrix_packets import (
            MAX_ENTRIES, dyadic_packet, packet_product, packet_sum,
        )

        exponent = self.width_exponent if width_exponent is None else width_exponent
        if exponent < self.width_exponent:
            raise ValueError("insufficient width for the selected multipliers")
        if 2 * exponent >= (MAX_ENTRIES // self.length).bit_length():
            raise ValueError("dense replay exceeds the entry budget")
        packet = dyadic_packet(1 << self.seed_exponent, 1 << exponent)
        for step in self.multipliers:
            middle = step.middle.packet(exponent - 2)
            packet = packet_product(packet, packet_sum(1 << step.exterior_exponent, middle))
        return packet


def plan_length(bound, depth):
    """Choose a length below a rational bound using exact dyadic comparisons."""
    bound = Fraction(bound)
    if bound < 1 or not isinstance(depth, int) or depth < 0:
        raise ValueError("bound must be at least one and depth a nonnegative integer")
    reserve = (bound.numerator // bound.denominator).bit_length() - 1
    value = 1 << reserve
    steps = []
    while depth and reserve >= 2 and value < bound:
        residual = (bound - value) / value
        if residual > Fraction(1, 2):
            j = 0
        else:
            # Pick the least g=2^j with 2g*r >= r^(-s), where r is
            # the residual and s is the depth of the middle (at least 1).
            power = max(1, depth - 1) + 1
            if power >= reserve:
                j = reserve - 2
            else:
                threshold = (residual.denominator**power - 1) // residual.numerator**power
                j = max(0, threshold.bit_length() - 1)
        j = min(j, reserve - 2)
        limit = (2 << j) * residual
        if limit < 1:
            break
        middle = plan_length(limit, depth - 1)
        step = Multiplier(j, middle)
        steps.append(step)
        value = (value >> (j + 2)) * step.factor
        reserve -= j + 2
    return PacketPlan(depth, reserve, tuple(steps))


@dataclass(frozen=True)
class ExactLengthPlan:
    length: int
    centre: int
    pieces: tuple[PacketPlan, ...]

    @property
    def width_exponent(self):
        return 1 + sum(1 + p.width_exponent for p in self.pieces)

    def packet(self):
        from theory.code.complementary_matrix_packets import MAX_ENTRIES, dyadic_packet, packet_wrap

        if 2 * self.width_exponent >= (MAX_ENTRIES // self.length).bit_length():
            raise ValueError("dense replay exceeds the entry budget")
        result = dyadic_packet(self.centre)
        for piece in self.pieces:
            result = packet_wrap(piece.packet(), result)
        return result


def exact_length_plan(length, depth=None):
    """Wrap the summands around a one- or two-tap centre to make the exact length."""
    if not isinstance(length, int) or length < 1:
        raise ValueError("expected a positive integer length")
    if depth is None:
        # log_2(log_2 length) rounded within a bounded additive error,
        # sufficient for the cubic bound and computable from integers.
        depth = (length.bit_length() - 1).bit_length()
    if not isinstance(depth, int) or depth < 0:
        raise ValueError("depth must be a nonnegative integer")
    pieces = []
    centre = 1 if length % 2 else 2
    remainder = (length - centre) // 2
    while remainder:
        plan = plan_length(remainder, depth)
        pieces.append(plan)
        remainder -= plan.length
    return ExactLengthPlan(length, centre, tuple(pieces))


def order_above(bound, depth=None):
    """Return a certified order strictly above a positive integer, its plan and Walsh padding."""
    return dyadic_order_above(bound, lambda q: exact_length_plan(q, depth))


def dyadic_order_above(bound, exact):
    """Scan the distinct dyadic roundings and test the exact plan of each odd part."""
    if not isinstance(bound, int) or bound < 1:
        raise ValueError("the lower bound must be a positive integer")
    previous = None
    for power in range(bound.bit_length() + 1):
        order = ((bound >> power) + 1) << power
        if order == previous:
            continue
        previous = order
        valuation = (order & -order).bit_length() - 1
        plan = exact(order >> valuation)
        if valuation >= plan.width_exponent:
            return order, plan, valuation - plan.width_exponent
    raise AssertionError("the next power of two must supply a Walsh order")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    target = parser.add_mutually_exclusive_group(required=True)
    target.add_argument("--odd-part", type=int, help="construct a real Hadamard matrix at this odd part")
    target.add_argument("--length", type=int, help="construct a binary square polynomial matrix at this exact length")
    target.add_argument("--above", type=int, help="find a certified Hadamard order strictly above this integer")
    parser.add_argument("--depth", type=int)
    parser.add_argument("--entry", type=int, nargs=2, action="append", metavar=("ROW", "COL"),
                        help="evaluate a zero-based cyclic matrix entry from the certificate")
    parser.add_argument("--verify", action="store_true",
                        help="materialize a feasible polynomial and check both Laurent Grams")
    args = parser.parse_args()
    try:
        if args.odd_part is not None and (args.odd_part < 1 or args.odd_part % 2 == 0):
            raise ValueError("expected a positive odd integer")
        padding = 0
        if args.above is None:
            plan = exact_length_plan(args.length if args.odd_part is None else args.odd_part, args.depth)
            order = plan.length << plan.width_exponent
        else:
            order, plan, padding = order_above(args.above, args.depth)
        if args.verify:
            from theory.code.complementary_matrix_packets import check_grams, spread_packet

            polynomial = spread_packet(plan.packet())
            check_grams(polynomial, plan.length << plan.width_exponent)
        record = {"order": order, "length": plan.length, "centre_length": plan.centre,
                  "width_exponent": plan.width_exponent,
                  "wrapped_lengths": [piece.length for piece in plan.pieces],
                  "packets": [asdict(piece) for piece in plan.pieces],
                  "verified": args.verify}
        if args.odd_part is not None or args.above is not None:
            record["odd_part"] = plan.length
            record["sufficient_dyadic_exponent"] = plan.width_exponent
        if args.above is not None:
            record["gap"] = order - args.above
            record["extra_walsh_doublings"] = padding
        if args.entry:
            from theory.code.complementary_matrix_entries import IndexedHadamard

            matrix = IndexedHadamard(plan, extra_doublings=padding)
            record["entries"] = [{"row": i, "column": j, "value": matrix.entry(i, j)}
                                 for i, j in args.entry]
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
