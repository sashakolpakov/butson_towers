"""Exact CRT allocation and pair counts for the coherent fourth-power construction.

Run with an order divisible by four. The default counts pairs for
J - 2I copy signs. With --nested it counts pairs for the two-level
construction with block-triangular copy signs. Both counts are exact
and neither allocates the sign square.
"""

import argparse
import json
from dataclasses import dataclass
from fractions import Fraction
from itertools import count
from math import gcd, isqrt, prod


KLEIN_HADAMARD = (1, 1, 1, -1)


def odd_primes(start):
    for candidate in count(start, 2):
        if all(candidate % d for d in range(3, isqrt(candidate) + 1, 2)):
            yield candidate


def native_transfer(left, right):
    """Compute left (H/2) right for row-major 2-by-2 integer matrices."""
    a, b, c, d = left
    e, f, g, h = right
    doubled = (
        (a + b) * e + (a - b) * g,
        (a + b) * f + (a - b) * h,
        (c + d) * e + (c - d) * g,
        (c + d) * f + (c - d) * h,
    )
    if any(value % 2 for value in doubled):
        raise ValueError("transfer has a nonintegral entry")
    return tuple(value // 2 for value in doubled)


def allocate_copies(quarter_order, factor_sizes):
    """Choose p_i < a_i <= 2p_i by CRT, then put all excess in group one."""
    if not factor_sizes or any(p < 2 for p in factor_sizes):
        raise ValueError("positive factor sizes greater than one are required")
    length = prod(factor_sizes)
    widths = [length // p for p in factor_sizes]
    if any(gcd(w, p) != 1 for w, p in zip(widths, factor_sizes)):
        raise ValueError("factor sizes must be pairwise coprime")
    copies = []
    for p, w in zip(factor_sizes, widths):
        residue = (quarter_order * pow(w, -1, p)) % p
        copies.append(p + (residue or p))
    slack = quarter_order - sum(a * w for a, w in zip(copies, widths))
    if slack < 0:
        raise ValueError("the order is too small for this list of CRT factors")
    cycles, remainder = divmod(slack, length)
    if remainder:
        raise ArithmeticError("the CRT residual is not a multiple of L")
    copies[0] += cycles * factor_sizes[0]
    return tuple(copies)


def group_widths(factor_sizes, copies):
    if len(factor_sizes) != len(copies) or not copies:
        raise ValueError("one copy count is required per factor")
    if any(p < 2 for p in factor_sizes) or any(a < 5 for a in copies):
        raise ValueError("factor sizes must exceed one and copy counts must be at least five")
    length = prod(factor_sizes)
    return tuple(4 * a * (length // p) for a, p in zip(copies, factor_sizes))


def directed_failed_pairs(factor_sizes, copies):
    """Count ordered distinct failed row pairs, equally the column count."""
    widths = group_widths(factor_sizes, copies)
    including_diagonal = 0
    for i, rows in enumerate(widths):
        for j, cols in enumerate(widths):
            shared = [p for site, p in enumerate(factor_sizes) if site != i and site != j]
            # Equal Klein labels, and at most one unequal shared coordinate.
            agreeing = rows * cols // (4 * prod(shared))
            including_diagonal += agreeing * (1 + sum(p - 1 for p in shared))
    return including_diagonal - sum(widths)


def factors_up_to(target):
    """Reserve prime 5 for tuning after the consecutive main factors."""
    factor_sizes = [3 ** 4]
    length = factor_sizes[0]
    if length > target:
        raise ValueError("the order is below the range of this multi-group schedule")
    for candidate in odd_primes(7):
        p = candidate ** 4
        next_length = length * p
        if next_length > target:
            break
        factor_sizes.append(p)
        length = next_length
    tuning = 1
    while length * tuning * 5 ** 4 <= target:
        tuning *= 5 ** 4
    if tuning > 1:
        factor_sizes.append(tuning)
    if len(factor_sizes) < 2:
        raise ValueError("the order is below the range of this multi-group schedule")
    return tuple(factor_sizes)


def fourth_power_schedule(order):
    """Use the fixed-3, tuning-5 schedule of the subproduct proof.

    For N=order/4 use B=bit_length(N), D=bit_length(B) and target
    floor(N D / B**5). This replaces (log N)**5/log log N by the
    asymptotically proportional B**5/D using exact integer arithmetic.
    """
    if order <= 0 or order % 4:
        raise ValueError("the order must be a positive multiple of four")
    quarter_order = order // 4
    bits = quarter_order.bit_length()
    target = quarter_order * bits.bit_length() // bits ** 5
    factors = factors_up_to(target)
    return factors, allocate_copies(quarter_order, factors)


@dataclass(frozen=True)
class NestedSchedule:
    primary: tuple
    auxiliary: tuple
    paired_copies: tuple
    single_copies: tuple
    full_copies: int

    def types(self):
        """Yield (omitted coordinate indices, multiplicity) for each type."""
        yield (), self.full_copies
        first_aux = len(self.primary)
        for j, a in enumerate(self.single_copies):
            yield (first_aux + j,), a
        for i, copies in enumerate(self.paired_copies):
            for j, a in enumerate(copies):
                yield (i, first_aux + j), a


def nested_multiplicities(quarter_order, primary, auxiliary):
    primary, auxiliary = tuple(primary), tuple(auxiliary)
    if not primary or not auxiliary:
        raise ValueError("the nested construction needs both primary and auxiliary factors")
    factors = primary + auxiliary
    length = prod(factors)
    if any(p < 2 or gcd(p, length // p) != 1 for p in factors):
        raise ValueError("all primary and auxiliary factors must be pairwise coprime and exceed one")
    P, F = prod(primary), prod(auxiliary)
    if max(primary) > F:
        raise ValueError("the largest primary factor exceeds the auxiliary product")
    widths = [F // r for r in auxiliary]
    inverses = [pow(w, -1, r) for w, r in zip(widths, auxiliary)]

    def positive_residues(target):
        return [25 + (target * inv - 25) % r for inv, r in zip(inverses, auxiliary)]

    paired = []
    pair_total = 0
    # The first term suffices for fourth powers of odd primes (all >= 81).
    # The second also allows direct algebraic checks with smaller moduli.
    floor = max(2 * len(auxiliary) * F, sum((r + 24) * w for r, w in zip(auxiliary, widths)))
    for p in primary:
        coefficient = P // p
        magnitude = floor + (quarter_order * pow(coefficient, -1, p) - floor) % p
        copies = positive_residues(magnitude)
        excess = magnitude - sum(a * w for a, w in zip(copies, widths))
        cycles, remainder = divmod(excess, F)
        if cycles < 0 or remainder:
            raise ArithmeticError("primary coefficient failed its auxiliary CRT reconstruction")
        copies[0] += cycles * auxiliary[0]
        paired.append(tuple(copies))
        pair_total += coefficient * magnitude
    residual, remainder = divmod(quarter_order - pair_total, P)
    if remainder:
        raise ArithmeticError("paired contribution does not realize the primary residues")
    singles = positive_residues(residual)
    full, remainder = divmod(residual - sum(a * w for a, w in zip(singles, widths)), F)
    if remainder:
        raise ArithmeticError("single-omission contribution does not realize the auxiliary residues")
    if full < 25:
        raise ValueError("the nested target cannot fund 25 copies of every type")
    return NestedSchedule(primary, auxiliary, tuple(paired), tuple(singles), full)


def nested_schedule(order):
    """Integer logarithmic scales for the two-level proof.

    X and Y are proportional to log N and log log N, respectively. The
    cutoff 4Y gives F = X**(16/log(2) + o(1)), still above every primary
    size and still polynomial in X. All displayed pair bounds follow
    with the same exponents as for natural logarithms.
    """
    if order <= 0 or order % 4:
        raise ValueError("the order must be a positive multiple of four")
    quarter = order // 4
    X = quarter.bit_length()
    Y = X.bit_length()
    cutoff = 4 * Y
    primes = odd_primes(3)
    auxiliary = []
    for prime in primes:
        if prime > cutoff:
            break
        if prime != 5:
            auxiliary.append(prime ** 4)
    length = prod(auxiliary)
    target = quarter * Y // (X * sum(auxiliary))
    if length > target:
        raise ValueError("the auxiliary fourth-power product exceeds the nested target scale")
    primary = []
    while length * prime ** 4 <= target:
        primary.append(prime ** 4)
        length *= prime ** 4
        prime = next(primes)
    tuning = 1
    while length * tuning * 5 ** 4 <= target:
        tuning *= 5 ** 4
    if tuning > 1:
        primary.append(tuning)
    if not primary:
        raise ValueError("the nested target has no room for a primary fourth-power factor")
    return nested_multiplicities(quarter, primary, auxiliary)


def nested_copy_sign(size, row, column):
    """One entry of J - 2B, with lower triangular diagonal blocks of B."""
    if size < 25 or not 0 <= row < size or not 0 <= column < size:
        raise ValueError("a nested copy block needs at least 25 copies and valid indices")
    # Blocks have size four, except the final block of size four to seven.
    start = 4 * min(row // 4, size // 4 - 1)
    local_row = row - start
    negative = (row == column or (local_row >= 2 and column == start)
                or (local_row in (2, 3) and column == start + 1))
    return -1 if negative else 1


def nested_pair_counts(schedule):
    """Count failures on both axes. Every copy contraction is positive."""
    factors = schedule.primary + schedule.auxiliary
    length = prod(factors)
    types = list(schedule.types())
    widths = [4 * a * (length // prod(factors[i] for i in omitted))
              for omitted, a in types]
    order = sum(widths)
    primary_sum = sum(p - 1 for p in schedule.primary)
    auxiliary_sum = sum(r - 1 for r in schedule.auxiliary)
    first_aux = len(schedule.primary)
    if any(a < 25 for _, a in types):
        raise ValueError("the exact nested count requires at least 25 copies of every type")
    total = total_forced = maximum = 0
    minimum = minimum_forced = order
    for (own, _), width in zip(types, widths):
        partners = 0
        for (other, _), other_width in zip(types, widths):
            omitted = set(own).union(other)
            # The mismatch set can contain at most one retained primary and
            # one retained auxiliary, in any combination. Every such pair
            # is omitted together by one populated summation type.
            primary_options = 1 + primary_sum - sum(factors[i] - 1 for i in omitted if i < first_aux)
            aux_options = 1 + auxiliary_sum - sum(factors[i] - 1 for i in omitted if i >= first_aux)
            common_width = 4 * (length // prod(factors[i] for i in omitted))
            partners += (other_width // common_width) * primary_options * aux_options
        partners -= 1  # The reference label was counted.
        forced = primary_sum + auxiliary_sum - sum(factors[i] - 1 for i in own)
        total += width * partners
        total_forced += width * forced
        maximum = max(maximum, partners)
        minimum = min(minimum, partners)
        minimum_forced = min(minimum_forced, forced)
    denominator = order * (order - 1)
    return {
        "order": order,
        "directed_failed_pairs_per_axis": total,
        "mixed_pair_failure_probability": str(Fraction(total, denominator)),
        "maximum_failed_partners": maximum,
        "minimum_failed_partners": minimum,
        "directed_failed_pairs_forced_by_single_coordinate_changes": total_forced,
        "guaranteed_failed_partners_every_label_from_single_coordinate_changes": minimum_forced,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("order", type=int)
    parser.add_argument("--nested", action="store_true", help="count both axes with the two-level schedule")
    args = parser.parse_args()
    try:
        if args.nested:
            schedule = nested_schedule(args.order)
            print(json.dumps({
                "primary_factor_sizes": schedule.primary,
                "auxiliary_factor_sizes": schedule.auxiliary,
                "paired_copy_counts": schedule.paired_copies,
                "single_copy_counts": schedule.single_copies,
                "full_copy_count": schedule.full_copies,
                **nested_pair_counts(schedule),
            }, indent=2))
            return
        factor_sizes, copies = fourth_power_schedule(args.order)
    except ValueError as error:
        parser.error(str(error))
    failed = directed_failed_pairs(factor_sizes, copies)
    probability = Fraction(failed, args.order * (args.order - 1))
    print(json.dumps({
        "order": args.order,
        "odd_factor_sizes": factor_sizes,
        "copy_counts": copies,
        "group_widths": group_widths(factor_sizes, copies),
        "directed_failed_pairs_per_axis": failed,
        "mixed_pair_failure_probability": str(probability),
    }, indent=2))


if __name__ == "__main__":
    main()
