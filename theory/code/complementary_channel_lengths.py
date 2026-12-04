"""Integer length certificates for the iterated complementary-channel construction."""

import argparse
import json
from dataclasses import asdict, dataclass
from math import prod


def channel_count(depth, limit):
    """Return k at this depth, or None if k exceeds the given limit."""
    if depth < 0 or limit < 0:
        raise ValueError("depth and limit must be nonnegative")
    k = 2
    for _ in range(depth):
        if k + 2 >= limit.bit_length():
            return None
        k = 1 << (k + 2)
    return k if k <= limit else None


@dataclass(frozen=True)
class LengthPlan:
    seed_exponent: int
    multipliers: tuple["Multiplier", ...]

    @property
    def length(self):
        return (1 << self.seed_exponent) * prod(step.factor for step in self.multipliers)

    def binary_words(self, channels):
        """Expand this tree into its indexed binary words at the selected channel count."""
        from theory.code.clifford_complementary_kernel import ComplementaryKernel
        from theory.code.symmetric_hadamard_orders import golay_pair

        if channels < 2 or channels % 2:
            raise ValueError("the number of input channels must be positive and even")
        words = golay_pair(1 << self.seed_exponent) * (channels // 2)
        for step in self.multipliers:
            pair = golay_pair(1 << step.pair_exponent)
            secondary = step.secondary.binary_words(step.secondary_channels)
            words = ComplementaryKernel.from_polynomials(pair + secondary).apply(words)
        return words


@dataclass(frozen=True)
class Multiplier:
    pair_exponent: int
    secondary_channels: int
    secondary: LengthPlan

    @property
    def factor(self):
        return 2 * ((2 << self.pair_exponent) + self.secondary_channels * self.secondary.length)


def plan_length(target, depth):
    """Return an attainable integer length at most target, with its construction tree."""
    if target < 1 or depth < 0:
        raise ValueError("target must be positive and depth nonnegative")
    reserve = target.bit_length() - 1
    value = 1 << reserve
    k = channel_count(depth - 1, target) if depth else None
    steps = []
    while k is not None and value < target:
        # With r=(target-value)/value, choose the least j with
        # 2^(j+1) r^2 >= k, so G=2^(j+1)r/k is between 1/r and 2/r.
        deficit = target - value
        denominator = deficit * deficit
        ceiling = (k * value * value + denominator - 1) // denominator
        j = max(0, (ceiling - 1).bit_length() - 1)
        cost = j + 2
        if cost > reserve:
            break
        limit = ((2 << j) * deficit) // (k * value)
        subplan = plan_length(limit, depth - 1)
        step = Multiplier(j, k, subplan)
        steps.append(step)
        value = (value >> cost) * step.factor
        reserve -= cost
    return LengthPlan(reserve, tuple(steps))


@dataclass(frozen=True)
class OddPartPlan:
    odd_part: int
    depth: int
    channels: int | None
    families: tuple[LengthPlan, ...]
    singleton_pairs: int

    @property
    def interval_count(self):
        return self.singleton_pairs + (self.channels or 0) // 2 * len(self.families)

    @property
    def exponent(self):
        return 16 * self.interval_count + 1 if self.odd_part > 1 else 0

    def certificate(self):
        return {
            "odd_part": self.odd_part,
            "depth": self.depth,
            "channels_per_used_family": self.channels,
            "families": [asdict(plan) for plan in self.families],
            "family_lengths": [plan.length for plan in self.families],
            "singleton_pairs": self.singleton_pairs,
            "pair_intervals": self.interval_count,
            "sufficient_dyadic_exponent": self.exponent,
        }

    def matrix(self):
        """Expand the words and cyclic coefficient lists, keeping the final matrix indexed."""
        from theory.code.yang_complementary_orders import symmetric_from_families

        families = (plan.binary_words(self.channels) for plan in self.families)
        return symmetric_from_families(self.odd_part, families, self.singleton_pairs, self.exponent)


def plan_odd_part(q, depth):
    """Choose the length decomposition and a sufficient exponent, using only integers."""
    if q < 1 or q % 2 == 0 or depth < 0:
        raise ValueError("q must be positive and odd and depth nonnegative")
    width = (q - 1) // 2
    k = channel_count(depth, 2 * width)
    if k is None:
        remainder, singletons = 0, width
    else:
        remainder, singletons = divmod(width, k // 2)
    plans = []
    while remainder:
        plan = plan_length(remainder, depth)
        plans.append(plan)
        remainder -= plan.length
    return OddPartPlan(q, depth, k if plans else None, tuple(plans), singletons)


def odd_part_certificate(q, depth):
    """Return the original arithmetic-only certificate for an odd part."""
    return plan_odd_part(q, depth).certificate()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--odd-part", type=int, required=True)
    parser.add_argument("--depth", type=int, required=True)
    parser.add_argument("--entry", nargs=2, type=int, action="append", metavar=("ROW", "COL"),
                        help="expand the word families and return this zero-based matrix entry")
    parser.add_argument("--verify", action="store_true", help="check every unpadded cyclic Gram block")
    args = parser.parse_args(argv)
    try:
        plan = plan_odd_part(args.odd_part, args.depth)
        result = plan.certificate()
        if args.entry or args.verify:
            matrix = plan.matrix()
            if args.verify:
                matrix.verify()
            result["matrix_order"] = f"{matrix.q} * 2^{matrix.exponent}"
            result["base_dyadic_exponent"] = matrix.base_exponent
            result["all_cyclic_gram_blocks_checked"] = args.verify
            result["entries"] = [{"row": i, "col": j, "value": matrix.entry(i, j)}
                                 for i, j in args.entry or ()]
    except ValueError as error:
        parser.error(str(error))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
