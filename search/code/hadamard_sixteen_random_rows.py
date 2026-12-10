"""Exact moment bounds for iid sign rectangles with sixteen fixed columns."""
import argparse
from fractions import Fraction
from math import factorial

if __package__:
    from .hadamard_sixteen_row_overlaps import verify_inventory
    from .hadamard_twelve_random_rows import bounds_from_ordered_pairs
else:
    from hadamard_sixteen_row_overlaps import verify_inventory
    from hadamard_twelve_random_rows import bounds_from_ordered_pairs


def report(sample_sizes):
    bases, pairs = verify_inventory()
    # Independent first-moment check from signed-coordinate orbit sizes.
    # The C++20 replay recomputes these on McKay's five Hall representatives.
    group = 2**16 * factorial(16)
    stabilizers = (10321920, 294912, 49152, 86016, 86016)
    if any(group % s for s in stabilizers) or sum(group // s for s in stabilizers) != bases:
        raise ArithmeticError("orbit and overlap counts disagree")
    cached = {}

    def bounds(m):
        if m not in cached:
            cached[m] = bounds_from_ordered_pairs(m, 32768, bases, pairs)
        return cached[m]

    # Each tuple records integer bounds in billionths, tested before rounding.
    intervals = {4000: (56218143, 58143350), 4025: (61561770, 63867265)}
    for m, (left, right) in intervals.items():
        _, lower, upper = bounds(m)
        if not left < 10**9 * lower <= 10**9 * upper < right:
            raise ArithmeticError(f"probability check failed at {m} rows")
    if not bounds(4616)[0] < Fraction(1, 2) < bounds(4617)[0]:
        raise ArithmeticError("the first-moment boundary changed")
    if not bounds(4840)[1] < Fraction(1, 2) < bounds(4841)[1]:
        raise ArithmeticError("the integer second-moment boundary changed")
    print("The first and second moments put the iid median between 4617 and 4841.")
    print("The independent thinning replay raises the lower endpoint to 4682.")
    print("rows    expected bases      lower bound      upper bound")
    for m in sample_sizes or (4000, 4025, 4616, 4617, 4840, 4841):
        mean, lower, upper = bounds(m)
        print(f"{m:4d}    {float(mean):14.9f}   {float(lower):14.9f}   {float(upper):14.9f}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rows", type=int, nargs="*", help="sample sizes to report")
    report(parser.parse_args().rows)
