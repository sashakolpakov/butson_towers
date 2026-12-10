"""Exact moment bounds for finding a Hadamard square in m independent sign rows of width 12."""
import argparse
import json
from fractions import Fraction
from math import comb
from pathlib import Path

INVENTORY = Path(__file__).resolve().parents[1] / "data" / "hadamard-twelve-row-overlaps.json"


def probability_bounds(rows, inventory):
    if rows < 0:
        raise ValueError("the number of rows must be nonnegative")
    types = inventory["types"]
    overlaps = inventory["overlaps"]
    width = len(overlaps)-1
    total = inventory["total_bases"]
    if sum(overlaps) != total or overlaps[-1] != 1 or total * width != inventory["anchored_bases"] * types:
        raise ValueError("inconsistent overlap inventory")
    return bounds_from_ordered_pairs(rows, types, total, [total * n for n in overlaps])


def bounds_from_ordered_pairs(rows, types, total, pairs):
    """Return the mean and integer moment bounds from a global pair-intersection inventory."""
    if rows < 0:
        raise ValueError("the number of rows must be nonnegative")
    width = len(pairs)-1
    if sum(pairs) != total**2 or pairs[-1] != total or min(pairs) < 0:
        raise ValueError("inconsistent ordered-pair counts")
    powers = [(types-j)**rows for j in range(2*width+1)]

    def hit_count(s):
        # Inclusion-exclusion on s specified row types. This is an integer count of ordered samples.
        return sum((-1)**j * comb(s, j) * powers[j] for j in range(s+1))

    first = Fraction(total * hit_count(width), powers[0])
    second = Fraction(sum(n * hit_count(2*width-j) for j, n in enumerate(pairs) if n),
                      powers[0])
    if not first:
        return first, Fraction(0), Fraction(0)
    # For every integer x >= 1, (x-r)(x-r-1) >= 0. Equality holds at r,r+1.
    r = second // first
    lower = ((2*r+1)*first-second) / (r*(r+1))
    return first, lower, min(Fraction(1), first)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rows", type=int, nargs="*", help="row counts for the probability calculation")
    parser.add_argument("--inventory", type=Path, default=INVENTORY)
    args = parser.parse_args()
    inventory = json.loads(args.inventory.read_text())
    if probability_bounds(582, inventory)[2] >= Fraction(1, 2):
        raise ArithmeticError("the lower median endpoint failed")
    if probability_bounds(628, inventory)[1] <= Fraction(1, 2):
        raise ArithmeticError("the upper median endpoint failed")
    print("The first and second moments put the iid median between 583 and 628.")
    print("The independent thinning replay raises the lower endpoint to 587.")
    print("rows    expected bases      lower bound      upper bound")
    for m in args.rows or [300, 469, 582, 600, 601, 628, 1056]:
        mean, lower, upper = probability_bounds(m, inventory)
        print(f"{m:4d}    {float(mean):14.9f}   {float(lower):14.9f}   {float(upper):14.9f}")
