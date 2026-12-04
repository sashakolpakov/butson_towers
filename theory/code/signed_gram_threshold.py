"""Full-sign Gram thresholds and exact one- and two-entry repairs.

The gap proof covers every positive order divisible by four.
The equality-case repair is valid at every positive order divisible by four.
The strict 16*n energy cutoff is proved at orders at least 64.
No condition that a search reaches this threshold is asserted.
"""

from __future__ import annotations

import argparse
from functools import reduce
import json
from math import gcd
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def validate(rows):
    n = len(rows)
    require(n >= 4 and n % 4 == 0, "order must be a positive multiple of four")
    require(all(isinstance(row, int) and 0 <= row < 1 << n for row in rows),
            "expected square sign matrix encoded by binary row masks")


def transpose(rows):
    n = len(rows)
    return tuple(sum(((row >> j) & 1) << i for i, row in enumerate(rows))
                 for j in range(n))


def defect(rows):
    validate(rows)
    n = len(rows)
    return tuple(tuple(0 if i == j else n-2*(x ^ y).bit_count()
                       for j, y in enumerate(rows)) for i, x in enumerate(rows))


def energy(rows):
    return sum(x*x for row in defect(rows) for x in row)


def both_grams(rows):
    require(energy(rows) == energy(transpose(rows)) == 0,
            "final exact Hadamard Gram identities failed")


def support_bound_control(rows):
    """Check the proof's modulus inequality using integer arithmetic only."""
    d, dt = defect(rows), defect(transpose(rows))
    f = sum(x*x for row in d for x in row)
    require(f == sum(x*x for row in dt for x in row), "Gram energies differ")
    if f == 0:
        return {"energy": 0, "modulus": None, "inequality_verified": True}
    q = reduce(gcd, (abs(x) for matrix in (d, dt) for row in matrix for x in row))
    require(q > 0, "nonzero defect has no modulus")
    # n < sqrt(F)+F/q^2, with no irrational comparison.
    left = q*q*len(rows)-f
    require(left <= 0 or left*left < q**4*f,
            "support-commutation bound failed")
    return {"energy": f, "modulus": q, "inequality_verified": True}


def repair_two_entries(rows):
    """Repair the two minority lines using their correlations with retained lines."""
    n = len(rows)
    for transposed, lines in ((False, rows), (True, transpose(rows))):
        classes = [[i for i, row in enumerate(lines) if row.bit_count() % 2 == p]
                   for p in (0, 1)]
        minority = next((group for group in classes if len(group) == 2), None)
        if minority is None:
            continue
        retained = [row for i, row in enumerate(lines) if i not in minority]
        changed = []
        out = list(lines)
        for i in minority:
            row = lines[i]
            possible = (1 << n) - 1
            for other in retained:
                dot = n - 2 * (row ^ other).bit_count()
                require(abs(dot) == 2, "incorrect cross-class dot product")
                different = row ^ other
                # Flipping a matching sign subtracts two from the dot product.
                possible &= ~different if dot == 2 else different
            require(possible.bit_count() == 1, "two-entry repair is not unique")
            j = possible.bit_length() - 1
            out[i] ^= possible
            changed.append((j, i) if transposed else (i, j))
        out = transpose(out) if transposed else tuple(out)
        both_grams(out)
        return out, tuple(sorted(changed))
    raise ValueError("two-entry boundary has no two-label parity class")


def repair_threshold(rows):
    rows = tuple(rows)
    f = energy(rows)
    n = len(rows)
    threshold = 8*(n-1)
    if f == 0:
        both_grams(rows)
        return {"status": "hadamard_verified", "order": n, "initial_energy": 0,
                "rows": rows, "changed_entry": None, "changed_entries": (),
                "both_grams_verified": True}
    if n >= 64 and f == 16 * (n-2):
        out, changes = repair_two_entries(rows)
        return {"status": "hadamard_verified", "order": n, "initial_energy": f,
                "rows": out, "changed_entry": None, "changed_entries": changes,
                "both_grams_verified": True}
    if f != threshold:
        return {"status": "outside_certified_threshold", "order": n,
                "energy": f, "threshold": 16*n - 1 if n >= 64 else threshold,
                "unrestricted_gap_theorem_applies": True}
    classes = [[i for i, row in enumerate(rows) if row.bit_count() % 2 == parity]
               for parity in (0, 1)]
    require(sorted(map(len, classes)) == [1, n-1], "equality parity structure failed")
    center = next(group[0] for group in classes if len(group) == 1)
    retained = tuple(row for i, row in enumerate(rows) if i != center)
    require(all((retained[i] ^ retained[j]).bit_count()*2 == n
                for i in range(n-1) for j in range(i)), "retained rows not orthogonal")
    columns = tuple(sum(((row >> j) & 1) << i for i, row in enumerate(retained))
                    for j in range(n))
    candidate = 0
    for j in range(n):
        value = n*int(j == 0)-(n-1-2*(columns[j] ^ columns[0]).bit_count())
        require(value in (-1, 1), "rank-one residual did not give signs")
        if value == 1:
            candidate |= 1 << j
    full_mask = (1 << n)-1
    if (candidate ^ rows[center]).bit_count() == n-1:
        candidate ^= full_mask
    changed = candidate ^ rows[center]
    require(changed.bit_count() == 1, "repair is not a single entry")
    out = list(rows)
    out[center] = candidate
    out = tuple(out)
    both_grams(out)
    return {"status": "hadamard_verified", "order": n, "initial_energy": f,
            "rows": out, "changed_entry": (center, changed.bit_length()-1),
            "changed_entries": ((center, changed.bit_length()-1),),
            "both_grams_verified": True}


def run_replay():
    controls = []
    two_entry_controls = []
    for n in (4, 8, 16, 32, 64):
        # Sylvester signs are (-1)^<i,j>, with the dot product over F_2.
        # Build the small replay fixtures directly, without search-game imports.
        rows = tuple(sum(int((i & j).bit_count() % 2 == 0) << j
                         for j in range(n)) for i in range(n))
        # Change row/column signs so the control does not assume normalization.
        rows = tuple((row ^ ((1 << n)-1) if i % 3 == 0 else row) ^ 5
                     for i, row in enumerate(rows))
        for i, j in ((0, 0), (n//2, n-1), (n-1, 1)):
            changed = list(rows)
            changed[i] ^= 1 << j
            result = repair_threshold(changed)
            require(result["rows"] == rows, "one-entry input was not recovered")
            support = support_bound_control(changed)
            controls.append({"order": n, "changed_entry": [i, j],
                             "energy": support["energy"], "both_grams_verified": True})
        for changes in (((0, 0), (0, 1)), ((0, 0), (1, 0)), ((0, 0), (1, 1))):
            changed = list(rows)
            for i, j in changes:
                changed[i] ^= 1 << j
            support = support_bound_control(changed)
            result = repair_threshold(changed)
            if n < 64:
                require(result["status"] == "outside_certified_threshold",
                        "two-entry control incorrectly certified at small order")
            else:
                require(result["rows"] == rows and result["changed_entries"] == changes,
                        "two-entry input was not recovered")
                two_entry_controls.append({"order": n, "changed_entries": changes,
                                           "energy": support["energy"]})
    return {"scope": "Unrestricted sign-energy gap with exact one- and two-entry repair controls",
            "gap": "F=0 or F>=8*(n-1), for 4|n and n>=4",
            "controls": controls, "two_entry_controls": two_entry_controls,
            "large_order_cutoff": "F < 16*n for 4|n and n>=64",
            "all_controls_passed": True,
            "all_orders_sign_energy_gap_proved": True,
            "global_threshold_reachability_proved": False,
            "general_hadamard_existence_proved": False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = run_replay()
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
