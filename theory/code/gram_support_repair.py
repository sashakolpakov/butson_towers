"""Repair a sign matrix at the Gram support-product threshold, or replay sharp controls."""

import argparse
import json
from pathlib import Path

from .signed_gram_threshold import both_grams, defect, require, transpose


def _flip_indices(gram, support, signs):
    """Recover one null sign vector from the first column of its integer projector."""
    n = len(gram)
    base = support[0]
    selected = []
    for i, sign in zip(support, signs):
        square_entry = sum(gram[i][j] * gram[base][j] for j in support)
        numerator = len(support) * square_entry - n * n * sign * signs[0]
        require(abs(numerator) == n * n, "null projector did not give a sign")
        if numerator * sign < 0:
            selected.append(i)
    require(2 * len(selected) == len(support), "null sign partition is unbalanced")
    return selected


def _opposite_pairs(indices, signs):
    positive = [i for i in indices if signs >> i & 1]
    negative = [i for i in indices if not signs >> i & 1]
    return list(zip(positive, negative, strict=True))


def repair_support(rows):
    """Test a multiple-of-four order. In each full row mask, bit j encodes +1.

    For a normalized fixed-margin matrix, recorded switches use zero-based
    indices of the full matrix, including its border.
    """
    rows = tuple(rows)
    row_gram = defect(rows)
    n = len(rows)
    columns = transpose(rows)
    col_gram = defect(columns)
    R = [i for i, line in enumerate(row_gram) if any(line)]
    C = [j for j, line in enumerate(col_gram) if any(line)]
    product = len(R) * len(C)
    full = (1 << n) - 1
    fixed = (rows[0] == columns[0] == full and
             all(v.bit_count() == n // 2 for v in rows[1:] + columns[1:]))
    report = dict(order=n, defective_rows=R, defective_columns=C, support_product=product,
                  threshold=2*n, normalized_fixed_margins=fixed)
    if product > 2*n:
        return dict(report, status="outside_certified_threshold")
    if not R or not C:
        both_grams(rows)
        return dict(report, status="already_hadamard", rows_hex=[hex(x) for x in rows],
                    both_grams_verified=True)
    require(product == 2*n, "nonzero Gram error below the support threshold")

    # Factor the affected sign block as a_i b_j using its first column and row.
    a_mask = columns[C[0]]
    b_mask = rows[R[0]] if a_mask >> R[0] & 1 else rows[R[0]] ^ full
    a = [2 * ((a_mask >> i) & 1) - 1 for i in R]
    b = [2 * ((b_mask >> j) & 1) - 1 for j in C]
    flip_rows = _flip_indices(row_gram, R, a)
    flip_cols = _flip_indices(col_gram, C, b)
    output = list(rows)
    switches = []
    if fixed:
        col_pairs = _opposite_pairs(flip_cols, b_mask)
        for i, j in _opposite_pairs(flip_rows, a_mask):
            for x, y in col_pairs:
                pair = (1 << x) | (1 << y)
                first, second = output[i] & pair, output[j] & pair
                require(first.bit_count() == 1 and (first ^ second) == pair,
                        "the proposed tile is not an alternating switch")
                output[i] ^= pair
                output[j] ^= pair
                switches.append([i, j, x, y])
        require(8 * len(switches) == n, "wrong number of switches at equality")
    else:
        col_mask = sum(1 << j for j in flip_cols)
        for i in flip_rows:
            output[i] ^= col_mask
    both_grams(output)
    return dict(report, status="rectangle_repaired", rectangle_rows=flip_rows,
                rectangle_columns=flip_cols, switches_full_zero_based=switches,
                rows_hex=[hex(x) for x in output], both_grams_verified=True)


def repair_endpoint(record):
    """Read a walk's bordered core or a full hexadecimal sign certificate."""
    if "final_core_rows_hex" in record:
        core = [int(x, 16) for x in record["final_core_rows_hex"]]
        n = len(core) + 1
        require(all(0 <= x < 1 << (n-1) for x in core), "invalid walk core mask")
        rows = [(1 << n) - 1] + [1 | (x << 1) for x in core]
    else:
        require("rows_hex" in record, "expected final_core_rows_hex or full rows_hex")
        rows = [int(x, 16) for x in record["rows_hex"]]
        n = len(rows)
    for key in ("order", "real_order", "target_order"):
        require(key not in record or record[key] == n, "declared order disagrees with rows")
    report = repair_support(rows)
    if "final_core_rows_hex" in record:
        require(report["normalized_fixed_margins"], "saved walk core has incorrect margins")
    return report


def walsh_control(ell):
    """Sharp example of order 2^(2 ell+1), dephased at two clean indices."""
    side = 1 << ell
    n = 2 * side * side
    row_labels = list(range(n))
    col_labels = list(range(n))
    row_labels[0], row_labels[side] = side, 0
    col_labels[0], col_labels[1] = 1, 0
    rows = []
    for i in row_labels:
        mask = 0
        for j, label in enumerate(col_labels):
            positive = (i & label).bit_count() % 2 == 0
            flipped = i < side and label % side == 0 and label < side * side
            if positive != flipped:
                mask |= 1 << j
        rows.append(mask)
    full = (1 << n) - 1
    rows = [x ^ (full ^ rows[0]) for x in rows]
    return tuple(x if x & 1 else x ^ full for x in rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--endpoint", type=Path, help="walk report or full rows_hex JSON")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.endpoint:
        result = repair_endpoint(json.loads(args.endpoint.read_text()))
    else:
        result = {"controls": [repair_support(walsh_control(i)) for i in (1, 2, 3)]}
    rendered = json.dumps(result, indent=2) + "\n"
    if args.output:
        with args.output.open("x") as handle:
            handle.write(rendered)
    else:
        print(rendered, end="")


if __name__ == "__main__":
    main()
