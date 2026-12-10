"""Replay the finite examples in Butson Hadamard matrices of order 8q from finite fields."""
from argparse import ArgumentParser
from functools import partial
import json
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE if (HERE / "search").is_dir() else HERE.parent
sys.path.insert(0, str(ROOT))

from search.code.affine_butson_56 import RECORD, verify
from search.code.verify_paley_twelve_prime_powers import character_of_difference, check_modulus


# (field size, fourth row, signs at the first column, four column labels).
# The other three rows are infinity, 0 and 1. Labels encode coefficients
# constant first in base p. The polynomials are listed in the same order.
CHARTS = (
    (9,  2, (-1,  1, -1), (4,  7,  5,  8)),
    (11, 3, ( 1, -1,  1), (2, 10,  7,  8)),
    (13, 2, ( 1, -1,  1), (3, 12,  4, 10)),
    (17, 2, (-1,  1,  1), (3, 10,  7, 12)),
    (19, 2, ( 1,  1, -1), (3, 13, 10, 12)),
    (23, 2, (-1, -1, -1), (3,  4, 12, 16)),
    (25, 2, ( 1,  1,  1), (3,  4,  9, 12)),
    (27, 2, ( 1,  1,  1), (3,  4, 10, 14)),
    (29, 2, (-1, -1,  1), (3, 11, 10, 14)),
    (31, 2, ( 1, -1, -1), (3,  6, 13, 23)),
)
EXTENSIONS = {9: (3, [1, 0, 1]), 25: (5, [3, 0, 1]), 27: (3, [1, 2, 0, 1])}


def finite_range():
    sizes = set()
    for p in range(3, 35, 2):
        if any(p % k == 0 for k in range(2, isqrt(p) + 1)):
            continue
        q = p
        while q < 35:
            if q >= 9:
                sizes.add(q)
            q *= p
    return sorted(sizes)


def prime_character(a, b, prime):
    value = pow(a - b, (prime - 1) // 2, prime)
    return -1 if value == prime - 1 else value


def four_square_chart(q, character):
    """Choose four square columns and two rows giving the same unordered split."""
    squares = [x for x in range(1, q) if character(x, 0) == 1]
    columns = squares[:4]
    if len(columns) != 4:
        raise ValueError(f"fewer than four nonzero squares at {q}")
    rows_for_split = {}
    for row in range(1, q):
        if row in columns:
            continue
        signs = tuple(character(row, x) for x in columns)
        if sum(signs) != 0:
            continue
        # The two balanced sign rows define the same split up to negation.
        split = tuple(s * signs[0] for s in signs)
        rows_for_split.setdefault(split, []).append(row)
    for split, rows in rows_for_split.items():
        if len(rows) >= 2:
            finite_rows = (0, rows[0], rows[1])
            ordered = tuple(x for sign in (1, -1) for x, s in zip(columns, split) if s == sign)
            row_signs = tuple(character(r, ordered[0]) for r in finite_rows)
            return finite_rows, row_signs, ordered
    raise ValueError(f"no two balanced rows give the same split at {q}")


def verify_chart(q, character, finite_rows, signs, columns):
    labels = finite_rows + columns
    if len(set(labels)) != 7 or any(x not in range(q) for x in labels):
        raise ValueError(f"coincident or invalid projective points at {q}")
    e, f, g = signs
    for j, column in enumerate(columns):
        values = tuple(character(row, column) for row in finite_rows)
        expected = (e, f, g) if j < 2 else (e, -f, -g)
        if values != expected:
            raise ValueError(f"wrong signs at q={q}, column={column}")


def expanded_rows(q, finite_rows, signs, columns):
    from search.code.extension_phase_gauss_sections import PolynomialField
    from search.code.walsh_weil_extension import check_row_differences, compile_chart, exponent_matrix

    p, modulus = EXTENSIONS.get(q, (q, [0, 1]))
    field = PolynomialField(p, modulus)
    gauge = sum(1 << j for j, sign in enumerate(signs) if sign == -1)
    gates = compile_chart(field, finite_rows, columns, gauge)
    matrix = exponent_matrix(field, gates)
    return check_row_differences(field, matrix)


def replay(expanded=False):
    if [row[0] for row in CHARTS] != finite_range():
        raise ValueError("missing or repeated field in the finite table")
    record = json.loads(RECORD.read_text())
    _, rows, columns = verify(record)
    print(f"BH(56,7): {rows} row and {columns} column pairs balanced; invariant counts 4 and 0.")
    for q, alpha, signs, columns in CHARTS:
        p, modulus = EXTENSIONS.get(q, (q, [0, 1]))
        if q != p ** (len(modulus) - 1):
            raise ValueError(f"field degree mismatch at {q}")
        if q == p:
            character = partial(prime_character, prime=p)
        else:
            check_modulus(p, modulus)
            character = partial(character_of_difference, prime=p, modulus=modulus)
        examples = (
            ("tabulated", ((0, 1, alpha), signs, columns)),
            ("four squares", four_square_chart(q, character)),
        )
        for method, chart in examples:
            verify_chart(q, character, *chart)
            if expanded:
                pairs = expanded_rows(q, *chart)
                print(f"q={q}, {method}: each of the {pairs:,} row pairs has every field difference eight times.")
    print("Checked the tabulated and four-square sign tables at every odd prime power from 9 through 34.")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--expanded", action="store_true",
                        help="use NumPy and SymPy to form both arrays at each of the ten field sizes and test all row pairs")
    replay(parser.parse_args().expanded)
