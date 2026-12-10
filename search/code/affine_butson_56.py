"""Construct and verify the seven-phase Hadamard matrix on AGL(1,8)."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from pathlib import Path


RECORD = Path(__file__).resolve().parents[1] / "data" / "affine-butson-56.json"
GROUP = tuple(product(range(1, 8), range(8)))
# Successive powers of X in F2[X]/(X^3+X+1), in polynomial bit order.
POWERS = (1, 2, 4, 3, 6, 7, 5)
LOG = {x: i for i, x in enumerate(POWERS)}


def mul(x, y):
    if x == 0 or y == 0:
        return 0
    return POWERS[(LOG[x] + LOG[y]) % 7]


def compose(g, h):
    a, b = g
    c, d = h
    return mul(a, c), b ^ mul(a, d)


def position(g):
    a, b = g
    return 8 * (a - 1) + b


def exponent_matrix(word):
    return tuple(bytes(word[position(compose(g, h))] for h in GROUP) for g in GROUP)


def verify_pair_counts(matrix):
    expected = Counter({r: 8 for r in range(7)})
    count = 0
    for left, right in combinations(matrix, 2):
        if Counter((x - y) % 7 for x, y in zip(left, right)) != expected:
            raise ValueError(f"Nonuniform pair differences at pair {count}")
        count += 1
    return count


def triple_statistic_count(matrix, shift):
    """Count anchored ordered row triples having the statistic 68."""
    profiles = [
        tuple((x - y) % 7 for x, y in zip(row, matrix[0]))
        for row in matrix[1:]
    ]
    total = 0
    for second, third in permutations(profiles, 2):
        counts = [[0] * 7 for _ in range(7)]
        for a, b in zip(second, third):
            counts[a][b] += 1
        statistic = sum(
            counts[a][b] ** 2 * counts[(a + shift) % 7][b]
            for a in range(7)
            for b in range(7)
        )
        total += statistic == 68
    return total


def verify(record):
    if (record["field"], record["group"], record["phase_order"], record["index"]) != (
        "F2[X]/(X^3+X+1)", "AGL(1,8)", 7, 8
    ):
        raise ValueError("Unexpected field, group or matrix parameters")
    rows = record["exponents_by_a"]
    if len(rows) != 7 or any(len(row) != 8 for row in rows):
        raise ValueError("The function must have one row of eight entries per multiplier")
    if any(type(x) is not int or not 0 <= x < 7 for row in rows for x in row):
        raise ValueError("The function must take values in F7")
    word = bytes(x for row in rows for x in row)
    matrix = exponent_matrix(word)
    digest = sha256(b"".join(matrix)).hexdigest()
    if digest != record["exponent_matrix_sha256"]:
        raise ValueError("Exponent matrix digest mismatch")
    if (triple_statistic_count(matrix, 1), triple_statistic_count(matrix, -1)) != (4, 0):
        raise ValueError("Conjugate inequivalence invariant mismatch")
    return word, verify_pair_counts(matrix), verify_pair_counts(zip(*matrix))


def family_words(a0, frobenius_scale, conjugation_scale):
    """Assign the exponents on one Frobenius orbit of multiplicative fibres."""
    orbits = []
    visited = set()
    for b0 in range(8):
        if (a0, b0) in visited:
            continue
        coefficients = {}
        a, b = a0, b0
        scale = 1
        fixed_zero = (a, b) == (1, 0)
        for _ in range(3):
            for site, weight in (
                ((a, b), scale),
                ((a, b ^ 1 ^ a), scale * conjugation_scale % 7),
            ):
                if site in coefficients and coefficients[site] != weight:
                    fixed_zero = True
                coefficients[site] = weight
            a, b = mul(a, a), mul(b, b)
            scale = scale * frobenius_scale % 7
        visited.update(coefficients)
        if not fixed_zero:
            orbits.append(tuple((position(g), c) for g, c in coefficients.items()))

    sites = sorted(position(g) for g in visited)
    # An order-two translation gives symmetric counts for opposite residues.
    # Squaring representatives 1, 2 and 3 yields every nonzero translation.
    shifts = [[i // 8 * 8 + ((i % 8) ^ shift) for i in sites] for shift in (1, 2, 3)]
    for values in product(range(7), repeat=len(orbits)):
        word = bytearray(56)
        for value, orbit in zip(values, orbits):
            for i, c in orbit:
                word[i] = value * c % 7
        signature = []
        for shifted in shifts:
            counts = [0] * 7
            for i, j in zip(sites, shifted):
                counts[(word[i] - word[j]) % 7] += 1
            signature.extend(counts[:4])
        if max(signature) <= 8:
            yield tuple(signature), bytes(word)


def search_chart(frobenius_scale, conjugation_scale):
    """Use translation histograms to join the three independent fibres."""
    def family(a):
        return family_words(a, frobenius_scale, conjugation_scale)

    by_signature = defaultdict(list)
    for signature, word in family(3):
        by_signature[signature].append(word)
    second = list(family(2))
    permutations = [
        [position(compose(g, h)) for h in GROUP] for g in GROUP if g[0] != 1
    ]
    matched = 0
    solutions = []
    for first_signature, first_word in family(1):
        for second_signature, second_word in second:
            residual = tuple(8 - a - b for a, b in zip(first_signature, second_signature))
            for third_word in by_signature.get(residual, ()):
                matched += 1
                word = bytes(a + b + c for a, b, c in zip(first_word, second_word, third_word))
                for permutation in permutations:
                    counts = [0] * 7
                    for i, j in enumerate(permutation):
                        counts[(word[i] - word[j]) % 7] += 1
                    if counts != [8] * 7:
                        break
                else:
                    solutions.append(word)
    return matched, solutions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--search", action="store_true", help="replay all six symmetry choices")
    args = parser.parse_args()
    record = json.loads(RECORD.read_text())
    word, rows, columns = verify(record)
    print(f"BH(56,7) verified on {rows} row pairs and {columns} column pairs")
    if args.search:
        translated = bytes(word[position(compose((1, 1), g))] for g in GROUP)
        expected = {
            bytes(scale * x % 7 for x in f)
            for f in (word, translated)
            for scale in range(1, 7)
        }
        if len(expected) != 12:
            raise ValueError("Expected twelve distinct functions")
        for u, v in product((1, 2, 4), (1, 6)):
            matched, solutions = search_chart(u, v)
            print(f"u={u} v={v} translation matches={matched} normalized functions={len(solutions)}")
            if set(solutions) != (expected if (u, v) == (4, 1) else set()):
                raise ValueError("Unexpected solutions in this symmetry class")


if __name__ == "__main__":
    main()
