"""Verify Paley sections over proper odd prime powers using integer arithmetic."""
from argparse import ArgumentParser
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path
import subprocess


DATA = Path(__file__).resolve().parents[1] / "data/paley-twelve-proper-prime-powers.json"
CUTOFF = 22539
SMALL_FIELDS = {
    25: (5, [2, 0, 1]),
    27: (3, [1, 2, 0, 1]),
    49: (7, [1, 0, 1]),
}


def expected_fields():
    fields = {}
    for prime in range(3, isqrt(CUTOFF) + 1, 2):
        if any(prime % d == 0 for d in range(3, isqrt(prime) + 1, 2)):
            continue
        size = prime * prime
        while size <= CUTOFF:
            if size >= 81:
                fields[size] = prime
            size *= prime
    return fields


def digits(value, prime, degree):
    coefficients = []
    for _ in range(degree):
        value, coefficient = divmod(value, prime)
        coefficients.append(coefficient)
    if value:
        raise ValueError("field label exceeds the given degree")
    return coefficients


def remainder(polynomial, monic_divisor, prime):
    coefficients = polynomial.copy()
    degree = len(monic_divisor) - 1
    for k in reversed(range(degree, len(coefficients))):
        for j in range(degree):
            coefficients[k - degree + j] = (
                coefficients[k - degree + j] - coefficients[k] * monic_divisor[j]
            ) % prime
    return coefficients[:degree]


def check_modulus(prime, modulus):
    degree = len(modulus) - 1
    if degree < 2 or modulus[-1] != 1 or not modulus[0] or any(c not in range(prime) for c in modulus):
        raise ValueError("invalid monic field polynomial")
    # A reducible polynomial has a monic factor of degree at most half its degree.
    for d in range(1, degree // 2 + 1):
        for lower in product(range(prime), repeat=d):
            if lower[0] and not any(remainder(modulus, [*lower, 1], prime)):
                raise ValueError("reducible field polynomial")


def character_of_difference(a, b, prime, modulus):
    """Evaluate (a-b)^((q-1)/2) in F_p[X]/(modulus)."""
    if a == b:
        return 0
    degree = len(modulus) - 1

    def multiply(left, right):
        coefficients = [0] * (2 * degree - 1)
        for i, x in enumerate(left):
            for j, y in enumerate(right):
                coefficients[i + j] += x * y
        return remainder(coefficients, modulus, prime)

    left = digits(a, prime, degree)
    right = digits(b, prime, degree)
    power = [(x - y) % prime for x, y in zip(left, right)]
    result = [1] + [0] * (degree - 1)
    exponent = (prime**degree - 1) // 2
    while exponent:
        if exponent % 2:
            result = multiply(result, power)
        power = multiply(power, power)
        exponent //= 2
    if any(result[1:]) or result[0] not in (1, prime - 1):
        raise ValueError("Euler's criterion failed")
    return 1 if result[0] == 1 else -1


def verify_sections(filename):
    fields = expected_fields()
    data = json.loads(filename.read_text())
    records = data["sections"]
    if data["schema"] != "paley-twelve-proper-prime-powers-v1":
        raise ValueError("unknown certificate format")
    if len(records) != len(fields) or {r["q"]: r["p"] for r in records} != fields:
        raise ValueError("the list of proper odd prime powers is incomplete")
    for record in records:
        size, prime, modulus = record["q"], record["p"], record["modulus"]
        if prime ** (len(modulus) - 1) != size:
            raise ValueError(f"wrong field degree at {size}")
        check_modulus(prime, modulus)
        rows, columns = record["rows"], record["columns"]
        if (len(rows) != 12 or len(columns) != 12 or len(set(rows + columns)) != 24
                or any(x not in range(size) for x in rows + columns)):
            raise ValueError(f"invalid section coordinates at {size}")
        signs = [[character_of_difference(a, b, prime, modulus) for b in columns] for a in rows]
        if any(sum(x * y for x, y in zip(s, t)) for s, t in combinations(signs, 2)):
            raise ValueError(f"nonorthogonal rows at {size}")
    print(f"Verified {len(records)} proper odd prime powers, their defining polynomials, and {66 * len(records)} row pairs.")


def verify_exclusions(matcher):
    for size, (prime, modulus) in SMALL_FIELDS.items():
        check_modulus(prime, modulus)
        table = "\n".join(" ".join(str(character_of_difference(a, b, prime, modulus))
                                 for b in range(size)) for a in range(size))
        result = subprocess.run([matcher, "--sign-table", str(size)], input=table, text=True,
                                check=True, capture_output=True)
        if not result.stdout.startswith(f"{size} empty nodes "):
            raise ValueError(f"negative replay failed at {size}: {result.stdout}")
        print(result.stdout.strip())


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--matcher", type=Path, help="also run the compiled paley_order_twelve on F25, F27, and F49")
    args = parser.parse_args()
    verify_sections(args.data)
    if args.matcher:
        verify_exclusions(args.matcher.resolve())
