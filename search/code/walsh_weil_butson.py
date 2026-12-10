"""Construct and verify index-eight prime-phase matrices from four layers of SL(2,p) gates."""

import argparse
import hashlib
import json
from itertools import product
from pathlib import Path

import numpy as np
from sympy import isprime

from search.code.prime_phase_gauss_sections import verify_expanded

DATA = Path(__file__).resolve().parents[1] / "data" / "walsh-weil-butson.json"
BITS = tuple(product(range(2), repeat=3))


def certificates():
    return json.loads(DATA.read_text())["records"]


def exponent_matrix(record):
    """Expand the certified gates in lexicographic bit order, then field order."""
    p = record["prime"]
    if not isprime(p) or p == 2:
        raise ValueError("expected an odd prime")
    gates = np.asarray(record["stages"])
    if gates.shape != (4, 8, 2, 2) or not np.issubdtype(gates.dtype, np.integer):
        raise ValueError("expected four layers of eight integral 2-by-2 matrices")
    if np.any((gates < 0) | (gates >= p)):
        raise ValueError("gate entries must be field representatives")
    determinant = gates[:, :, 0, 0]*gates[:, :, 1, 1] - gates[:, :, 0, 1]*gates[:, :, 1, 0]
    if np.any(determinant % p != 1):
        raise ValueError("a gate has determinant different from one")
    left, middle_left, middle_right, right = gates
    squares = {x*x % p for x in range(1, p)}
    y = np.arange(p, dtype=np.int64)
    x = y[:, None]
    exponents = np.empty((8*p, 8*p), dtype=np.int64)
    for i, (a, b, c) in enumerate(BITS):
        for j, (r, s, t) in enumerate(BITS):
            # The intermediate labels keep the output bits already chosen and the remaining input bits.
            g = left[i] @ middle_left[4*a+2*b+t] % p
            g = g @ middle_right[4*a+2*s+t] % p
            g = g @ right[j] % p
            (alpha, beta), (_, delta) = g.tolist()
            if beta == 0 or (beta in squares) != ((a*r+b*s+c*t) % 2 == 0):
                raise ValueError(f"Walsh and Gauss signs fail at outer block {(i, j)}")
            poly = delta*x*x - 2*x*y + alpha*y*y
            exponents[i*p:(i+1)*p, j*p:(j+1)*p] = poly*pow(2*beta, -1, p) % p
    return exponents


def verify_record(record):
    exponents = exponent_matrix(record)
    if hashlib.sha256(exponents.astype("uint8").tobytes()).hexdigest() != record["exponents_sha256"]:
        raise ValueError("exponent matrix differs from the certified byte array")
    pairs = verify_expanded(exponents, record["prime"])
    return exponents, pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prime", type=int, help="verify a single certified prime")
    parser.add_argument("--output", type=Path, help="write its dense exponent matrix as an .npy file")
    args = parser.parse_args()
    if args.output and args.prime is None:
        parser.error("--output requires --prime")
    records = [r for r in certificates() if args.prime in (None, r["prime"])]
    if not records:
        parser.error("no certificate for this prime")
    for record in records:
        p = record["prime"]
        exponents, pairs = verify_record(record)
        print(f"BH({8*p},{p}) verified: each residue occurs eight times in all {pairs:,} row pairs.")
        if args.output:
            np.save(args.output, exponents)


if __name__ == "__main__":
    main()
