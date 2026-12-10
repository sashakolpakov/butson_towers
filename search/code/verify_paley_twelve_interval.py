"""Check the complete prime interval from 47 to 25,999 with Python integer arithmetic."""
import argparse
import csv
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
INTERVAL = DATA / "paley-twelve-primes-199-25999.csv"
SMALL = DATA / "prime-phase-gauss-sections.json"


def primes_through(limit):
    prime = bytearray([1]) * (limit+1)
    prime[:2] = bytes(2)
    for d in range(2, isqrt(limit)+1):
        if prime[d]:
            for n in range(d*d, limit+1, d):
                prime[n] = 0
    return [p for p in range(limit+1) if prime[p]]


def verify_section(p, rows, columns, width=12):
    if (len(rows) != width or len(columns) != width or len(set(rows+columns)) != 2*width
            or any(x < 0 or x >= p for x in rows+columns)):
        raise ValueError(f"Invalid or overlapping coordinates at {p}")
    # Euler's criterion computes each sign independently of the discovery algorithm.
    signs = []
    for a in rows:
        values = [pow((a-b) % p, (p-1)//2, p) for b in columns]
        if any(x not in (1, p-1) for x in values):
            raise ValueError(f"A character entry at {p} is undefined")
        signs.append([1 if x == 1 else -1 for x in values])
    for i, row in enumerate(signs):
        for j, other in enumerate(signs[:i]):
            if sum(x*y for x, y in zip(row, other)):
                raise ValueError(f"Nonorthogonal rows {j} and {i} at {p}")


def verify_interval(path=INTERVAL):
    small = json.loads(SMALL.read_text())["sections"]
    triples = [(r["p"], r["rows"], r["columns"]) for r in small if r["h"] == 12]
    primes = primes_through(25999)
    first = [p for p in primes if 47 <= p <= 197]
    if sorted(p for p, _, _ in triples) != first:
        raise ValueError("The first certificate must cover exactly the primes from 47 to 197")
    with path.open(newline="") as source:
        second = []
        for record in csv.reader(source):
            p, *points = map(int, record)
            triples.append((p, points[:12], points[12:]))
            second.append(p)
    if second != [p for p in primes if p >= 199]:
        raise ValueError("Missing, repeated, out-of-order or composite modulus in the interval certificate")
    for p, a, b in triples:
        verify_section(p, a, b)
    return len(first), len(second)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--interval", type=Path, default=INTERVAL)
    args = parser.parse_args()
    first, second = verify_interval(args.interval)
    print(f"Checked {first}+{second}={first+second} distinct prime moduli and "
          f"{66*(first+second)} orthogonality identities.")
    print(f"SHA-256 of interval file: {sha256(args.interval.read_bytes()).hexdigest()}")
