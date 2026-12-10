"""Verify finite Paley-core sections and expand the corresponding BH(hp,p)."""
from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np
from sympy import isprime


CERTIFICATE = Path(__file__).resolve().parents[1] / 'data/prime-phase-gauss-sections.json'
ADDITIONAL_CERTIFICATE = CERTIFICATE.with_name('prime-phase-gauss-sections-additional.json')


def sections(path=CERTIFICATE):
    return json.loads(path.read_text())['sections']


def certify(section):
    p, h = section['p'], section['h']
    rows, columns = section['rows'], section['columns']
    if not isprime(p) or p == 2 or h <= 0 or len(rows) != h or len(columns) != h:
        raise ValueError('invalid field or section dimensions')
    if len(set(rows + columns)) != 2*h or any(x not in range(p) for x in rows + columns):
        raise ValueError('coordinates must be distinct field representatives')
    squares = {i*i % p for i in range(1, p)}
    signs = np.array([[1 if (a-b) % p in squares else -1 for b in columns] for a in rows])
    if not np.array_equal(signs @ signs.T, h*np.eye(h, dtype=int)):
        raise ValueError('the Paley core section fails the sign Gram identity')


def inverse_denominators(section):
    p = section['p']
    return np.array([[pow(a-b, -1, p) for b in section['columns']]
                     for a in section['rows']], dtype=np.int64)


def exponent_matrix(section):
    """Expand row (i,x), column (j,y), with the field coordinate varying fastest."""
    certify(section)
    p = section['p']
    inverse = inverse_denominators(section)
    points = np.arange(p, dtype=np.int64)
    square = (points[:, None] - points[None, :])**2 % p
    n = p * section['h']
    return ((inverse[:, None, :, None] * square[None, :, None, :]) % p).reshape(n, n)


def verify_expanded(exponents, p):
    """Count all p differences in each pair of rows, independently of the section identity."""
    n, width = exponents.shape
    if n != width or n % p:
        raise ValueError('expected a square matrix of order divisible by p')
    for i, row in enumerate(exponents[1:], 1):
        # Batching rows keeps the histogram independent of symmetry and memory linear in n.
        for start in range(0, i, 32):
            previous = exponents[start:min(i, start+32)]
            differences = (row - previous) % p
            offsets = p * np.arange(len(previous))[:, None]
            counts = np.bincount((differences+offsets).ravel(), minlength=p*len(previous))
            if np.any(counts != n//p):
                raise ValueError(f'unequal difference counts at row {i} and earlier rows {start}..{start+len(previous)-1}')
    return n*(n-1)//2


def verify_representative_differences(section):
    """Count phase differences for each row-type pair up to translation and scaling."""
    certify(section)
    p, h = section['p'], section['h']
    inverse = inverse_denominators(section)
    points = np.arange(p, dtype=np.int64)
    squares = (points**2 % p, (points-1)**2 % p)
    checked = 0
    for i, coefficients in enumerate(inverse):
        first = coefficients[:, None] * squares[0] % p
        for j in range(i+1):
            # A common translation sends the first row coordinate to zero.
            # At nonzero displacement t, replacing y by t*y scales every
            # difference by t**2, a permutation of the field.
            displacements = (1,) if i == j else (0, 1)
            for displacement in displacements:
                second = inverse[j, :, None] * squares[displacement] % p
                differences = (first - second) % p
                counts = np.bincount(differences.ravel(), minlength=p)
                if np.any(counts != h):
                    raise ValueError(f'unequal difference counts for row types {i}, {j} '
                                     f'at displacement {displacement}')
                checked += 1
    return checked


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--expanded', type=int, metavar='ORDER', help='also count every difference in every pair of expanded rows at this order')
    group.add_argument('--additional', action='store_true',
                       help='check all row-pair representatives for the additional prime-field sections')
    args = parser.parse_args()
    if args.additional:
        records = sections(ADDITIONAL_CERTIFICATE)
        checked = sum(verify_representative_differences(record) for record in records)
        print(f'{len(records)} additional sections, counts by multiplier '
              f'{dict(Counter(r["h"] for r in records))}')
        print(f'{checked} representative row-pair histograms have the required multiplicities')
        return
    records = sections()
    for record in records:
        certify(record)
    print(f'{len(records)} exact sections, counts by multiplier {dict(Counter(r["h"] for r in records))}')
    if args.expanded is not None:
        matches = [r for r in records if r['p']*r['h'] == args.expanded]
        if not matches:
            parser.error('no certificate for that order')
        for record in matches:
            count = verify_expanded(exponent_matrix(record), record['p'])
            print(f'BH({args.expanded},{record["p"]}): all {count} unordered row pairs have each residue exactly {record["h"]} times')


if __name__ == '__main__':
    main()
