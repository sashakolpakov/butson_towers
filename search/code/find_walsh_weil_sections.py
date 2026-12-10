"""Find four compatible projective-line charts for a three-bit Walsh section."""

import argparse
from dataclasses import dataclass
from itertools import combinations, product

from sympy import isprime

from search.code.prime_phase_gauss_sections import verify_expanded
from search.code.walsh_weil_butson import BITS, certificates, exponent_matrix, verify_record


INFINITY = -1


def representative(point):
    return (1, 0) if point == INFINITY else (point, 1)


def determinant(u, v):
    return u[0]*v[1] - u[1]*v[0]


def pair_orders(points):
    """Keep the two pairs in order and try both orders within each pair."""
    first, second = points[:2], points[2:]
    for ordered_first in (first, first[::-1]):
        for ordered_second in (second, second[::-1]):
            yield ordered_first + ordered_second


@dataclass(frozen=True)
class Chart:
    rows: tuple
    columns: tuple
    row_signs: tuple
    column_signs: tuple


def chart_catalogue(p, squares):
    """Store the first chart for each of the sixteen possible orientation signatures."""
    def character(a, b):
        value = determinant(representative(a), representative(b)) % p
        return 0 if value == 0 else (1 if value in squares else -1)

    catalogue = {}
    for fourth in range(2, p):
        rows = (INFINITY, 0, 1, fourth)
        groups = {}
        for column in range(2, p):
            if column != fourth:
                signature = tuple(character(r, column) for r in rows[1:])
                groups.setdefault(signature, []).append(column)

        # Two columns with signature (e,f,g) and two with (e,-f,-g)
        # give the two-by-two Walsh signs, each repeated on a two-by-two block.
        for (e, f, g), group in groups.items():
            opposite = groups.get((e, -f, -g), ())
            for first_pair in combinations(group, 2):
                for second_pair in combinations(opposite, 2):
                    for rr in pair_orders(rows):
                        for cc in pair_orders(first_pair + second_pair):
                            cs = tuple(character(rr[0], c) for c in cc)
                            rs = tuple(character(r, cc[0])*cs[0] for r in rr)
                            signature = tuple(
                                character(points[k], points[k+1])*signs[k]*signs[k+1]
                                for points, signs in ((rr, rs), (cc, cs))
                                for k in (0, 2)
                            )
                            if signature not in catalogue:
                                catalogue[signature] = Chart(rr, cc, rs, cs)
                            if len(catalogue) == 16:
                                return catalogue
    return catalogue


def compatible_charts(catalogue):
    """The four charts must use the same row and column orientations on shared bits."""
    for orientations in product((1, -1), repeat=8):
        row, column = orientations[:4], orientations[4:]
        chosen = {}
        for a, t in product(range(2), repeat=2):
            signature = (
                (-1)**t*row[2*a], (-1)**t*row[2*a+1],
                (-1)**a*column[t], (-1)**a*column[2+t],
            )
            if signature not in catalogue:
                break
            chosen[a, t] = catalogue[signature]
        if len(chosen) == 4:
            return row, column, chosen
    return None


def compile_stages(p, squares, row, column, chosen):
    """Turn the four charts into the SL(2,p) gates used by the dense verifier."""
    nonsquare = next(x for x in range(2, p) if x not in squares)

    def scale(sign):
        return 1 if sign == 1 else nonsquare

    def oriented_pair(points, signs, target):
        # Line rescalings first realize the characters, then a square
        # rescaling of the second vector fixes the determinant exactly.
        vectors = [tuple(scale(s)*c % p for c in representative(point))
                   for point, s in zip(points, signs)]
        adjustment = target*pow(determinant(*vectors), -1, p) % p
        if adjustment not in squares:
            raise ValueError('chart orientations give incompatible determinants')
        return vectors[0], tuple(adjustment*x % p for x in vectors[1])

    left, middle_left, middle_right, right = {}, {}, {}, {}
    for (a, t), chart in chosen.items():
        for b in range(2):
            k = scale(row[2*a+b])
            ki = pow(k, -1, p)
            j = 2*b
            signs = (chart.row_signs[j], (-1)**t*chart.row_signs[j+1])
            (x, y), (z, w) = oriented_pair(chart.rows[j:j+2], signs, k)
            # Relative to diag(1,k), a vector (x,y) represents the
            # covector (-y,x) under the determinant pairing.
            middle_left[a,b,t] = [[-y % p, x], [-w*ki % p, z*ki % p]]
            left[a,b,0] = [[1, 0], [0, 1]]
            left[a,b,1] = [[0, k], [-ki % p, 0]]

        for s in range(2):
            k = scale(column[2*s+t])
            ki = pow(k, -1, p)
            j = 2*s
            signs = (chart.column_signs[j], (-1)**a*chart.column_signs[j+1])
            (x, y), (z, w) = oriented_pair(chart.columns[j:j+2], signs, k)
            middle_right[a,s,t] = [[x, z*ki % p], [y, w*ki % p]]
            right[0,s,t] = [[0, 1], [p-1, 0]]
            right[1,s,t] = [[ki, 0], [0, k]]
    return [[stage[bits] for bits in BITS] for stage in (left, middle_left, middle_right, right)]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--prime', type=int, required=True, help='odd prime defining the field')
    args = parser.parse_args()
    p = args.prime
    if p == 2 or not isprime(p):
        parser.error('--prime must be an odd prime')
    squares = {x*x % p for x in range(1, p)}
    catalogue = chart_catalogue(p, squares)
    choice = compatible_charts(catalogue)
    if choice is None:
        print(f'p={p}: no compatible charts in this search ({len(catalogue)} orientation signatures)')
        return

    stages = compile_stages(p, squares, *choice)
    record = {'prime': p, 'stages': stages}
    saved = next((entry for entry in certificates() if entry['prime'] == p), None)
    if saved is None:
        pairs = verify_expanded(exponent_matrix(record), p)
    else:
        if stages != saved['stages']:
            raise ValueError('the deterministic search produced different gates from the certificate')
        record['exponents_sha256'] = saved['exponents_sha256']
        _, pairs = verify_record(record)
        print('All four gate layers and the dense exponent digest match the saved certificate.')
    print(f'BH({8*p},{p}): verified all {pairs:,} row pairs '
          f'using {len(catalogue)} available orientation signatures.')


if __name__ == '__main__':
    main()
