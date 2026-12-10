"""Replay Gauss sections over extension fields and certify every row-difference multiplicity."""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from sympy import Poly, Symbol, isprime

from search.code.prime_phase_gauss_sections import verify_expanded


DATA = Path(__file__).resolve().parents[1] / 'data/extension-phase-gauss-sections.json'


class PolynomialField:
    """F_p[X]/(f); the base-p digits of an integer are coefficients, constant first."""

    def __init__(self, p, modulus):
        x = Symbol('X')
        e = len(modulus)-1
        if not isprime(p) or p == 2 or not e or modulus[-1] != 1 or any(not 0 <= c < p for c in modulus):
            raise ValueError('invalid prime or field polynomial')
        if not Poly.from_list(modulus[::-1], x, modulus=p).is_irreducible:
            raise ValueError('reducible field polynomial')
        self.p, self.q = p, p**e
        powers = p**np.arange(e)
        digits = (np.arange(self.q)[:, None]//powers) % p
        self.difference = ((digits[:, None]-digits[None, :]) % p) @ powers
        # Multiply by Horner evaluation. Each multiply-by-X uses X^e = -sum f_j X^j.
        result = np.zeros((self.q, self.q), dtype=np.int32)
        shifted = np.zeros_like(digits)
        shifted[:, 1:] = digits[:, :-1]
        step = ((shifted - digits[:, -1, None]*np.array(modulus[:-1])) % p) @ powers
        for j in reversed(range(e)):
            addend = (digits[:, None, j, None] * digits[None, :, :]) % p
            result = ((digits[step[result]]+addend) % p) @ powers
        self.product = result
        self.inverse = np.argmax(result == 1, axis=1)
        if not np.all(result[np.arange(1,self.q), self.inverse[1:]] == 1):
            raise ArithmeticError('field table lacks inverses')

    def trace(self):
        elements = np.arange(self.q)
        frobenius = elements.copy()
        for _ in range(self.p-1):
            frobenius = self.product[frobenius, elements]
        terms = elements.copy()
        total = np.zeros(self.q, dtype=int)
        degree = 0
        while self.p**degree < self.q:
            total = self.difference[total, self.difference[0, terms]]
            terms = frobenius[terms]
            degree += 1
        if np.any(total >= self.p) or len(set(total)) != self.p:
            raise ArithmeticError('absolute trace must surject onto the prime field')
        return total


def verify_field_differences(record, expanded_trace=False):
    field = PolynomialField(record['p'], record['modulus'])
    q = field.q
    a, b = record['rows'], record['columns']
    h = len(a)
    if not h or len(b) != h or len(set(a+b)) != 2*h or any(x not in range(q) for x in a+b):
        raise ValueError('invalid section coordinates')
    diff, mul = field.difference, field.product
    delta = diff[np.ix_(a,b)]
    signs = np.where(np.isin(delta, mul.diagonal()[1:]), 1, -1)
    if not np.array_equal(signs @ signs.T, h*np.eye(h, dtype=int)):
        raise ValueError('the finite-field sign section is not orthogonal')
    # Each block depends on x-y. Translating both row points and the column
    # point by the same amount leaves all differences in the same order up to permutation.
    prototypes = mul[field.inverse[delta][:, :, None], mul.diagonal()]
    first_rows = prototypes.reshape(h, h*q)
    trace_rows = []
    trace = field.trace() if expanded_trace else None
    checked = 0
    for j in range(h):
        # Store only the q translated rows of one block row for the group check.
        row_shifts = prototypes[j][:,diff].transpose(1,0,2).reshape(q,h*q)
        for i in range(j+1):
            for shift in range(int(i == j), q):
                differences = diff[first_rows[i], row_shifts[shift]]
                if not np.all(np.bincount(differences, minlength=q) == h):
                    raise ValueError(f'field difference failed for block rows {(i,j)} at shift {shift}')
                checked += 1
        if trace is not None:
            trace_rows.append(trace[row_shifts])
    if trace_rows:
        return checked, verify_expanded(np.vstack(trace_rows), field.p)
    return checked, None


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--expanded', type=int, metavar='ORDER', help='also enumerate every pair of rows of the trace matrix at this order')
    args = parser.parse_args()
    data = json.loads(DATA.read_text())['sections']
    if args.expanded is not None and not any(r['p']**(len(r['modulus'])-1)*len(r['rows']) == args.expanded for r in data):
        parser.error('no certificate for that order')
    for record in data:
        q = record['p']**(len(record['modulus'])-1)
        n = q*len(record['rows'])
        checked, pairs = verify_field_differences(record, args.expanded == n)
        print(f'BH({n},{record["p"]}): all {checked} row differences up to translations have each of the {q} field values {n//q} times', flush=True)
        if pairs is not None:
            print(f'Full trace matrix: all {pairs} pairs checked individually', flush=True)
