"""Find a real Hadamard section inside a prime Paley core using projective orbits."""
from __future__ import annotations

import argparse
from itertools import combinations
import json
from math import comb
from random import Random

import numpy as np
from sympy import isprime, primitive_root

from search.code.prime_phase_gauss_sections import certify


def projective_action(p, d, split):
    """Return a projective permutation of order d; label infinity by p."""
    g = int(primitive_root(p))
    if split:
        a = pow(g, (p-1)//d, p)
        return [a*x % p for x in range(p)] + [p]
    # Nonsplit companion matrices x -> -g/(x+u). A primitive nonsplit torus
    # has a generator of nonsquare determinant. Scaling its matrix fixes that
    # determinant to g, so one of these characteristic polynomials generates it.
    for u in range(p):
        discriminant = (u*u-4*g) % p
        if pow(discriminant, (p-1)//2, p) != p-1:
            continue
        perm = [p if (x+u) % p == 0 else -g*pow(x+u, -1, p) % p for x in range(p)] + [0]
        cycle = [0]
        while perm[cycle[-1]] != 0:
            cycle.append(perm[cycle[-1]])
        if len(cycle) % d:
            continue
        power = len(cycle) // d
        result = list(range(p+1))
        while power:
            if power % 2:
                result = [perm[x] for x in result]
            perm = [perm[x] for x in perm]
            power //= 2
        return result
    raise ArithmeticError('no projective action of the requested order found')


def full_orbits(perm, d):
    seen, cycles = set(), []
    for x in range(len(perm)):
        cycle = []
        while x not in seen:
            seen.add(x)
            cycle.append(x)
            x = perm[x]
        if len(cycle) == d:
            cycles.append(cycle)
    return np.array(cycles, dtype=int)


def orthogonal_orbits(blocks, candidates, needed):
    """Select column orbits whose columns are mutually perpendicular."""
    for j, first in enumerate(candidates):
        if len(candidates)-j < needed:
            break
        if needed == 1:
            return [first]
        others = candidates[j+1:]
        ok = np.all((blocks[first].T @ blocks[others]) == 0, axis=(1, 2))
        rest = orthogonal_orbits(blocks, others[ok], needed-1)
        if rest is not None:
            return [first, *rest]
    return None


def find_section(p, h, d, split, limit=200, seed=778):
    if not isprime(p) or p == 2 or h <= 0 or 2*h >= p+1 or d < 2 or h % d or (p-(1 if split else -1)) % d:
        raise ValueError('need an odd prime, room for two disjoint sections and an admissible orbit size')
    if limit < 1:
        raise ValueError('the row selection limit must be positive')
    orbits = full_orbits(projective_action(p, d, split), d)
    count = h//d
    if len(orbits) < 2*count:
        return None
    # A projective linear transformation preserves the determinant character table
    # up to row and column signs. The two entries involving infinity fix the sign convention.
    core = np.zeros((p+1, p+1), dtype=np.int64)
    residues = np.zeros(p, dtype=np.int64)
    residues[1:] = -1
    residues[(np.arange(1, p, dtype=np.int64)**2) % p] = 1
    points = np.arange(p)
    core[:p,:p] = residues[(points[:, None]-points) % p]
    core[:p,p] = 1
    core[p,:p] = residues[-1]
    available = range(1, len(orbits))
    rng = Random(seed)
    if comb(len(available), count-1) <= limit:
        choices = combinations(available, count-1)
    else:
        choices = (rng.sample(available, count-1) for _ in range(limit))
    for choice in choices:
        rows = orbits[[0, *choice]].ravel()
        blocks = core[rows][:, orbits].transpose(1, 0, 2)
        grams = blocks.transpose(0, 2, 1) @ blocks
        candidates = np.flatnonzero(np.all(grams == h*np.eye(d, dtype=int), axis=(1, 2)))
        selected = orthogonal_orbits(blocks, candidates, count)
        if selected is None:
            continue
        columns = orbits[selected].ravel()
        unused = next(x for x in range(p+1) if x not in rows and x not in columns)
        def to_affine(values):
            if unused == p:
                return values.tolist()
            return [0 if x == p else pow(int(x)-unused, -1, p) for x in values]
        result = {'p': p, 'h': h, 'rows': to_affine(rows), 'columns': to_affine(columns)}
        certify(result)
        return result
    return None


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('prime', type=int)
    parser.add_argument('multiplier', type=int)
    parser.add_argument('orbit_size', type=int)
    parser.add_argument('--split', action='store_true', help='use multiplication on the projective line')
    parser.add_argument('--limit', type=int, default=200)
    parser.add_argument('--seed', type=int, default=778)
    args = parser.parse_args()
    print(json.dumps(find_section(args.prime, args.multiplier, args.orbit_size, args.split, args.limit, args.seed)))
