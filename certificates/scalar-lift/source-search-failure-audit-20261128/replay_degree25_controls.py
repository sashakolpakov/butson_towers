#!/usr/bin/env python3
"""Replay the retained degree25 controls using only Python 3.10+ stdlib.

Usage: python replay_degree25_controls.py --bundle /path/to/bundle
The bundle must contain config1951.json and degree25-empty/ and
 degree25-nonempty/ with axis.json, affine-system.json, native.json,
 literal-mod8-polynomials.json and expected-mod8-negative-masks.json.
No native executable, field sampler, private campaign, or research module is used.
"""
import argparse
import functools
import hashlib
import json
from pathlib import Path
import random
import sys
import time


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_json(path):
    return json.loads(path.read_text())


def gf2_rank(words):
    pivots = {}
    for word in words:
        while word:
            bit = word.bit_length() - 1
            if bit not in pivots:
                pivots[bit] = word
                break
            word ^= pivots[bit]
    return len(pivots)


def make_chart(config):
    p, m, mu = (config[key] for key in ('p', 'm', 'mu'))
    require(p > 2 and all(p % q for q in range(2, int(p**0.5) + 1)), 'p must be prime')
    require(m > 0 and m % 3 == 0 and (p-1) % m == 0, 'invalid multiplier order')
    require(pow(mu, m, p) == 1 and all(pow(mu, q, p) != 1
            for q in range(1, m) if m % q == 0), 'mu has wrong exact order')
    seen, orbits = {0}, [[(0, 0)]]
    for x in range(1, p):
        if x in seen:
            continue
        orbit, y = [], x
        for phase in range(m):
            require(y not in seen, 'multiplier orbits overlap')
            seen.add(y)
            orbit.append((y, phase % 3))
            y = y * mu % p
        require(y == x, 'multiplier orbit did not close')
        orbits.append(orbit)
    covered, shifts = {0}, []
    for s in range(1, p):
        if s in covered:
            continue
        shifts.append(s)
        y = s
        for _ in range(m):
            covered.update((y, -y % p))
            y = y * mu % p
    require(len(seen) == p and len(covered) == p, 'incomplete literal chart')
    return p, m, mu, orbits, shifts


def replay_one(folder, config, chart):
    started = time.monotonic()
    p, m, mu, orbits, shifts = chart
    axes = read_json(folder / 'axis.json')
    affine = read_json(folder / 'affine-system.json')
    native = read_json(folder / 'native.json')
    retained_polynomial = read_json(folder / 'literal-mod8-polynomials.json')
    retained_expected = read_json(folder / 'expected-mod8-negative-masks.json')
    n = len(orbits)
    require(len(axes) == n and axes[:2] == [0, 0]
            and all(type(a) is int and 0 <= a < 4 for a in axes), 'invalid axis word')
    particular, basis = affine['particular'], affine['basis']
    require(type(particular) is int and 0 <= particular < (1 << n), 'invalid affine particular')
    require(all(type(v) is int and 0 < v < (1 << n) for v in basis), 'invalid affine basis')
    dimension = len(basis)
    require(dimension == 23, 'this retained control must have dimension23')
    require(gf2_rank(basis) == dimension, 'dependent retained affine basis')
    full_mask = (1 << p) - 1

    @functools.lru_cache(maxsize=None)
    def correlations(negative):
        # Literal one-hot signed sequences: each multiplier orbit receives its
        # retained axis and sign, with cyclic rotation of the three tail axes.
        positive, minus = [0] * 4, [0] * 4
        for i, orbit in enumerate(orbits):
            target = minus if (negative >> i) & 1 else positive
            axis = axes[i]
            for x, phase in orbit:
                coordinate = 0 if axis == 0 else 1 + (axis - 1 + phase) % 3
                target[coordinate] |= 1 << x
        out = []
        for s in shifts:
            value = 0
            for a, b in zip(positive, minus):
                ar = ((a >> s) | (a << (p-s))) & full_mask
                br = ((b >> s) | (b << (p-s))) & full_mask
                value += (a & ar).bit_count() + (b & br).bit_count()
                value -= (a & br).bit_count() + (b & ar).bit_count()
            out.append(value)
        return tuple(out)

    # Independently reconstruct the complete mod4 sign system from literal
    # unsigned correlations and each single orbit-sign flip. For fixed axes,
    # C(x) mod4 is affine in the sign bits: its cross terms have factor4.
    # Thus these literal evaluations determine every global mod4 equation.
    unsigned = correlations(0)
    require(all(c % 2 == 0 for c in unsigned), 'unsigned correlation parity failed')
    flipped = [correlations(1 << i) for i in range(n)]
    equations = []
    for ell, constant in enumerate(unsigned):
        coefficients = 0
        for i in range(n):
            delta = constant - flipped[i][ell]
            require(delta % 2 == 0, 'odd sign-flip correlation difference')
            coefficients |= ((delta // 2) & 1) << i
        equations.append((coefficients, (constant // 2) & 1))
    head = sum(1 << i for i in range(1, n) if axes[i] == 0)
    tail = ((1 << n) - 2) ^ head
    head_negative_twice = head.bit_count() - config['head_net']
    tail_negative_twice = tail.bit_count() - config['tail_net']
    require(head_negative_twice % 2 == tail_negative_twice % 2 == 0,
            'infeasible sign-count parity')
    require(0 <= head_negative_twice <= 2 * head.bit_count()
            and 0 <= tail_negative_twice <= 2 * tail.bit_count(), 'infeasible sign counts')
    equations.extend(((1, 0), (2, int(config['fixed_first_head_negative'])),
                      (head, (head_negative_twice // 2) & 1),
                      (tail, (tail_negative_twice // 2) & 1)))
    rank = gf2_rank([coefficients for coefficients, _ in equations])
    for coefficients, rhs in equations:
        require(((particular & coefficients).bit_count() & 1) == rhs,
                'retained particular fails independent mod4/gauge/count system')
        require(all((v & coefficients).bit_count() % 2 == 0 for v in basis),
                'retained basis fails independent mod4/gauge/count system')
    require(rank + dimension == n, 'retained affine basis does not span the complete sign system')

    def negative_for(z):
        negative = particular
        while z:
            bit = z & -z
            negative ^= basis[bit.bit_length() - 1]
            z ^= bit
        return negative

    def literal_word(z):
        values = correlations(negative_for(z))
        require(all(c % 4 == 0 for c in values), 'literal affine sign failed mod4')
        return sum(((c // 4) & 1) << ell for ell, c in enumerate(values))

    # On an affine GF(2) sign space, each sign product is a Walsh character
    # (-1)^(affine linear form). Expanding product(1-2*z_i) shows that every
    # term of Boolean degree>=3 has factor8. Since the entire affine space is
    # already zero mod4, C/4 mod2 has degree<=2. Evaluations at zero, every
    # singleton, and every pair therefore determine the COMPLETE mod8 system.
    constant = literal_word(0)
    linear = [literal_word(1 << i) ^ constant for i in range(dimension)]
    quadratic = [[j, i, literal_word((1 << i) | (1 << j))
                  ^ linear[i] ^ linear[j] ^ constant]
                 for i in range(dimension) for j in range(i)]
    recovered = dict(constant=constant, linear=linear, quadratic=quadratic)
    require(recovered == retained_polynomial, 'retained mod8 polynomial differs from literal reconstruction')

    size = 1 << dimension
    all_bits = (1 << size) - 1
    variables = []
    for i in range(dimension):
        if i < 3:
            byte = sum(1 << j for j in range(8) if (j >> i) & 1)
            blob = bytes([byte]) * (size // 8)
        else:
            width = 1 << (i - 3)
            blob = (bytes(width) + b'\xff' * width) * (size // (1 << (i+1)))
        variables.append(int.from_bytes(blob, 'little'))
    # Bit z of each Python integer is the truth-table value at affine parameter
    # z. This enumerates all 2^23 parameters without the native Gray recursion.
    rejected = 0
    for ell in range(len(shifts)):
        truth = all_bits if (constant >> ell) & 1 else 0
        for i, coefficient in enumerate(linear):
            if (coefficient >> ell) & 1:
                truth ^= variables[i]
        for j, i, coefficient in quadratic:
            if (coefficient >> ell) & 1:
                truth ^= variables[i] & variables[j]
        rejected |= truth
    roots = all_bits ^ rejected
    parameters = []
    while roots:
        bit = roots & -roots
        parameters.append(bit.bit_length() - 1)
        roots ^= bit
    recomputed = sorted(negative_for(z) for z in parameters)
    require(len(native['patterns']) == 1
            and native['patterns_completed'] == native['patterns_available'] == 1,
            'native artifact is not a completed single-word control')
    record = native['patterns'][0]
    require((native['p'], native['m'], native['mu']) == (p, m, mu), 'native chart mismatch')
    require(record['status'] == 'enumerated mod8'
            and record['rank'] == rank and record['nullity'] == dimension,
            'native artifact does not certify the same complete affine enumeration')
    require(native['mod8_enabled'] and native['affine_sign_assignments_covered'] == size,
            'native artifact did not cover every affine sign')
    native_masks = sorted(record['mod8_negative_masks'])
    require(native['mod8_passed'] == len(native_masks), 'native root artifact is incomplete')
    require(recomputed == sorted(retained_expected) == native_masks,
            'complete independent/native mod8 survivor sets differ')
    # These direct checks are additional checks of the reconstruction, not the
    # basis for completeness; completeness follows from the exact degree bound.
    rng = random.Random(202611271951)
    for z in [rng.randrange(size) for _ in range(128)] + parameters:
        value = constant
        for i, coefficient in enumerate(linear):
            if (z >> i) & 1:
                value ^= coefficient
        for j, i, coefficient in quadratic:
            if ((z >> i) & 1) and ((z >> j) & 1):
                value ^= coefficient
        require(value == literal_word(z), 'direct literal polynomial check failed')
    files = ['axis.json', 'affine-system.json', 'native.json',
             'literal-mod8-polynomials.json', 'expected-mod8-negative-masks.json']
    return dict(control=folder.name, p=p, m=m, mu=mu, affine_dimension=dimension,
                independent_mod4_rank=rank, complete_affine_signs_compared=size,
                independently_recovered_entire_mod4_affine_space=True,
                compressed_shifts=shifts, mod8_negative_masks=recomputed,
                complete_survivor_sets_equal=True,
                literal_sign_vectors_evaluated=correlations.cache_info().currsize,
                artifact_sha256={name: hashlib.sha256((folder/name).read_bytes()).hexdigest()
                                 for name in files}, seconds=time.monotonic()-started)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--bundle', type=Path, required=True)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    started = time.monotonic()
    config = read_json(args.bundle / 'config1951.json')
    require(config['p'] == 1951 and config['field_degree'] == 25, 'wrong control configuration')
    chart = make_chart(config)
    controls = [replay_one(args.bundle / name, config, chart)
                for name in ('degree25-empty', 'degree25-nonempty')]
    require(not controls[0]['mod8_negative_masks'], 'empty control is nonempty')
    require(bool(controls[1]['mod8_negative_masks']), 'nonempty control is empty')
    report = dict(schema='portable-degree25-literal-mod8-replay-v1', complete=True,
                  all_controls_passed=True, controls=controls,
                  scope='Complete finite mod8 sign-filter replay for two retained axis words; not a chart-wide existence census.',
                  seconds=time.monotonic()-started)
    text = json.dumps(report, indent=2) + '\n'
    if args.output:
        args.output.write_text(text)
    sys.stdout.write(text)


if __name__ == '__main__':
    main()
