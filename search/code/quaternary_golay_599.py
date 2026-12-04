"""Exact tests on quaternary periodic Golay pairs for a BH(1198,4) source."""
from collections import Counter
from itertools import combinations_with_replacement
from math import isqrt
import json

import numpy as np


P = 599
REAL = np.array([1, 0, -1, 0], dtype=np.int32)
IMAG = np.array([0, 1, 0, -1], dtype=np.int32)


def admissible_dc_norms():
    bound = 2 * P
    squares = [x*x for x in range(isqrt(bound) + 1)]
    norms = {x + y for x in squares for y in squares if x + y <= bound}
    return {s for s in norms if s % 2 == 1 and bound - s in norms}


def multiplier_tests():
    # For a multiplier of order k, a word normalized at its fixed point has
    # Gaussian sum (1 + k*x) + i*k*y. Odd length gives opposite parity.
    radius = isqrt(2 * P)
    by_order = {}
    for k in (13, 23, 26, 46, 299, 598):
        norms = {
            x*x + y*y
            for x in range(-radius, radius + 1)
            for y in range(0, radius + 1)
            if (x - 1) % k == 0 and y % k == 0 and (x + y) % 2
            and x*x + y*y < 2 * P
        }
        by_order[k] = sorted(norms)
    pairs = [(k, ell) for k, ell in combinations_with_replacement(by_order, 2)
             if any(2*P - a in by_order[ell] for a in by_order[k])]
    return {"norms": by_order, "compatible_order_pairs": pairs}


def lookup_census():
    ntypes = 8
    coords = np.arange(P, dtype=np.int32)
    squares = set((coords[1:]**2 % P).tolist())
    # Bit zero denotes +1, including at the origin.
    bit = np.array([int(x != 0 and x not in squares) for x in range(P)], dtype=np.int32)
    ids = np.arange(0, 4**ntypes, 4, dtype=np.int32)  # fix the value at type zero to 1
    rules = (ids[:, None] >> (2 * np.arange(ntypes))) & 3
    re, im = REAL[rules], IMAG[rules]
    differences = (rules[:, :, None] - rules[:, None, :]) % 4
    products_re = REAL[differences].reshape(len(rules), ntypes**2)
    products_im = IMAG[differences].reshape(len(rules), ntypes**2)
    allowed = np.zeros(2*P + 1, dtype=bool)
    allowed[list(admissible_dc_norms())] = True
    half = (P - 1) // 2
    moved = (coords[None, :] + np.arange(1, half+1)[:, None]) % P
    shift_offsets = ntypes**2 * np.arange(half)[:, None]
    signatures = Counter()
    retained_rows = retained_spacings = 0
    for t in range(2, P):
        types = bit + 2*np.roll(bit, 1) + 4*np.roll(bit, t)
        sizes = np.bincount(types, minlength=ntypes)
        norm = (re @ sizes)**2 + (im @ sizes)**2
        retained = np.flatnonzero(allowed[np.minimum(norm, 2*P)])
        if not len(retained):
            continue
        retained_rows += len(retained)
        retained_spacings += 1
        pairs = ntypes*types[moved] + types[None, :]
        transition = np.bincount((shift_offsets + pairs).ravel(), minlength=half*ntypes**2)
        transition = transition.reshape(half, ntypes**2).astype(np.int32)
        # Integer products give all 299 shift correlations. Every component
        # has magnitude <= 599; promote before taking squares and cubes.
        paf_re = (products_re[retained] @ transition.T).astype(np.int64)
        paf_im = (products_im[retained] @ transition.T).astype(np.int64)
        sums = np.column_stack((norm[retained], (paf_re**2).sum(axis=1),
                                (paf_im**2).sum(axis=1), (paf_re**3).sum(axis=1)))
        signatures.update(map(tuple, sums.tolist()))
    compatible = 0
    for (norm, r2, i2, r3), count in signatures.items():
        # Norm 599 is impossible in Z[i], so precisely one side has smaller norm.
        if norm < P:
            compatible += count * signatures[(2*P - norm, r2, i2, -r3)]
    return {
        "normalized_lookup_recipes": (P - 2) * len(rules),
        "spacings_passing_dc": retained_spacings,
        "recipes_passing_dc": retained_rows,
        "distinct_signatures": len(signatures),
        "pairs_passing_all_signatures": compatible,
    }


if __name__ == "__main__":
    print(json.dumps({"multiplier_tests": multiplier_tests(), "lookup": lookup_census()}, indent=2))
