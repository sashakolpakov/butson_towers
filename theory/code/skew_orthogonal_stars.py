"""Bounded exact replay of the two roundings in skew_orthogonal_stars.md."""

import json

import numpy as np

from search.code.dyadic_partial_lift import sylvester
from theory.code.multiscale_anchors import _fill_block
from theory.code.scarpis_extension import paley_core
from theory.code.spectral_rigidity import skew_conference


def _integer_half(values):
    if np.any(values % 2):
        raise ArithmeticError("expected even entries")
    return values // 2


def _tournament(scores):
    """Realize signed tournament scores by removing a least-score vertex."""
    size = len(scores)
    degrees = _integer_half(size - 1 + scores)
    remaining = np.arange(size)
    block = np.zeros((size, size), dtype=np.int8)
    while len(remaining):
        ordered = remaining[np.argsort(degrees[remaining], kind="stable")]
        vertex = ordered[0]
        wins = degrees[vertex]
        if not 0 <= wins < len(ordered):
            raise ValueError("tournament scores are infeasible")
        losers, winners = ordered[1:1 + wins], ordered[1 + wins:]
        block[vertex, losers], block[losers, vertex] = 1, -1
        block[vertex, winners], block[winners, vertex] = -1, 1
        degrees[winners] -= 1
        remaining = ordered[1:]
    if not np.array_equal(block.sum(axis=1), scores):
        raise ArithmeticError("tournament scores were not realized")
    return block


def _cells(corner, copies, donor_copies):
    k = len(corner)
    identity = np.eye(k, dtype=np.int64)
    plus = corner + identity
    minus = corner - identity
    plus, minus = plus * plus[0], minus * minus[0]
    paley = np.ones((12, 12), dtype=np.int64)
    paley[1:, 1:] = paley_core(11)[0]
    walsh = sylvester(16)
    blocks = [plus, minus, paley[:k], walsh[:k]]
    library = np.hstack(blocks)
    repetitions = np.repeat([copies, copies, donor_copies, donor_copies],
                            [block.shape[1] for block in blocks])
    words, labels = np.unique(library, axis=1, return_inverse=True)
    sizes = np.zeros(words.shape[1], dtype=np.int64)
    np.add.at(sizes, labels, repetitions)
    bits = np.vstack((words[0], _integer_half(words[0] - words[1:])))

    right = np.zeros((len(sizes), k), dtype=np.int64)
    right[labels[k], 0] = 1  # All-positive word from the minus block.
    for i in range(1, k):
        right[labels[k + i], i] = 1
        right[labels[i], i] = -1
    if not np.array_equal(bits @ right, identity):
        raise ArithmeticError("the normalized donor columns do not give the right inverse")
    if not np.array_equal((words * sizes) @ words.T, sizes.sum() * identity):
        raise ArithmeticError("rectangular donor Gram failed")
    return words, sizes, bits, right


def _round_profiles(corner, words, sizes, bits, right, rng):
    count = len(sizes)
    unmarked = sizes.sum()
    qu = corner @ words
    targets = np.vstack((qu[0], _integer_half(qu[0] - qu[1:])))
    parity = (sizes[None, :] - np.eye(count, dtype=np.int64)) % 2
    base = parity + (targets.T - parity @ bits.T) @ right.T
    if np.any((base - parity) % 2):
        raise ArithmeticError("individual parity initialization failed")
    projection = np.eye(count, dtype=np.int64) - right @ bits
    totals = np.triu((sizes[:, None] * sizes) % 2, 1)
    totals -= totals.T.copy()
    error = _integer_half(sizes[:, None] * targets.T - totals @ bits.T)
    correction = error @ right.T
    totals += 2 * (correction - correction.T - right @ (bits @ error) @ right.T)

    numerator = sizes[:, None] * (words.T @ corner.T @ words) * sizes
    top = np.triu_indices(count, k=1)
    floor, remainder = np.divmod((numerator - unmarked * totals)[top], 2 * unmarked)
    rounded = np.zeros_like(totals)
    rounded[top] = floor + (rng.integers(2 * unmarked, size=len(floor)) < remainder)
    totals += 2 * projection @ (rounded - rounded.T) @ projection.T
    if np.any(totals + totals.T) or np.any(totals @ bits.T != sizes[:, None] * targets.T):
        raise ArithmeticError("rounded cell totals failed")

    profiles = []
    for i, size in enumerate(sizes):
        shares = _integer_half(totals[i] - size * base[i])
        floor, remainder = np.divmod(shares, size)
        allocation = np.tile(floor, (size, 1))
        for j, extra in enumerate(remainder):
            allocation[rng.choice(size, size=extra, replace=False), j] += 1
        scores = base[i] + 2 * allocation @ projection.T
        if (np.any(scores @ words.T != qu[:, i]) or
                np.any(scores.sum(axis=0) != totals[i]) or np.any((scores - parity[i]) % 2)):
            raise ArithmeticError("rounded individual margins failed")
        profiles.append(scores)
    return profiles


def replay(seed=19):
    """Build the finite sign square and check both complete protected Grams."""
    k = 8
    corner = np.asarray(skew_conference(k), dtype=np.int64)
    words, sizes, bits, right = _cells(corner, copies=40, donor_copies=33)
    rng = np.random.default_rng(seed)
    for trial in range(1, 17):
        profiles = _round_profiles(corner, words, sizes, bits, right, rng)
        largest_margin = max(int(np.max(np.abs(scores))) for scores in profiles)
        if 2 * largest_margin <= min(sizes):
            break
    else:
        raise ValueError("none of the 16 samples met the sufficient flow bound")

    n = int(k + sizes.sum())
    matrix = np.empty((n, n), dtype=np.int8)
    matrix[:k, :k] = corner + np.eye(k, dtype=np.int8)
    matrix[:k, k:] = np.repeat(words, sizes, axis=1)
    matrix[k:, :k] = -matrix[:k, k:].T
    ends = k + np.r_[0, sizes.cumsum()]
    cells = [slice(start, end) for start, end in zip(ends, ends[1:])]
    for i, cell in enumerate(cells):
        diagonal = _tournament(profiles[i][:, i])
        np.fill_diagonal(diagonal, 1)
        matrix[cell, cell] = diagonal
        for j in range(i + 1, len(cells)):
            other = cells[j]
            block = _fill_block(profiles[i][:, j], -profiles[j][:, i])
            matrix[cell, other] = block
            matrix[other, cell] = -block.T

    if np.any(abs(matrix) != 1) or np.any(matrix + matrix.T != 2 * np.eye(n, dtype=np.int8)):
        raise ArithmeticError("the output is not a skew sign square")
    expected = np.zeros((k, n), dtype=np.int64)
    expected[:, :k] = n * np.eye(k, dtype=np.int64)
    for panel in (matrix, matrix.T):
        if not np.array_equal(panel[:k].astype(np.int64) @ panel.T, expected):
            raise ArithmeticError("a protected inner product failed")
    unmarked_products = matrix[k].astype(np.int64) @ matrix[k + 1:].T
    nonzero = np.flatnonzero(unmarked_products)
    example = None
    if nonzero.size:
        offset = int(nonzero[0])
        example = {"rows_one_based": [k + 1, k + 2 + offset],
                   "inner_product": int(unmarked_products[offset])}
    return {"order": n, "marked_rows_and_columns": k, "donor_orders": [12, 16],
            "column_types": len(cells), "minimum_cell": int(min(sizes)),
            "largest_absolute_margin": largest_margin, "seed": seed,
            "rounding_trials": trial, "unmarked_nonzero_example": example}


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
