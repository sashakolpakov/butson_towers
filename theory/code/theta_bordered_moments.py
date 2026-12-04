"""Seeded finite replays of the symmetric Gaussian border and its two sign lifts."""

import argparse
import json
from math import sqrt
from operator import index
from pathlib import Path

import numpy as np
from sympy import Matrix, eye

from search.code.dyadic_partial_lift import sylvester
from theory.code.spectral_rigidity import skew_conference


def _symmetric_signs(matrix):
    signs = np.asarray(matrix)
    if (signs.ndim != 2 or not signs.shape[0] or signs.shape[0] != signs.shape[1]
            or not np.issubdtype(signs.dtype, np.integer)
            or not np.all((signs == 1) | (signs == -1))
            or not np.array_equal(signs.T, signs)):
        raise ValueError("expected a nonempty symmetric matrix of integer signs")
    return signs.astype(np.int64, copy=False)


def gaussian_sign_border(hadamard, gap, *, seed=19, max_draws=1000):
    """Return (K, accepted quadratic values, total draws) with an all-ones corner."""
    source = _symmetric_signs(hadamard)
    gap, max_draws = index(gap), index(max_draws)
    if gap < 0 or max_draws < 0:
        raise ValueError("gap and total draw cap must be nonnegative")
    h = len(source)
    if not np.array_equal(source @ source.T, h*np.eye(h, dtype=np.int64)):
        raise ValueError("the supplied symmetric sign matrix is not Hadamard")
    covariance = (source - np.diag(np.diag(source))) / (4*sqrt(h))
    np.fill_diagonal(covariance, 1)
    factor = np.linalg.cholesky(covariance)
    rng = np.random.default_rng(seed)
    result = np.ones((h + gap, h + gap), dtype=np.int64)
    result[:h, :h] = source
    np.fill_diagonal(result, 1)
    values = []
    draws = 0
    while len(values) < gap and draws < max_draws:
        draws += 1
        column = np.where(factor @ rng.standard_normal(h) >= 0, 1, -1)
        value = int(column @ source @ column)
        # Test value >= h sqrt(h)/12 using integers, after checking its sign.
        if value > 0 and 144*value**2 >= h**3:
            position = h + len(values)
            result[:h, position] = result[position, :h] = column
            values.append(value)
    if len(values) != gap:
        raise RuntimeError(f"accepted {len(values)} of {gap} columns in {draws} draws")
    return result, tuple(values), draws


def transfer_gram(core, block_order):
    """Construct the sign lift and verify both exact Grams against the reduced factor."""
    core = _symmetric_signs(core)
    m = len(core)
    if not np.all(np.diag(core) == 1):
        raise ValueError("the bordered matrix must have positive diagonal")
    if block_order == 4:
        if not m % 2:
            raise ValueError("the skew lift requires an odd core order")
        block = np.array((skew_conference(4) + eye(4)).tolist(), dtype=np.int64)
        frame = np.kron(core, block) - 2*np.eye(4*m, dtype=np.int64)
        factor = core @ core - core + np.eye(m, dtype=np.int64)
    elif block_order == 8:
        frame = np.kron(core, sylvester(8))
        factor = core @ core
    else:
        raise ValueError("block order must be 4 or 8")
    gram = block_order * np.kron(factor, np.eye(block_order, dtype=np.int64))
    if not np.all((frame == 1) | (frame == -1)):
        raise AssertionError("the transfer produced a non-sign entry")
    if not (np.array_equal(frame @ frame.T, gram)
            and np.array_equal(frame.T @ frame, gram)):
        raise AssertionError("direct integer Gram disagrees with the block identity")
    defect = gram - len(frame)*np.eye(len(frame), dtype=np.int64)
    if not np.all(defect % 8 == 0):
        raise AssertionError("a Gram defect is nonzero modulo eight")
    return frame, factor


def replay(hadamard, gap, *, seed=19, max_draws=1000, include_factors=False):
    core, values, draws = gaussian_sign_border(hadamard, gap, seed=seed, max_draws=max_draws)
    m = len(core)
    results = []
    for size in ((4, 8) if m % 2 else (8,)):
        frame, factor = transfer_gram(core, size)
        defect = size * (factor - m*np.eye(m, dtype=np.int64))
        # The Gram defect repeats the reduced eigenvalue block size times.
        det_factor = int(Matrix(factor.tolist()).det(method="domain-ge"))
        det_squared = size**len(frame) * det_factor**size
        entry = {
            "block_order": size,
            "order": len(frame),
            "gram_identity": f"{size} * reduced_gram_factor tensor I_{size}",
            "peak_off_diagonal_gram": int(np.abs(defect).max()),
            "gram_defect_squared_frobenius": size * sum(int(v)**2 for v in defect.flat),
            "determinant_squared": str(det_squared),
        }
        if include_factors:
            entry["reduced_gram_factor"] = factor.tolist()
        results.append(entry)
    return {"source_order": len(hadamard), "gap": gap, "seed": seed, "draws": draws,
            "accepted_quadratic_values": list(values), "transfers": results}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source_options = parser.add_mutually_exclusive_group()
    source_options.add_argument("--source-order", type=int, default=16, help="symmetric Sylvester input order")
    source_options.add_argument("--source-matrix", type=Path, help="JSON matrix of integer signs")
    parser.add_argument("--gap", type=int, default=3)
    parser.add_argument("--seed", type=int, default=19)
    parser.add_argument("--max-draws", type=int, default=1000)
    parser.add_argument("--include-factors", action="store_true", help="print the full integer Gram factors")
    args = parser.parse_args()
    source = (json.loads(args.source_matrix.read_text()) if args.source_matrix
              else sylvester(args.source_order))
    result = replay(source, args.gap, seed=args.seed,
                    max_draws=args.max_draws, include_factors=args.include_factors)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
